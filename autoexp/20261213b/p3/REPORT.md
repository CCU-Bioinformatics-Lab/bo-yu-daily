（子代理原文，P3：ONT 遮掉 BQ<20 的觀測，2026-12-14；規則見 RULE.md，數字見 measure.txt 與 crosstab.txt）

**結論：** 探測通過放棄門檻，但 L111 還是沒分出來。BQ<20 遮罩讓 truncal 在自己 HP 上的 ref 比例從 2.91% 降到 0.67%，和 G1 生殖系的數字一樣。遮罩去掉 19.8% 的深度。至少有 1 條 ref 的 truncal SNV 從 42% 降到 6%，和 PacBio 的 7% 相當。效果是 truncal 不再被多切出去，但 L111 群反而收得更少。依 RULE 的成功讀法，這個結果不算成功：群純度有上升，L111 收到的數量下降。

| lab 集 | L111 群（CCF） | 收到的 L111／115 | 該群 truncal | 群純度 | 留在主幹以外的 truncal |
|---|---|---|---|---|---|
| ONT 未遮罩 SC7（E 0.0256，eps 0.032） | 0.911 | 12 | 107 | 10% | 123 |
| ONT 遮罩 SC7（E 0.0097，eps 0.007） | 0.853 | 3 | 16 | 14% | 27 |
| ONT 遮罩 SC7 敏感度檢查（E 0.0067） | 0.874 | 6 | 23 | 19% | 34 |
| ONT 未遮罩 hpp（seed 1） | 0.88 | 28 | 271 | 9% | 291 |
| ONT 遮罩 hpp（seed 1／4／5 相同） | 0.92 | 15 | 38 | 26% | 52 |
| PacBio SC7（R4） | 0.944 | 32 | 30 | 48% | — |
| PacBio hpp（R4） | 0.95 | 49 | 67 | 40% | — |

- **探測：** 合併 VAF（自己那條 HP）：truncal 0.9933、L111 0.9719。差 0.0214，bootstrap SE 0.0045，約 4.75 個 SE；遮罩前是 0.0226，約 4.6 個 SE。換句話說，合併起來的差一直都看得到，問題出在單一 SNV 能不能分。遮罩後自己 HP 的深度中位數是 20（遮罩前 25），每個 L111 SNV 預期只有約 0.5 條 ref read。至少有 1 條 ref 的比例：L111 36.5%、truncal 6%；PacBio 是 53% 對 7%。
- **SNV 數：** 遮罩後 snv_hp 變成 NA 的只有 1 個（truncal），沒有任何 HP 翻轉，最後保留 3,691 個。配對：可用 804 對，連通塊上限 5 後保留 629 對，其中 truncal×L111 22 對。read 型態 AA／AR／RA／RR 是 7592／41／22／16。
- **E 的取值：** 主跑用 E = 0.0097，也就是 0.0067（G1：BQ≥20 時 ALT 那條 HP 上的 REF）加 0.003（錯標餘量，照指派）。0.67% 本身已經包含錯標，所以 0.0097 會多算約 0.003；拿掉之後（E 0.0067）L111 是 6 個，結論不變。
- **L48／L16：** 和遮罩前差不多。0.56 群是 L48 2 個加 truncal 7 個；0.30 群是 L48 3、L16 2、truncal 4。hpp 的 0.44 群是 L48 4、L16 2，兩者併在一起。
- **解讀〔推論〕：** BQ 遮罩把 ONT 的讀錯壓到接近 PacBio，主幹切裂大致消失，主幹以外的 truncal 從 123 降到 27。但 L111 和主幹的 CCF 只差約 0.02；遮罩後 ONT 每個 SNV 的深度只有 20，PacBio 那種 48% 純度做不到。剩下的瓶頸是每個 SNV 的資訊量，不是錯誤率。
- **檢核：** 不遮罩時，重算的計數和 real/lab/in/data_hp.tsv 完全一致（0／3692 不同），配對也和 pairs_hp_all.tsv 完全一致（0／825 不同）。
- **重跑：**（從 main_work 執行）
  - `AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run p3_pileup -- python3 autoexp/20261213b/p3/pileup.py /bip8_disk/boyu114/autoexp_20261213b_data/real/lab/in/data_hp.tsv /bip8_disk/boyu114/autoexp_20261213b_data/p3/obs.tsv.gz --jobs 20`（約 1 分鐘）
  - `python3 autoexp/20261213b/p3/build.py /bip8_disk/boyu114/autoexp_20261213b_data/p3/obs.tsv.gz /bip8_disk/boyu114/autoexp_20261213b_data/p3`
  - `env SC7_E=0.0097 OMP_NUM_THREADS=1 python3 autoexp/20261213b/r3/sc7.py /bip8_disk/boyu114/autoexp_20261213b_data/p3/sc7_lab_bq20_E0.0097 0.007`：目錄裡的 `in` 是指向 p3/lab_bq20/in 的 symlink；約 2 分鐘。
  - `bash autoexp/20261213b/real/run_hc.sh /bip8_disk/boyu114/autoexp_20261213b_data/p3/lab_bq20 {1,4,5}`
  - `python3 autoexp/20261213b/real/compare.py <map.tsv ...>`
