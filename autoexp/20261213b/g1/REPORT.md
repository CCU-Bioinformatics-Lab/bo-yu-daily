（子代理原文，G1：用生殖系雜合 SNP 不用標籤量 alt→ref 錯誤，2026-12-14；主代理未改寫）

G1 結論：可以，不用標籤也量得到，而且量出來的數字解釋得了 truncal 多出來的 ref。HG008 ONT 1+1 區的生殖系雜合 SNP 上，帶 ALT 那條 HP 的 read 顯示 REF 的比例是 2.6%（所有位點 3.5%），和 truncal 體細胞的 2.9% 幾乎一樣。所以多出的 ref 是 read 層級的讀錯加參考偏差，不必用 subclone 解釋。這種錯不對稱：ALT 讀成 REF 比 REF 讀成 ALT 多約 1.8 個百分點，全部 read 的 ALT 比例是 0.482。錯誤集中在 BQ<20 的鹼基（11.9%，BQ≥20 只有 0.67%）和旁邊有 ≥6 bp 同聚物的位點（10.5%）。PacBio 只有 0.38%，和它自己的 truncal 0.53% 一致。

| 組（ONT，除另註外都是鄰近 >10 bp 沒有其他變異） | ALT 那條 HP 上的 REF | REF 那條 HP 上的 ALT | read 數（ALT 那條 HP） |
|---|---|---|---|
| 生殖系，主組 | 2.57% | 0.78% | 47 萬 |
| 生殖系，所有位點（含鄰近變異） | 3.51% | 0.88% | 53 萬 |
| 只看 BQ≥20／BQ<20 | 0.67%／11.9% | 0.18%／3.6% | 39 萬／7.9 萬 |
| 旁邊同聚物 1／2–3／4–5／≥6 bp | 2.3／2.5／3.0／10.5% | 0.9／0.7／0.6／0.8% | |
| 分型一致度 =1.0／<1.0 | 1.3%／4.4% | 0.34%／1.9% | |
| 代換類型 C>T／T>C／T>A | 2.1／3.0／3.1% | 1.0／0.7／0.5% | |
| 體細胞 truncal（11-13 data_hp，同規則） | 2.91% | 0.52% | 8.6 萬 |
| PacBio 生殖系主組／體細胞 truncal | 0.38%／0.53% | 0.16%／0.03% | 89 萬 |

- HP 錯標：上限約 0.8%（「REF 那條 HP 上的 ALT」同時含錯標和 REF→ALT 讀錯）；只看全票一致的 read 是 0.34%。和體細胞的 0.52% 同量級，所以錯標只占 ref 超額的一小部分。
- 建議〔推論〕：diplosim 要接近真實，需要加一個不對稱的單 read 錯誤，ALT→REF 約 2.5–3.5%、REF→ALT 約 0.8%。另一條路是在計數時濾掉 BQ<20，可降到約 0.7%，但會少掉 17% 的 read。
- 方法：抽 20,000 個位點（1+1 區、雙等位單鹼基、HG008-N 已 phase 的 0|1 或 1|0、HG008-T 基因型相同；合格 845,570 個，seed 1）。read 篩選和 HP 判定沿用 build_input.py：MAPQ≥20、不濾 BQ，±20 kb 內至少 2 個雜合位點、≥70% 一致；被測位點本身不參與 HP 判定。
- 限制：生殖系 SNP 多是常見變異，參考偏差可能比體細胞位點小；體細胞那一側只取 ClairS PASS 的位點，可能偏向錯誤較少的位點。
- 檔案：`g1/`（het_pileup.py、summarize.py、ont_table.tsv、pacbio_table.tsv）；資料 `/bip8_disk/boyu114/autoexp_20261213b_data/g1/{ont,pacbio}.{sites.tsv,reads.tsv.gz}`；試跑的 test.* 小檔刪除被權限擋下。
- 重跑：`AUTOEXP_JOBS=autoexp/20261213b/jobs .claude/skills/autoexp/scripts/job run g1_ont -- python3 autoexp/20261213b/g1/het_pileup.py /bip8_disk/boyu114/autoexp_20261213b_data/g1/ont --jobs 10`（PacBio 加 `--bam /big8_disk/yungjen114/data/HG008/PacBio/HG008.bam`、輸出 …/g1/pacbio）；`python3 autoexp/20261213b/g1/summarize.py /bip8_disk/boyu114/autoexp_20261213b_data/g1/ont /bip8_disk/boyu114/hg008_haploclone/input > autoexp/20261213b/g1/ont_table.tsv`（PacBio 用 `/bip8_disk/boyu114/hg008_haploclone_pacbio/input`）。各約 10 分鐘。
