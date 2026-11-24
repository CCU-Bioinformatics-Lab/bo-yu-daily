# HG008：祖先的 SNV 在後代 clone 裡，是否還在同一條同源染色體上（2026-11-20）

**結論：是。** 3,893 對主幹 SNV 中，3,715 對（95.4%）在每一株 clone 都是同一種關係（同一條，或不同條）。8 株互不相關時的隨機值約 5.7%。不一致的 178 對集中在距離遠和 LOH 的區段，型態像定相誤差，沒有看到「整個分支一起換邊」的訊號。

真值來源：沒有真值，這是細胞株的量測。讀長：PacBio Revio（long read）。輸入：NIST 公開的 8 株 HG008 單細胞衍生 clone 的 DeepSomatic VCF（含 HiPhase 定相）。生成方法：見「重跑」。

用到的會議：2026-11-18（主軸第 2 項：補模擬器的基本驗證和說明）。標記：〔實測〕本實驗計算；〔推論〕本檔推論。

![結果圖](phase_inheritance.png)

## 問題

模擬器假設：SNV 發生時落在某一條 HP，之後所有後代都在同一條 HP 上帶著它。使用者 2026-11-20 問：真實資料看得到這件事嗎？Rodriguez-Meira 2023（*TP53* 單細胞）只回答了「後代仍帶著祖先的突變」，沒有回答「還在同一條」。

## 做法

每一株的 HP1／HP2 是各自編號的，而且只在一個 phase block 內有意義，所以不能直接比「這株的 HP1 是不是那株的 HP1」。改比成對的相對關係：

1. 取兩個主幹 SNV（8 株都有），在基因體上相鄰。
2. 在某一株裡，兩個都有定相、而且在同一個 phase block 時，它們的關係是 cis（基因型相同，同一條）或 trans（基因型不同，不同條）。
3. 同一對 SNV 在至少 2 株都得到答案時，檢查各株的答案是否相同。

規則在第一次執行前寫定（`tools/hg008_phase_inheritance.py` 檔頭）。事前預期：一致率接近 100%。

## 結果〔實測〕

`tables/summary.tsv`：

```text
group    pairs  comparable_pairs  consistent  consistent_cis  consistent_trans  discordant  consistent_frac  chance_frac
truncal  7946   3893              3715        2279            1436              178         0.9543           0.0574
shared   1580   706               692         684             8                 14          0.9802           0.2040
```

- **主幹 SNV（8 株共有）：** 3,893 對可比，3,715 對一致（95.4%）。
- **8 株都有答案的配對：** 2,669 對，2,642 對一致（99.0%）。
- **兩兩比較：** 任兩株之間的一致率是 98.8%–99.4%（`tables/clone_matrix.tsv`，28 組）。
- **不同條的例子很多：** 一致的配對裡，1,436 對是 trans。也就是兩個主幹 SNV 落在不同的同源染色體，而且在每一株都維持這個關係。
- **次要：2–7 株共有的 SNV：** 706 對可比，692 對一致（98.0%）。這一組沒有用 QUAL 過濾，也包含不在參考樹上的型態，只當參考。

### 不一致的 178 對是什麼

事前預期是接近 100%，實際是 95.4%。差距的型態如下：

| 檢查 | 結果 | 檔案 |
|---|---|---|
| 距離 < 10 kb | 622 對，0 對不一致 | `tables/by_distance.tsv` |
| 距離 10–100 kb | 1,426 對，42 對不一致（一致 97.0%） | 同上 |
| 距離 ≥ 100 kb | 1,845 對，136 對不一致（一致 92.6%） | 同上 |
| 有答案的株都保有兩條單倍型 | 3,503 對，一致 96.9% | `tables/by_loh.tsv` |
| 有一株在該處只剩一條（minor CN = 0） | 390 對，一致 82.0% | 同上 |
| 只有一株和其他株不同 | 109 對，平均分散在 8 株（每株 7–19 對） | `tables/minority.tsv` |
| 2–3 株一起不同 | 24 對；其中只有 {2D6, 2E6} 的 2 對符合參考樹的分支 | 同上 |
| 票數相同 | 45 對 | 同上 |

〔推論〕這個型態符合定相誤差：
- 距離越遠，中間越可能發生一次 phase switch。
- LOH 區沒有 germline 異型合子可以當錨點，定相較不可靠。
- 誤差平均分散在各株，不集中在樹上的某個分支。如果是祖先細胞發生過換邊事件，應該會看到整個分支一起不同。

## 一對範例：逐株定出 SNV 在 hap1 還是 hap2〔實測〕

上面只比相對關係。使用者 2026-11-20 要求確認「8 株都看到 SNV1 在 HP1、SNV2 在 HP2」，所以對一對主幹 SNV 做了逐株的絕對定位（`tools/hg008_example_pair_hap.py`，規則寫在檔頭）。

- **選哪一對：** 8 株都有答案、都是 trans、相距 1–10 kb 的配對中，第一對能在 8 株都定出方向的。結果是第 1 個候選：chr10:69,110,950 與 chr10:69,117,198（相距 6.2 kb）。
- **怎麼定方向：** 每一株裡，用同一個 phase block 內「另外的」主幹 SNV 當錨點，它們在 GIAB V0.4 benchmark 有 hap1／hap2 標籤。錨點投票決定這個區塊的 `0|1` 對應 hap1 還是 hap2。沒有用到範例 SNV 自己的標籤。
- **結果（`tables/example_pair_hap.tsv`）：** 8 株都是 chr10:69,117,198 在 hap1、chr10:69,110,950 在 hap2。每株 3 個錨點，3 個都同向。
- **第二個來源：** GIAB benchmark 對這兩個 SNV 自己的標籤也是 hap1 與 hap2，和逐株結果相同。

```text
clone  deck_letter  n_anchors  anchors_agree  hap_pos1_in_clone  hap_pos2_in_clone  giab_hap_pos1  giab_hap_pos2
2D6    A            3          3              2                  1                  2              1
2E6    B            3          3              2                  1                  2              1
3E4    H            3          3              2                  1                  2              1
（其餘 5 株相同，見表）
```

限制：只做了這一對，錨點每株只有 3 個；hap1／hap2 是 GIAB 組裝的編號，不是父源／母源。

## 能證明什麼、不能證明什麼

能證明：
- 在 HG008 的 8 株 clone 之間，主幹 SNV 之間的同條／不同條關係保持不變。這直接支持模擬器的假設：後代繼承祖先的 SNV，也繼承它所在的那條染色體。
- 同一顆祖先細胞的不同 SNV 可以落在不同條，而且這個安排會一起傳下去。

不能證明：
- **不是病人腫瘤。** 這是同一個細胞株的 8 株 clone。
- **只有相對關係。** 知道兩個 SNV 同條或不同條，不知道哪條是父源、哪條是母源。
- **不能說 178 對全是誤差。** 只有一株不同的 109 對，可能是那一株的定相誤差，也可能是那一株自己的事件（例如有絲分裂重組），這份資料分不開。
- **不涉及 50% 落點或獨立性。** 那是另一個問題，見 `../../hp_snv_ratio/2026-11-07_snv_hp_independence/`。
- **各株的定相是各自跑的，但流程相同。** 如果有對所有株都一樣的系統性偏差（例如比對造成的），一致率會被高估。

## 這個結果會改變什麼決定

不會改變模擬器的設定。它是報告中「後代繼承 SNV 與 HP」這個假設的一筆實測。

## 限制

- **SNV 清單沒有 QUAL 過濾。** 用的是 `../../hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv`（PASS call）。主幹 SNV 被 8 株各自 call 出來，受影響小。
- **只取單一鹼基的 SNV、chr1–22 與 chrX。**
- **配對只取相鄰的 SNV。** 同一個 phase block 內不相鄰的組合沒有比。
- **LOH 區的異型合子 call 本身要小心。** minor CN = 0 的地方仍有 `0|1`，可能是 LOH 之後才發生的突變，也可能是拷貝數或 call 的誤差。
- **另一種做法沒有跑：** `tools/hg008_clone_hp_orient.py` 用 germline 異型合子把每株的 block 對到組裝的 hap1／hap2，可以逐個 SNV 比，不必成對。它需要的輸入（各株的 germline VCF、`smvar_V0.4`）在 `/big8_disk/boyu114/benchmark_data/GIAB/HG008/` 裡沒找到，repo 裡也沒找到它的輸出。

## 重跑

```bash
D=/big8_disk/boyu114/benchmark_data/GIAB/HG008
O=lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance
python3 -I tools/hg008_phase_inheritance.py $D lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv $O/tables
python3 tools/plot_hg008_phase_inheritance.py $O/tables $O/phase_inheritance.png
G=/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz
python3 -I tools/hg008_example_pair_hap.py lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv $O/tables/pair_calls.tsv $G $O/tables/example_pair_hap.tsv
```

`by_loh.tsv` 和 `minority.tsv` 是第一次看到結果之後才加的，用來解釋不一致的配對；加入前後 `summary.tsv` 與 `pair_calls.tsv` 逐位元相同。
