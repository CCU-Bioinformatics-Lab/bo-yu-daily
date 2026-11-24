# 純腫瘤 VAF 分布：HG008 long read 對 diplosim（2026-11-19）

問題：purity ≈ 1 的純腫瘤，真實 VAF 分布長怎樣？diplosim 只看 REF_COUNT、VAR_COUNT、DEPTH 時，能不能產生那個範圍？

真值來源：真實端沒有真值，是 HG008（胰臟癌細胞株，p23 bulk）的 1+1 區 SNV 觀測。讀長：ONT 54×（ClairS PASS，5,816 個）、PacBio 107×（ClairS PASS，4,995 個），輸入表見 `../../hg008_tree/2026-11-13_hg008_bulk_rebuild/`。模擬端：diplosim `--n-clones 3 --n-snv 5000 --coverage {54,107} --min-tumour-purity 1 --max-tumour-purity 1 --seed 1..200`（各 200 棵，PacBio 深度 2 棵因座標重複失敗，實際 199／200 棵依目錄而定）。模擬 SNV 只在比較時套用偵測門檻 alt ≥ 3 且 VAF ≥ 0.07（ONT 真實名單的最低值：alt 最小 3、VAF 最小 0.071），diplosim 本身不變。用到的會議：11-18（待辦 1）。

為什麼只用 HG008：COLO829 已結案、HCC1395 驗證暫停；PRCGAP 的 VAF 是在各自 haplotype 組裝上算的（HP 內 VAF），和 bulk VAF 不同量。依規則，short-read cohort（TCGA、PCAWG）只當背景。

![純腫瘤 VAF 分布](pure_tumor_vaf.png)

## 結果〔實測〕`summary.tsv`

| 資料 | 統計量 | 真實 | diplosim 最小／中位／最大 | 真實在模擬中的百分位 |
|---|---|---|---|---|
| ONT 54× | 中位數 VAF | 0.465 | 0.327／0.429／0.500 | 80 |
| ONT 54× | VAF < 0.2 的比例 | 0.039 | 0.000／0.135／0.434 | 28 |
| ONT 54× | VAF 0.35–0.65 的比例 | 0.824 | 0.487／0.643／0.970 | 81 |
| PacBio 107× | 中位數 VAF | 0.496 | 0.330／0.439／0.500 | 97 |
| PacBio 107× | VAF < 0.2 的比例 | 0.008 | 0.000／0.122／0.474 | 23 |
| PacBio 107× | VAF 0.35–0.65 的比例 | 0.930 | 0.498／0.652／0.998 | 85 |

## 結論

- **diplosim 產生得出這個範圍。** 三個統計量的真實值都落在 200 棵模擬樹的最小到最大之間；真實分布曲線也大致在模擬的 5–95% 帶內。
- **HG008 落在 diplosim 分布「truncal 多」的那一端**（中位數 VAF 第 80、97 百分位）。HG008 的 SNV 大多是 truncal，主峰在 0.5；diplosim 預設 truncal 比例 0.5，多數樹的低 VAF 部分比 HG008 多。
- **diplosim 產生不出的部分：** VAF ≥ 0.9 的位點，ONT 23 個、PacBio 113 個（圖⑤右端）。在 purity 1、1+1 的模型裡，VAF 上限約 0.5 加抽樣誤差。這些位點可能其實不是 1+1（LOH）或是 germline 漏網，原因未查〔推論〕。
- 能支持：在純腫瘤、1+1 條件下，diplosim 的 VAF 輸出範圍涵蓋一株真實細胞株。
- 不能支持：涵蓋其他癌種或病人腫瘤（只有一株、細胞株）；樹或 clone 結構正確（N3）。範圍寬是因為 200 棵隨機樹差異大，「涵蓋」不等於「相像」。
- 真實端有 caller 偏差：ClairS PASS 傾向漏掉低 VAF 的 SNV，所以真實低 VAF 部分可能被低估。

## 重現

```
python3 make_vaf.py <SIM_DIR> pure_tumor_vaf.png > summary.tsv
```

## 視覺版（每個 clone 一個顏色）

![VAF 視覺圖](vaf_visual.png)

`python3 make_vaf_visual.py <SIM_DIR> vaf_visual.png`。②③④ 是 200 棵樹中「VAF < 0.2 比例」第 10、50、90 百分位的樹（seed 141、27、9）。

- 每個 clone 一個峰，位置 ≈ CCF ÷ 2（虛線）。
- seed 141 圖上只看得到 2 個 clone：第 3 個 clone（clone 5）比例 0.008、CCF 0.01，有 628 個 SNV，VAF 約 0.005，全部低於偵測門檻〔實測〕。Dirichlet(1) 會產生這種極小的 clone；真實資料也偵測不到這種 clone，所以「真值 3 群」在資料上可能只剩 2 群。seed 9 的 clone 1（CCF 0.04）也只剩 13 個 SNV 通過。

## VAF 像 HG008 的 diplosim 樹長什麼樣（2026-11-19）

![VAF 像 HG008 的樹](hg008_like_trees.png)

`python3 make_trees.py <SIM_DIR> hg008_like_trees.png`。另跑 200 棵 5 群樹（`n5_s*`，其餘設定同上）。從各 199 棵成功的樹中，挑 VAF 分布和 HG008 ONT 的 KS 距離最小的 3 棵（3 群：seed 118、41、14，KS 0.042–0.050；5 群：seed 139、27、53，KS 0.041–0.045；全部樹的 KS 中位數 0.235、0.228）。

〔實測〕
- **VAF 很像，樹不像。** HG008（p23 參考）：trunk 3,845 個 SNV，下面分支只有 136、5、2 個（約 96% 已標記 SNV 在 truncal）。diplosim 最像的樹：trunk 固定 2,500（`prop_truncal_snvs` 0.5），剩下一半放在 CCF 0.67–0.97 的 subclone，每條邊約 400–1,500 個。也就是 diplosim 用「CCF 接近 1 的大 subclone」去湊出 HG008 那個 0.5 的主峰。
- 拓樸有的像：seed 41（trunk 下分成 0.74 和 0.05）和 HG008（0.93 和 0.07）同樣是一開始分岔；seed 118、14 是一條直線。同樣的 VAF 可以來自直線或分岔的樹 → VAF 相似不能證明樹相似（N3）。
- 限制：HG008 深層分支的 SNV 數被低估（ClairS 漏掉低 VAF；另有 1,646 個 SNV 不在 8 株名單、未標記）。8 株選殖株的 truncal 比例是 0.62（`../../hg008_tree/2026-11-07_hg008_tree_rebuild/`），所以 HG008 真實的 subclonal SNV 應比 136＋5＋2 多。只有一株細胞株。
