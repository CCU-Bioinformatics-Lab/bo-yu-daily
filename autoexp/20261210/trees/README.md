# 真實腫瘤 clone 樹表（共同格式，autoexp 20261210）

用途：讓之後的腳本把 diplosim 模擬樹和真實（重建）樹放在同一格式比較。全部是重建樹或發表的摘要值，**沒有真值**。

- 程式：`build.py`（建表）、`sanity.py`（摘要與重現檢查）、`run.sh`（全部重跑，<1 分鐘；R 匯出用 `tools/sc_panel_export.R`，中間檔放 `work/`，結束時刪掉）。
- 輸出：`/bip8_disk/boyu114/autoexp_20261210_data/real/trees/`：`tumors.tsv`（11,803 列）、`edges.tsv`、`clones.tsv`、`sanity_shape_by_N.tsv`、`sanity_summary.txt`。
- 輸入全部是 `/big8_disk/boyu114/benchmark_data/` 的唯讀副本（沒有下載新東西），外加 `lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/` 的 `mpn_trunk.tsv`、`cml_trunk.tsv`。

## 欄位

**tumors.tsv**（每腫瘤／樣本一列；所有樣本都列出，用 `pass_filter` 篩）

| 欄 | 定義 |
|---|---|
| N_raw / N | 腫瘤 clone 數，含主幹，不含正常根。TCGA 的 N_raw 是發表的非整數，N = round(N_raw)；其他 N_raw = N（Miles 若補了推定主幹，N = N_raw + 1） |
| truncal_fraction / truncal_def | 該資料集的主要定義（見下表），`truncal_def` 逐列寫出 |
| truncal_fraction_alt | 替代定義（見下表） |
| tree_score_raynaud | 1 − 葉平均深度 ÷ (N − 1)，主幹深度 0。TCGA 用發表值，有拓樸的資料自己算；需要單一 founder 且 N ≥ 2 |
| r / shape_class | r = tree_score ÷ (1 − 1/(N−1))；N ≥ 3 才給。linear r < 0.25，star r > 0.75，其他 mixed（同 `tools/truncal_vs_treeshape.py`） |
| max_depth | 主幹到最深葉的邊數（主幹 = 0）。多 founder 時從各 founder 起算 |
| n_leaves, max_children, has_polytomy | 葉數；最大子節點數；has_polytomy = 有節點子節點 ≥ 3 |
| n_founders | 正常根下的 clone 數（1 = 單一主幹；>1 = polyclonal，沒有 tree score） |
| has_topology | 1 = edges.tsv 有這棵樹 |
| n_snv_total | TRACERx：樹上 cluster 的突變數；TCGA：clonal + subclonal；PCAWG：clonal + subclonal（consensus 期望值）／CliPP 全部 SNV；Morita：樹上的 driver 基因數；Miles：panel 突變數 |
| n_cells | Miles：突變 clone 的細胞總數；Williams：colony 數；Kamizela：trunk clade 內 colony 數 |
| pass_filter / filter_rule | 建議用的子集，規則逐列寫出 |

**edges.tsv**：dataset, tumor_id, parent, child。founder 的 parent = `root`。只有 TRACERx421、Morita2020_AML、Miles2020_myeloid（通過 perfect phylogeny 檢查的樣本）。每棵樹邊數 = N。

**clones.tsv**：dataset, tumor_id, clone_id, ccf, n_snv, cell_fraction, is_trunk。

## 各資料集

| dataset | modality | N | truncal_fraction（alt） | 拓樸 | clones | pass_filter |
|---|---|---|---|---|---|---|
| TRACERx421 | multiregion（WES，CONIPHER） | 預設樹節點數（`derived_tsv/tree_edges.tsv`；主幹 = `tree_meta.trunk`；只有主幹的腫瘤是自環 1→1，記 N = 1） | 1 − perc_subclonal（`20221110_TRACERx421_evolutionary_metrics.tsv`，和 11-30 分析一樣）；alt = 主幹 cluster 突變數 ÷ 樹上突變數 | 有 | ccf = 各區域 cluster CCF 的平均（`cluster_ccf_region.tsv`，CONIPHER 的 clade 累積 CCF）；n_snv = 該 cluster 自己的突變數（`mutation_region_tree.tsv` 唯一 mutation_id） | perc_subclonal 有值（401／401） |
| TCGA_Raynaud2018 | single_sample_bulk（WES，PhyloWGS 前 50 棵加權） | round(number of clones) | clonal ÷ (clonal + subclonal) 突變 | 無（只有 tree score） | 無 | \|N_raw − N\| < 0.25、clonal + subclonal ≥ 20、tree score 有值（3,421／5,593）；同 11-30 分析但**不**限癌別樣本數 |
| PCAWG_consensus | single_sample_bulk（WGS，PCAWG-11 consensus） | num_subclones + 1 | num_clonal_snvs ÷ (clonal + subclonal)（期望值，非整數計數） | 無 | 無 | is_preferred 且 nrpcc ≥ 10（1,901／2,778） |
| PCAWG_CliPP | single_sample_bulk（WGS，CliPP，第三方方法） | CliPP cluster 數 | CliPP result csv 的 num_clonal_snv ÷ num_total；alt = CP 最高的 cluster 的 SNV ÷ 全部 | 無 | ccf = cellular_prevalence ÷ purity（purity 來自 PCAWG annotation）；n_snv = cluster SNV 數；is_trunk = CP 最高的 cluster | 同 PCAWG（以 aliquot id 對應） |
| Morita2020_AML | single_cell（Tapestri panel，SCITE 基因層級樹，經 TreeMHN） | 突變節點數（一個節點 = 一個 driver 基因） | bulk VAF ≥ 0.5 × 最大 VAF 的樹上基因比例（11-30 規則；每個基因都要有 bulk VAF）；alt = 1/N（單一 founder 時，主幹只有一個基因） | 有 | ccf = 該基因 scDNA mutated % ÷ founder mutated %（polyclonal 用 founder 合計，上限 1）；cell_fraction = 自己的 ccf − 子節點 ccf 合計（下限 0）；n_snv = 1 | 單一 founder、N ≥ 3、全部基因有 bulk VAF（65／123） |
| Miles2020_myeloid | single_cell（Tapestri panel，作者 clone 表） | 突變 clone 的「有無」型態數（het／hom 合併；WT clone 不算） | 每個突變 clone 都帶的 panel 突變 ÷ panel 突變數（11-28 規則） | 只在 perfect phylogeny 成立時（每個突變所在的 clone 集合兩兩巢狀或不相交）。parent = 突變集合是自己真子集中最大的 clone；沒有就接 root。所有 clone 共有突變但該基因型沒被觀察到時，補一個 0 細胞的推定主幹（本次 0 例） | cell_fraction = 自己細胞 ÷ 突變細胞總數；ccf = clade 細胞比例（只在有拓樸時）；n_snv = 比 parent 多的突變數 | perfect phylogeny 成立（34／111） |
| Williams2022_MPN | single_cell（colony WGS 超度量樹） | 不給 | MRCA 年齡 ÷ 取樣年齡（時間比例，不是 SNV 比例；`mpn_trunk.tsv`） | 無 | 無 | 全部 0（只描述） |
| Kamizela2025_CML | single_cell（colony WGS） | 不給 | trunk 結束突變數 ÷ BCR-ABL colony 平均突變數（`cml_trunk.tsv`，7 位） | 無 | 無 | 全部 0（只描述） |

Williams／Kamizela 不做 clone 層級的樹：它們是「每個 colony 一片葉」的細胞系譜樹，clone 只能靠 driver 基因型定義（每位病人 1–5 種），和 SNV cluster 的 clone 不是同一種東西。

## 重現檢查（`sanity_summary.txt`，全部重現）

- TCGA N = 3 直線：122／1,125（11-30 README：122／1,125）。
- TRACERx N = 3 直線：5／18（11-30：5／18）。
- TRACERx 5 clone 最大深度 2／3／4：22／7／1 = 0.73／0.23／0.03（20261209：同）。

## 每資料集摘要（pass_filter = 1）

| dataset | 腫瘤數 | N 中位數 | N 分布 |
|---|---|---|---|
| TRACERx421 | 401 | 9 | 1:5 2:9 3:18 4:30 5:30 6–8:96 9–15:147 16+:66 |
| TCGA_Raynaud2018 | 3,421 | 3 | 1:128 2:864 3:1125 4:717 5:274 6–8:251 9–15:56 16+:6 |
| PCAWG_consensus | 1,901 | 2 | 1:93 2:1185 3:563 4:59 5:1 |
| PCAWG_CliPP | 1,901 | 2 | 1:51 2:1312 3:418 4:79 5:30 6–8:11 |
| Morita2020_AML | 65 | 4 | 3:19 4:22 5:13 6–8:9 9–15:2 |
| Miles2020_myeloid | 34 | 3 | 1:3 2:13 3:11 4:4 5:2 9–15:1 |

直線比例（linear／該 N 有 shape 的樹）：N = 3：TRACERx 0.28、TCGA 0.11、Morita 0.95、Miles 4／6；N = 4：TRACERx 0.13、TCGA 0.01、Morita 0.59；N = 5：TRACERx 0.03、TCGA 0.01、Morita 0.46。完整表：`sanity_shape_by_N.tsv`。

## 注意（資料集之間定義不同）

1. **clone 的意思不同。** TRACERx／TCGA／PCAWG 的 clone 是 SNV cluster；Morita 是一個 driver 基因（同基因兩個突變會是兩個節點，id 寫成 `基因#節點`）；Miles 是 panel 突變有無的組合。單細胞 panel 的 N 受 panel 大小限制，不能和 bulk 的 N 直接比大小。
2. **truncal 定義不同**（見上表）。單細胞資料的 truncal 是「driver 突變」的比例；Morita 用 bulk VAF；Williams 是時間比例。
3. **TCGA 的 N 與 tree score 是 50 棵樹的加權平均**，N = 3 的「mixed」代表前幾棵樹意見不一，不是真的有中間形。沒有邊，所以沒有 max_depth。
4. **PCAWG 沒有拓樸**，只有 N（consensus）或 cluster CCF（CliPP）。CliPP 與 consensus 的 N 不一樣（同 1,901 個樣本中 N 分布不同），是兩種方法。
5. **TRACERx CCF** 是多區域平均，主幹約 1（中位數 0.99）；CONIPHER 已移除的 cluster（`cpn_removed`、`tree_removed`）不在表裡。
6. **Morita 的 `_c` 樣本**（11 棵，標籤像 `AML-05_c_AML-05-001_c`）：11-30 腳本用 `split("_",1)` 取樣本 id，這 11 棵對不到 bulk VAF 而被排除；這裡改用 `AML-\d+-\d+` 對應，其中 9 棵通過，所以 pass 是 65（11-30 是 56）。N = 3 的 19 棵不受影響。tumor_id 保留 `_c`。
7. **Miles 只有 34／111 樣本通過 perfect phylogeny**，其餘（多半是 ADO、doublet 或重複突變造成的衝突）只有 N 和 clones（沒有 ccf、沒有拓樸）。同一位病人可能有多個樣本（notes 的 subject）。zygosity-aware 的作者 clone 數寫在 notes（K_author）。
8. N ≤ 2 的樹一定是直線，所以 shape_class 只給 N ≥ 3。
