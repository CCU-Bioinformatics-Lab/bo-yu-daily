# 線 C：理論／模擬模型、泛癌單一樣本研究與方法學：樹形類別 vs truncal 比例（2026-11-30）

**研究問題：** 同一癌別、truncal（clonal）SNV 比例相近時，不同樹形類別（直線、分支、星狀／中性、punctuated）是否都會出現？不同樹形類別之間 truncal 比例有沒有差？

**用到的會議：** 11-25（Q2：觀察 ≠ 完整歷程；Q4：參數解釋和驗證分開）。本檔只整理文獻與一個小的〔再分析〕，不改模擬器、不提實驗。

## 結論

1. **模型層面：會。樹形和 truncal 比例由不同的量決定，所以可以分開。** 中性模型裡，clonal 數是外生輸入（起始前的突變負擔），樹形由起始後的動態決定（T45、T51、T52、T44）〔模型〕。Bozic 2016 用一個參數 δ = d/b 同時決定樹形（δ=0.72 星狀、δ=0.99 直線）和 clonal／subclonal passenger 數。只看擴張期累積的 passenger，按作者公式自算的 clonal 比例在兩種樹形下都只有 7–10%（α=0.1）（T80，〔推論〕用作者公式自算）。
2. **有的參數會同時推動兩者：選擇強度、空間結構、turnover。** 強 driver → linear-replacing（clonal 比例大、同質）；弱 driver → driver-branching（T40 Niida）〔模型〕。空間限制在相同細胞參數下就能切換中性／Darwin 模式（T82 West）、punctuated／branched（T83 Fu）〔模型〕。Niida 的 composite 模型指出 linear-replacing 與 neutral-branching 會同時發生，所以「高 truncal」不對應唯一一種樹形（T40 第 112–114 行）〔模型〕。
3. **泛癌研究：在本線讀過的論文裡，沒有人在同癌別內比較樹形類別和 clonal 比例。** Raynaud 2018 分開報 Tree score（對 clone 數、中性特徵、存活）和 clonal 數（對癌別）（T20）。〔再分析〕用 Raynaud S1 Table（TCGA WES、PhyloWGS）：限 ≥3 個 clone，truncal 比例每個區間（0–0.2 … 0.8–1）都同時有分支樹（80–89%）和直線樹（2.7–3.6%），各區間直線樹比例差不多。但同癌別、truncal 0.4–0.6、兩類各 ≥3 個樣本的只有 BRCA 一個。
4. **方法學：樹形和 truncal 比例都受重建方法影響，但來自不同步驟。** 單一樣本時樹形常不能唯一決定（T81：TRACERx 中位每人 3 個解，樣本越少解越多）〔論文〕。〔推論〕單一樣本時直線鏈永遠滿足 sum rule，所以「分支 vs 直線」主要由方法的 prior 決定；clonal 比例由 clustering 決定（見線 2 T21–T24）。Raynaud 的「clone 多 → 分支多」有一部分是 Tree score 定義與 clone 數的結構關係（T20 第 59、61 行）。
5. **可自行算的資料：** Raynaud S1 Table 已在本機（本檔已算）；Chkhaidze 2019、Fu 2022、West 2021、Qi 2019 的模擬程式／輸出都在 GitHub（大小見下）。沒找到逐腫瘤同時給「真值樹形類別＋真值 truncal 比例」的公開模擬輸出表。

## 論文表

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 路徑 |
|---|---|---|---|---|
| Bozic, Gerold, Nowak 2016 PLoS Comput Biol | 全文（PMC XML） | **是，模型** | δ 同時決定樹形（星狀↔直線）和 clonal／subclonal passenger 數（第 27、36、48 行）；無 driver（第 56 行） | `research/literature/papers/T80_bozic_clonal_passengers_2016/` |
| Niida 2020 PeerJ | 全文（已有） | **是，模型** | f 大 → linear-replacing、clonal 比例大；f 小 → driver-branching（第 62 行）；linear 與 neutral-branching 可同時發生（第 112–114 行）；punctuated 也可生出兩個亞株（第 127 行）。注意：Discussion 第 134 行把強／弱寫反，和 Results 第 62 行矛盾 | `.../T40_niida_unified_sim_2020/` |
| Raynaud 2018 PLoS Genet | 全文（已有）＋S1〔再分析〕 | **是，泛癌** | Tree score 定義（第 57–59 行）；>5 clone 幾乎沒有直線樹（第 67 行）；模擬（Bozic 模型）只比 clone 數和 Tree score，沒輸出 clonal 數（第 69、140 行）；中性特徵 → Tree score 較高，8 個癌別（第 71 行）；clonal 佔 30–60%（第 79 行）。沒有比較 Tree score 與 clonal 比例 | `.../T20_raynaud_pancancer_ith_2018/` |
| Qi, Pradhan, El-Kebir 2019 Algorithms Mol Biol | 全文（PMC XML） | **是，方法** | bulk 樹不唯一；中位 3 解／人；樣本少 → 解多（第 134、156 行）；long read 共現可減少解（第 141 行） | `.../T81_qi_ppm_nonuniqueness_2019/` |
| West 2021 Nat Commun | 全文（PMC XML） | 是，模型 | 相同參數下，空間限制決定中性或 Darwin 模式（第 25、46 行）；沒報 truncal 比例 | `.../T82_west_tissue_architecture_2021/` |
| Fu 2022 Nat Ecol Evol | 全文（PMC XML） | 部分，模型 | volume growth → punctuated；surface → branched；分支會轉成「看似 punctuated」（第 47 行）；模型只有 driver，沒有 SNV truncal 比例（第 65 行） | `.../T83_fu_spatial_growth_tracerx_renal_2022/` |
| Davis, Gao, Navin 2017 BBA Rev Cancer | 全文（綜述） | 部分 | 同為分支樹，乳癌、腎癌都有短 trunk 多分支和長 trunk 少分支（第 16 行）；多模式可並存（第 46 行） | `.../T65_davis_navin_evolution_models_review_2017/` |
| McDonald 2018 Nat Genet（correspondence） | 全文 | 部分，方法 | 有選擇也能產生 1/f；同參數不同 seed 結果不同（第 3、9 行）；單一時間點難反推動態（第 10 行） | `.../T85_mcdonald_neutral_critique_2018/` |
| Chkhaidze 2019 PLoS Comput Biol | 全文（已有） | 部分，模型 | 樹平衡指標（Sackin、Colless）在中性／選擇、均勻／邊界成長四種情形形狀相近（第 263 行）；中性 → balanced 樹（第 68 行） | `.../T47_chkhaidze_spatial_2019/` |
| Waclaw 2015 Nature | 全文（已有） | 部分，模型 | 只在表面成長、核心不動時，s=0 和 s=1% 的常見改變數相同 → turnover 決定 sweep 能否降低異質性（第 148 行） | `.../T43_waclaw_spatial_2015/` |
| Williams 2016 Nat Genet | 全文（已有） | 部分，模型 | clonal 突變「not considered in the model」，屬 trunk、來自第一個癌細胞；中性樹是自相似 fractal（第 36、111 行） | `.../T45_williams_neutral_2016/` |
| Williams 2018 Nat Genet | 全文（已有） | 部分，模型 | 第一個細胞帶的 clonal 突變數「can be modified」= 輸入（第 94 行） | `.../T51_williams_subclonal_selection_2018/` |
| Sottoriva 2015 Nat Genet（Big Bang） | 全文（已有） | 部分 | Branched phylogenies 自然來自 Big Bang；public 與多數 private 都早期出現（第 71 行） | `.../T52_sottoriva_big_bang_2015/`（T06 為重複目錄） |
| Durrett 2013 Ann Appl Probab | 全文（已有） | 部分，定理 | 指數成長族群的譜系趨向星狀；共有位點數有界、與族群大小無關（第 39 行） | `.../T44_durrett_neutral_sfs_2013/` |
| Tung & Durrett 2021 PLoS Comput Biol | 全文（PMC XML，關鍵字掃描） | 否（只談 SFS） | 兩型模型的 SFS；引 McDonald「不拒絕 ≠ 證明」（第 10 行）；沒談樹形或 truncal 比例 | 未建目錄（`/tmp/.../laneC/PMC7904140.txt`） |
| Vendramin, Litchfield, Swanton 2021 EMBO J | 全文（綜述，關鍵字掃描） | 否 | 四種模式的 Muller plot 示意（第 14 行）；沒比 truncal 比例 | 未建目錄（`/tmp/.../laneC/PMC8441388.txt`） |
| Caravagna 2018 REVOLVER、Luo 2023 TreeMHN、Gerstung 2020、Lahouel 2021、Lynch／Tung 族群遺傳學 | 沒讀 | 未判斷 | REVOLVER／TreeMHN 只建 driver 順序（依題目判斷，沒讀內文）；Gerstung 已在 11-26 核對（timing，不談樹形） | — |

## 機制整理（每列標來源層級）

| 機制／參數 | 樹形類別 | truncal 比例 | 同一參數連動？ | 來源 |
|---|---|---|---|---|
| 起始前突變負擔（MRCA 前的時間） | 不影響 | 直接決定 | 否（外生） | T45、T51〔模型〕 |
| 死亡／出生比 δ（中性） | δ 小星狀、δ→1 直線 | 只看擴張期 passenger 時，幾乎不變（7–10%）；加上起始前負擔後才隨 δ 變 | 是，但比例不一定變 | T80〔模型〕＋〔推論〕自算 |
| driver 強度 f | f 大 linear-replacing，f 小 driver-branching | f 大 clonal 比例大 | 是 | T40〔模型〕 |
| 空間限制／混合 | 小區域 sweep，大區域共存；volume → punctuated，surface → branched | 沒報 SNV 比例 | 未知 | T82、T83〔模型〕 |
| 取樣時間 | branched 會轉成看似 punctuated | 未報 | — | T83〔模型〕 |
| 重建：樣本數／突變群數 | 單一樣本時樹形不唯一 | （clustering 另算） | 不同步驟 | T81〔論文〕；〔推論〕 |

〔推論〕綜合上面：模型預測「truncal 比例相近、樹形不同」是可能的，因為 truncal 比例主要由起始前負擔決定，樹形主要由起始後動態決定。兩者只在「選擇強度造成 sweep」時一起動。這對應 Q2：觀察到的 truncal 比例不能單獨決定樹形類別。

## 可自行計算的資料

### 本檔已算：Raynaud S1 Table，樹形類別 vs truncal 比例〔再分析〕

> 主 agent 註（2026-11-30）：以 `lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/`（固定規則、癌別 × clone 數分層檢定）為準；本段 scratchpad 檔不保留。

- 輸入：`/big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018/tsv_s008/1_Sheet1.tsv`（TCGA WES、PhyloWGS 前 50 棵樹加權平均；CC BY 4.0）。short read、單一樣本，只當文獻資料，不是驗證參考。
- 規則（看結果前寫定）：clonal＋subclonal ≥ 20（同 `tools/tcga_raynaud_truncal_vs_subclones.py`）；truncal = clonal/(clonal+subclonal)；樹形：mono（clone < 1.5）、linear（clone ≥ 1.5 且 Tree score < 0.05）、branch（Tree score ≥ 0.3）、mixed（其他）。clone 數與 Tree score 都是加權平均，類別邊界是模糊的。
- 程式與輸出（scratchpad，非永久）：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/81a22b86-4622-48a7-921c-f10c6b9c60ca/scratchpad/laneC/shape_vs_truncal.py`、`bin_c3plus.py`、`bin040_060_shape_counts.tsv`、`linear_vs_branch_by_type.tsv`。

結果（n = 5,056）：
- 2 個 clone 的樹按定義必為直線（Tree score = 0）。所以「clone ≥ 2 全部」的直線 vs 分支比較（26 個癌別都是直線樹 truncal 較高，中位差 −0.41）主要反映 clone 數，不是樹形。
- **限 ≥ 3 個 clone（直線才有意義）：** truncal 區間 0–0.2／0.2–0.4／0.4–0.6／0.6–0.8／0.8–1 的直線樹各 47／22／13／20／15 個（2.7%／3.2%／2.7%／3.6%／3.4%），分支樹各 1,530／599／405／448／351 個（89%／87%／84%／80%／80%）。每個 truncal 區間都同時有兩類；直線樹在所有樣本裡都很少。
- 同癌別、truncal 0.4–0.6、≥ 3 clone：31 個癌別中 8 個同時有直線與分支；兩類各 ≥ 3 個樣本的只有 BRCA（直線 5、分支 30、mixed 14）。
- 同 clone 數層內比 truncal：約 3 個 clone 時，合併後中位數直線 0.265（n=104）、mixed 0.514（315）、分支 0.537（1,138）；約 4 個 clone 時直線 0.256（10）、分支 0.244（1,027）。能逐癌別檢定（兩類各 ≥ 5）的只有 5 個癌別、約 3 個 clone 這一層：BRCA +0.16（p=0.055）、LUSC +0.42（p=0.02）、HNSC +0.05、UCEC +0.02、CRC −0.06（分支減直線）。
- 能說明：在這個 PhyloWGS 重建資料裡，同癌別、truncal 相近時，直線與分支都會出現，但直線樹很少，樣本量撐不起逐癌別比較。
- 不能說明：真實樹形。單一樣本時直線永遠是可行解（T81〔推論〕），Tree score 反映 PhyloWGS 的 prior 與 50 棵樹平均；約 3 個 clone 時「直線樹 truncal 較低」可能是方法現象，本檔沒有拆開。

### 其他公開來源（沒下載）

| 資料 | 內容 | URL | 大小 | 授權 | 備註 |
|---|---|---|---|---|---|
| Chkhaidze 2019 模擬輸出 | 參數表（`data/sim_params.csv` 1.3 KB、`Table_S1–S3.csv`）、figure 資料夾 | https://github.com/kchkhaidze/chkhaidze_et_al_2019_figures | repo 約 592 MB（GitHub API size） | 未標授權 | 太大；有單細胞樹與 VAF，可算樹平衡＋clonal 數，要先看資料夾結構 |
| CHESS.cpp | Chkhaidze 模擬器原始碼 | https://github.com/kchkhaidze/CHESS.cpp | 約 106 KB | 未標授權 | 可自己跑，產生真值樹＋clonal 數 |
| Fu 2022 | CUDA C++ 模擬碼＋圖的 source data | https://github.com/FrancisCrickInstitute/tumour-growth-patterns-impact-evolution | 約 46 MB | MIT | 只有 driver 事件，沒有 passenger SNV |
| West 2021 | HAL（Java）模型碼 | https://github.com/MathOnco/tissue-structure-modulates-evolution | 約 81 MB | GPL-3.0 | 有 passenger／driver，可輸出突變；沒有現成每腫瘤表 |
| Qi 2019 | 非唯一性的資料與腳本 | https://github.com/elkebir-group/PPM-NonUniq | 約 14 MB | 未標授權 | 可量單一樣本樹形的不確定性 |
| Niida 2020 MASSIVE viewer | 熱圖（clonal mutation proportion、driver-branching） | https://www.hgc.jp/~niiyan/canevosim/（論文第 77、87 行） | 未查 | 未查 | 互動網頁；沒找到可下載的表 |
| Raynaud 2018 模擬 | 約 40,000 個模擬腫瘤 | 論文沒給資料連結（Data Availability 只寫 TCGA 來源，第 109 行） | — | — | 沒有公開模擬輸出 |

## 搜尋紀錄

- 已有全文（本 repo）重新用關鍵字掃描：T20、T40、T43、T44、T45、T47、T51、T52。關鍵字：linear、branch、star、topolog、phylogen、tree、punctuat、truncal、clonal mutation、sweep、github、zenodo。
- Europe PMC REST（2026-11-30）：
  - 標題查詢：「Tumor evolution: Linear, branching, neutral or punctuated」「Normal tissue architecture determines…」「Spatial patterns of tumour growth impact clonal diversification」「Quantifying clonal and subclonal passenger mutations」「Signatures of neutral evolution in exponentially growing tumors」「non-uniqueness AND phylogen* AND tumor*」「Cancer evolution: Darwin and beyond」「Currently available bulk sequencing data…」：都找到，讀全文。
  - `("tree topology" OR "tree shape" OR "phylogeny shape") AND ("clonal mutations" OR "truncal") AND (simulat* OR "mathematical model") AND cancer`：31 筆，前 6 筆是 TRACERx 2023、Clone CN diversity 2025、ScisTree2 等，沒有直接比較樹形 vs truncal 比例的理論文章。
  - `("linear evolution" AND "branched evolution") AND ("proportion of clonal" OR "fraction of clonal" OR "truncal fraction" OR "clonal fraction")`：2 筆（CLL 2022、Dentro 2021；Dentro 已核對）。
  - `"star-like" AND phylogen* AND tumor AND ("clonal mutations" OR truncal)`：5 筆，相關的只有 Bozic 2016（已讀）、Sun 2017（線 3 已讀）。
  - 「Revisiting the tumorigenesis timeline」（Lahouel）：查詢逾時，沒拿到。
- 全文取得：Europe PMC fullTextXML 常逾時，PMC8752443、PMC8024392、PMC7904140 改用 NCBI efetch（db=pmc）取得同一 JATS 全文。
- 在上述來源與關鍵字內，沒找到：(a) 推導「相同 truncal 比例下樹形類別分布」的定理或公式；(b) 同癌別內把樹形類別和 clonal 比例做統計比較的泛癌論文；(c) 逐腫瘤同時給真值樹形與真值 truncal 比例的公開模擬表。
- 沒讀：Caravagna 2018 REVOLVER、Luo 2023 TreeMHN、Khakabimamaghani 2019、Lahouel 2021、Gunnarsson 2021、Cheek & Antal、Lynch 族群遺傳學、Kessler & Levine。Bozic 2010 只有摘要（線 3）。
