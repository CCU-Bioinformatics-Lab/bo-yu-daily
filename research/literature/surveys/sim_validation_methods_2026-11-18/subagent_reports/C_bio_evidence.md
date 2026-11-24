# C：diplosim 的「演化」有沒有生物證據（2026-11-18）

用到的會議：2026-11-18（P3、P4、P5、P2、P1），沿用 11-04 N3、11-06 long-read-only 規則。
標記：〔論文〕(URL)〔程式〕(檔案:行號)〔實測〕(本機既有實驗表格)〔推論〕。
這份是候選證據清單，不是決定；選哪條驗證路線由使用者判斷（P4）。

## 0. 結論先寫

1. diplosim 的演化部分只有 7 個生成假設，全部是「隨機抽樣」，沒有時間、生長或選擇。所以「演化像不像」只能逐個假設去比真實資料的同一個量。〔程式〕〔推論〕
2. 本機能直接量的真實證據幾乎只有 HG008：8 株 clone 的 SNV 樹、119 顆 PTA 單細胞的分群比例、long-read bulk 的 VAF 和 HP。全部只有 **1 個腫瘤、而且是細胞株**，結果最多寫成「不矛盾／矛盾」，不能寫成「符合真實腫瘤」。〔推論〕
3. 已有實測裡，最明顯的不一致是**枝長**：HG008 末端枝長度很平均（CV 0.38，在 diplosim 分布的第 1–3 百分位），內部枝相對末端枝很短（第 5–6 百分位）。樹形（Colless 13，第 83–87 百分位）不矛盾。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/diplosim/comparison.tsv`
4. Clone 比例 Dirichlet(1) 在文獻中沒找到支持；lineage tracing（小鼠／xenograft，short read）顯示 clone 大小極度偏斜。這是背景，不能當驗證參考。〔repo〕`research/literature/surveys/tumor_evolution_history_2026-11-05/05_clone_level_truth.md:31`

## 1. diplosim 的生成假設（照執行順序）

| # | 假設 | 程式怎麼做 | 來源 |
|---|---|---|---|
| G1 | 樹拓樸 | 葉 1..n，遞迴二分：左邊的葉數從 1..n−1 均勻抽，再隨機洗牌。這等於 Yule（Aldous β=0）的形狀分布〔推論〕。再隨機刪葉，直到剩 n_clones+1 個節點（含 normal）。結果每個節點最多 2 個子節點，內部節點也是 clone；刪掉一個子節點的地方變成 linear 鏈 | 〔程式〕`diplosim/src/topology.rs:57-65`（split）、`:81-95`、`:97-107`（prune）、`:109-112` |
| G2 | clone 數 | 使用者給 `--n-clones`，不抽樣 | 〔程式〕`diplosim/src/params.rs:11` |
| G3 | truncal 比例 | 固定 50%：`n_subclonal = n·(1−0.5)` | 〔程式〕`diplosim/src/params.rs:16,75`；`diplosim/src/evolution.rs:275-283` |
| G4 | 每枝 SNV 數（枝長） | subclonal SNV 隨機排列後，在 1..len−1 不重複抽 n_edges−2 個切點，切成 n_edges−1 段，一段給一條非 truncal 枝。等於枝長比例 ~ 均勻 spacing（近似 Dirichlet(1)），和樹的位置、clone 大小都無關 | 〔程式〕`diplosim/src/evolution.rs:255-269`、`:273-285` |
| G5 | clone 比例／CCF | purity ~ U(0.7, 0.9)；所有非 normal 節點（含內部節點）比例 ~ Dirichlet(1,…,1)×purity，沒有 clone 消失。CCF = 帶該 SNV 的 clone 比例總和 ÷ purity | 〔程式〕`diplosim/src/sequencing.rs:59-66`、`:111-113`、`:126` |
| G6 | 兄弟 vs linear | 沒有直接參數，由 G1 的刪葉決定 | 〔程式〕`diplosim/src/topology.rs:97-107` |
| G7 | HP | 每個 SNV 獨立，P(HP2)=0.5 | 〔程式〕`diplosim/src/hp.rs:28-31` |
| G8 | 位置 | 依染色體長度加權選染色體，位置均勻；不看 mappability、重複序列、突變 signature | 〔程式〕`diplosim/src/output.rs:33-47` |
| （觀測） | 深度、計數 | depth ~ Poisson，alt ~ Binomial（不屬於演化，這裡不談） | 〔程式〕`diplosim/src/sequencing.rs:144-151` |

注意：G1–G6 是 **clone tree**（每個節點是一群細胞），單細胞和 lineage tracing 的樹是 **cell tree**（每個葉是一顆細胞）。Colless、J1 這類統計量在兩種樹上的意義不同，比較前要先把 cell tree 收成 clone tree。〔推論〕

## 2. 每個假設的真實證據

規則：參考只能是 long read 或單細胞（任何技術）。short-read bulk cohort（TRACERx、PCAWG、TCGA）只標「背景，不可當驗證參考」。

### G1／G6 樹形、balance、linear vs branching

- **Scott et al.**（Syst Biol 2020，69:623）：二維 cellular automaton 模型；樹形統計量（含 balance）隨對稱分裂機率變化很大，但只在有空間限制時才看得出來。純模型，沒有真實腫瘤樹。〔論文〕(https://pmc.ncbi.nlm.nih.gov/articles/PMC7302056)
  - 對我們的意義：樹形可以反映生長過程，但 diplosim 沒有空間或分裂模型，所以樹形只是 Yule 加刪葉。〔推論〕
- **Noble et al.**（Nat Ecol Evol 2022）：用 spatial 模型得出 4 種演化模式；分類指標是 clonal diversity（inverse Simpson）、每細胞 driver 數、tree balance J1。真實對照多數是 multi-region bulk（ccRCC、NSCLC、乳癌、mesothelioma）→ **背景，不可當驗證參考**；單細胞對照有乳癌（CN 分群）、uveal melanoma（scRNA CN）、AML（scDNA）。〔論文〕(https://pmc.ncbi.nlm.nih.gov/articles/PMC8825284/)
  - 這篇的單細胞對照只到「模式」層級，沒有給可以直接比 diplosim 的 balance 分布（只讀了前 100k 字元）。〔論文〕
- **單細胞 CN 樹比 Yule 更不平衡**：一篇數千顆單細胞基因體的建樹研究的補充說明寫「三棵真實資料的樹相對 Yule 都不平衡」，算了 Sackin、Colless、Beta。我只讀到搜尋摘要，沒核對主文。〔論文，未核對〕(https://zenodo.org/records/8078323/files/supplemental_text.pdf)
- **Balance 指標的限制**：Sackin 在 lineage tracing 樹表現差，J1 較穩（2024）；腫瘤 clone tree 常有 linear 段與節點大小，傳統 Colless／Sackin 不適用，需要 J1 這類考慮節點大小的指標。〔論文〕(https://www.biorxiv.org/content/10.1101/2021.08.25.457695.full.pdf)
- 背景，不可當驗證參考：AML 123 人 55% linear、45% branching；ccRCC clone 數中位 4（1–23）。〔repo〕`research/literature/surveys/tumor_evolution_history_2026-11-05/summary.md:52`
- **HG008 實測**：8 株重建的樹 Colless 13，diplosim 抽 8 葉時第 83–87 百分位，不矛盾。〔實測〕`comparison.tsv`。單細胞支持 3 層巢狀（111⊃48⊃16 顆），即頂層一個兄弟（3E4 那支）加下面一段 linear 巢狀。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md`

### G2 clone 數

- 真實腫瘤的 clone 數取決於偵測解析度，不是固定生物量。Caravagna（MOBSTER）指出低深度時 neutral tail 會被誤判成多個 subclone；PCAWG 多數樣本解析度不夠。PCAWG 是 short read → **背景，不可當驗證參考**。〔論文〕(https://doi.org/10.1038/s41588-020-0675-5)
- HG008：119 顆單細胞可以穩定分出的群是 4 群（H 8、GAB 63、EF 32、CD 16 顆），末端分枝沒有單細胞支持。這是「在 119 顆、PTA、23× 的解析度下」的群數，不是真實 clone 數。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md`

### G3 truncal 比例

- HG008 8 株：truncal（8 株共有）7,784／12,580 = 0.62（VAF≥0.25、QUAL≥20）。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/pattern_summary_vaf0.25_qual20.tsv`
  - 限制：分母含每株 clone 在單細胞選殖後、培養中累積的 private 突變（3,593 個），這些在原腫瘤裡是 CCF≈0 的細胞層級突變；truncal 裡也含病人一生正常組織累積的突變。比例會隨株數和培養時間變。〔推論〕
- Gerstung 2020（PCAWG timing）：clonal／subclonal 比例因癌別而異。short read → **背景，不可當驗證參考**；而且 timing 是暫停主題，不提新實驗。〔論文〕(https://doi.org/10.1038/s41586-019-1907-7)

### G4 枝長（每枝 SNV 數）

- **HG008 實測（目前最強的不一致）**：末端枝 CV 0.38（diplosim 第 1–3 百分位）、末端枝占比 0.85（第 94–95）、內部／末端比 0.24（第 5–6）。也就是真實細胞株的末端枝又長又平均，內部枝短；diplosim 的均勻切段讓枝長變化太大、內部枝太長。〔實測〕`comparison.tsv`
  - 解讀限制：8 株是單細胞選殖後擴增，末端枝 = 該細胞從共同祖先到選殖的所有突變，接近「固定時間 × 突變率」，所以平均。病人腫瘤的 clone tree 末端枝意義不同（是一群細胞共有的突變）。〔推論〕
- **Roerink et al.**（Nature 2018）：大腸癌單細胞衍生 organoid WGS；癌細胞的突變多數在最後一次主導 clonal expansion 中獲得。單細胞衍生（short read，屬單細胞例外，是否算單細胞由使用者判斷）。只讀了摘要，沒核對枝長數字。〔論文〕(https://pubmed.ncbi.nlm.nih.gov/29643510/)
- **Williams 2016（neutral 1/f tail）**：中性生長下 subclonal VAF 累積分布呈 1/f；方法後來被批評（Tarabichi 2018 指出高偽陽性）。原文用 TCGA short read → **背景，不可當驗證參考**。〔論文〕(https://doi.org/10.1038/ng.3489)、(https://doi.org/10.1038/s41588-018-0258-x)
  - 對 diplosim 的意義：diplosim 沒有 neutral tail，所有 subclonal SNV 都屬於少數幾個離散 clone（G4、G5）。真實 bulk 的低 VAF 尾巴在 diplosim 裡不存在。〔程式〕〔推論〕

### G5 clone 比例與 CCF 分布

- 在 `research/literature/surveys/tumor_evolution_history_2026-11-05/`（97 篇）與本次搜尋（關鍵字 clone size distribution、Dirichlet、tree balance single-cell）內，沒找到支持「clone 比例近似 Dirichlet(1)」的研究。〔repo〕`05_clone_level_truth.md:31`
- 反向證據（小鼠／xenograft lineage tracing，short read，**背景**；條碼是真值但不是 SNV 樹）：A549 xenograft 植入約 2,150 個 clone，約 100 個長起來；轉移部位 80–90% 細胞來自單一 clone。〔repo〕`05_clone_level_truth.md:30-31,66-74`
- **HG008 實測**：119 顆單細胞的互斥群比例約 0.07／0.53／0.27／0.13（8／63／32／16 顆）。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md`。這是 p23 培養細胞，不是 bulk 抽樣；PTA 有漏測。

### G7 HP 50% 獨立

- 已定案（使用者 2026-11-12），不重開。既有實測：HG008 truncal hap1:hap2 片段密度比 0.97（CI 0.93–1.01）；chrX 0.66、chr5 1.32；1 kb 內偏同 HP。〔實測〕`lab_report/hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio/`、`2026-11-07_snv_hp_independence/`
- 逐枝 HP：`branch_hp_split.tsv` 顯示多數枝在同一 phase block 內「兩條 HP 都有」的比例低於隨機（例：7 株共有枝 0.09 對 0.58）。但這張表沒做 QUAL 過濾，而且「7 株共有」多半是 truncal SNV 在 3E4 因 LOH 消失，所以本來就集中在同一條 HP。**不能當反證**。〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/branch_hp_split.tsv`；〔推論〕

### G8 位置均勻

- 真實 SNV 密度受 replication timing、染色質、mappability 影響（廣為人知，本次沒逐篇核對，標〔推論〕）。HG008 ONT read 能跨過的 SNV 對約為均勻預期的 2.6 倍，表示真實 SNV 比均勻更聚集。〔實測〕`lab_report/INDEX.md` 第 38 列（`2026-11-15_hg008_snv_pairs/`）

## 3. 本機資料能量什麼（只 ls，沒複製或下載）

本機檔案：
- 8 株 clone（PacBio Revio，DeepSomatic VCF、PURPLE、CNVkit）：`/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/20240718p14/{2D6,2E6,3E4}`、`20240805p19/{SC14,SC24,SC28,SC6,SC9}`
- 119 顆單細胞 VCF（BioSkryb PTA → Ultima UG100 short read，DeepVariant，未和 normal 比）：`/big8_disk/boyu114/benchmark_data/GIAB/HG008/single_cell_vcf/vcf/`（119 個 `.vcf.gz`）、`NIST_Bioskryb_QC_measures.csv`
- bulk long read（唯讀）：`/big8_disk/yungjen114/data/HG008/{ONT,PacBio,NIST}`（ONT 63× tumour、normal；PacBio；NIST somatic-smvar v0.4、stvar-CNV v0.6）
- PRCGAP（HiFi，個人化二倍體參考）：`/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/HG008/point_mutation/HG008.deepsomatic.snv.annotated_checked_gnomad.txt`（28,267 列，有 VAF、Depth、Haplotype 欄）；另有 7 株其他細胞株（COLO829 已結束，不用）

| 檢查 | 比什麼 | 資料 | 能證明 | 不能證明 |
|---|---|---|---|---|
| K1 樹形 | HG008 clone tree 的 Colless／J1／linear 段比例，對 diplosim 同葉數分布的百分位（已做 Colless） | 8 株 + 119 細胞 | G1 產生的樹形「不排除」HG008 這種樹 | 1 棵樹沒有分布；細胞株樹不是病人樹；不同過程可給相同樹形 |
| K2 枝長 | 末端枝 CV、內部／末端比（已做，HG008 落在尾端） | 8 株 | G4 的均勻切段和這株細胞株不一致（可重現的反例） | 末端枝含培養期突變，不等於病人 clone tree 的枝長；不能指定正確的枝長模型 |
| K3 clone 比例 | 119 細胞互斥群比例的形狀（最大群占比、Simpson 指數）在 Dirichlet(1) 下的百分位 | 119 細胞 | 檢查 Dirichlet(1) 對這一個樣本是否太極端 | 只有一個樣本、4 群；培養選擇不是體內選擇；PTA 漏測會把細胞往上層歸 |
| K4 單細胞獨立建樹（11-18 第 3 項） | 用 119 細胞自己建 cell tree，收成 clone tree，再算 K1–K3 | 119 細胞 | 得到不依賴 8 株的第二棵樹，可分開「株的培養突變」和「族群結構」 | 細胞是 short read，不能定相 HP；germline 未扣除需用 normal 名單過濾 |
| K5 truncal 比例 | 8 株共有／全部；bulk 中 VAF≈purity/2 那群占比 | 8 株、PRCGAP VAF | G3=0.5 是否在此樣本的合理範圍 | 比例依取樣深度與株數而變；一個樣本 |
| K6 VAF 尾巴 | bulk long-read VAF 的低頻尾（1/f 或 MOBSTER tail 是否存在） | PRCGAP HiFi VAF、ONT | diplosim 缺 neutral tail 是否在真實 long-read 資料造成可見差異 | 細胞株培養生長和體內不同；tail 也受偵測下限影響；1/f 檢定本身判別力弱 |
| K7 逐枝 HP | 每條枝在 CN 1+1 區段的 HP 比例是否 ~Binomial(n, 0.5) | 8 株 + PRCGAP/GIAB 定相 | G7 在「每次突變」層級沒被否定 | 枝內 SNV 少（14–127 個）檢定力低；LOH 會造成假偏向 |

建議的優先順序〔推論〕：K2（已有反例，可能改變 G4 的決定）> K4（本週主軸第 3 項）> K3 > K1。K6、K5 的結果比較難改變一個決定。K7 屬已定案項目，除非使用者要求，不做。

## 4. 共通限制（HG008 是細胞株）

- 體外演化：沒有免疫、空間、血管限制；培養中選擇壓力不同；p13→p23 繼續演化，株（p14、p19）和單細胞（p23）不同代。〔repo〕`README_HG008.md`；〔推論〕
- 樹的樹根之前（病人體內）和之後（培養）混在一起，無法分開哪段樹形是腫瘤形成的。〔推論〕
- 只有 1 個腫瘤：任何統計量都只有一個點，只能放在 diplosim 分布裡看百分位，寫「不矛盾」或「落在尾端」。
- 細胞株沒有 normal 汙染，purity 假設（G5 的 U(0.7, 0.9)）無法用 HG008 檢查。
- 最終特徵相似不能證明演化過程正確（N3）；HG008 一致只表示「沒被這株否定」。

## 5. 搜尋紀錄（L5）

- Web 搜尋（2026-11-18）：Noble 2022 tree balance；Scott 2020 tree measures；PTA single-cell SNV phylogeny tumor cell line；Colless Sackin cancer single-cell Yule；Roerink 2018；HG008 single-cell PTA subclonal。
- 在這些搜尋結果內，沒找到：用 PTA 單細胞 SNV 建腫瘤細胞株 cell tree 並報 balance 的論文；HG008 單細胞的已發表 subclonal 樹（GIAB 2026-05 預印本 10.64898/2026.05.01.722316 只看到公告，未讀全文）；clone 比例分布的真實腫瘤直接量測。
- 未讀全文、只用摘要的：Roerink 2018、Salehi 補充說明、Noble 2022 後 55k 字元。用之前要回原文核對。
