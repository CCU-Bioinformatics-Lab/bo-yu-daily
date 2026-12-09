# M34 Arborist（Weber … Van Loo；bioRxiv 2026）

閱讀日：2026-12-09。**只讀摘要**：bioRxiv 全文與 PDF 自動下載被擋（403），方法、模擬、MPNST 結果的細節都沒讀到；下面「方法」只來自摘要與 GitHub README。標記：〔論文〕＝摘要原文明寫；〔README〕＝程式說明；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（第 6 行是摘要，第 12 行起是 README）。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（設定「符合現行 scDNA-seq 資料特性」，細節未讀）＋一例惡性周邊神經鞘瘤（MPNST），以拷貝數代理指標做正交驗證，不是真值。讀長：無關（輸入讀數）。輸入：bulk 建樹工具給的**候選樹集合＋SNV 分群**，加上 low-pass 單細胞每個 SNV 的 alt／total 讀數。單樣本：bulk 端不限（候選樹由使用者給）。程式：公開（`VanLoo-lab/Arborist`，BSD-3，bioconda）。〔論文〕[L.6]〔README〕[L.89–150]
- 方法：不自己建樹，只替 bulk 給的候選樹**排序**：對每棵樹用變分推論算邊際似然的下界（ELBO），ELBO 最高的排第一。〔論文〕[L.6]

## 方法〔論文／README〕

- 動機：bulk 建樹要解卷積，解常不唯一；low-pass scDNA-seq 太稀疏，單獨很難用來看 SNV。作者說目前沒有 bulk＋low-pass 單細胞的聯合推論方法，Arborist 是第一步。〔論文〕[L.6]
- 輸入三個檔：單細胞讀數（cell、snv、alt、total）、初始 SNV 分群（SNV → 群編號，群編號要對上樹的節點）、候選樹（每棵一組親子邊）。〔README〕[L.89–150]
- 同時推兩個近似後驗：細胞 → clone（q_z）和 SNV → 群（q_y）。所以它也會修正 SNV 分群、順便給每顆細胞定 clone。〔README〕[L.15、L.167–180]
- 參數：`--prior`（γ，對初始分群的信任度）、`--alpha`（每鹼基定序錯誤）；分到樹上沒有的群的 SNV 用均勻先驗。〔README〕[L.123、L.209–211]
- 樹沒有正常細胞節點時要 `--add-normal`，分到根的細胞算正常細胞。〔README〕[L.148]

## 結果〔論文〕

- 模擬：贏過 bulk 建樹方法和 low-pass 單細胞建樹方法（比哪些工具、贏多少，摘要沒寫）。[L.6]
- MPNST：「確定地」解出幾個 SNV 群之間的演化關係，並有拷貝數代理指標支持。[L.6]
- 範例資料的候選集合是 30 棵樹。〔README〕[L.273–274]

## 限制

- 〔推論〕只排序、不搜尋：真樹不在候選集合裡就選不到；SNV 也只能改分到既有的群，不會長出新群。
- 〔推論〕需要同一腫瘤的單細胞資料；我們的研究目標是單一 bulk 樣本，單細胞只能當驗證或上限。
- 〔推論〕模擬設定、與哪些方法比、細胞數多少時有效，全都沒讀到，數字無法引用。

## 對本研究的意義〔推論〕

- **問題 4（相容集合大）**：haploclone 已經能列出 sum rule 下的相容樹形集合（2026-12-08 計分規則）。Arborist 正好吃「候選樹集合」，可以拿 HG008 的 119 顆單細胞替這個集合排序，直接回答「HG008 兩個 subclone 是上下游還是分支」。
- HG008 單細胞是 PTA 高覆蓋，不是 low-pass；Arborist 的模型對高覆蓋應該更容易。但本機只有 PASS VCF（只有 call 到的位點才有 AD／DP），沒 call 到的位點缺 total，直接當 alt=0 會偏。
- **問題 1**：q_y 會把 SNV 重新分到樹上的群。若候選樹本身已有 5 個節點，可檢查被併掉的 clone 的 SNV 能否被單細胞拉回去；但它不會自己多開一群。

## autoexp 可能方向

1. **問題 4：用單細胞替 HG008 的相容樹形排序。** 做法：haploclone 在 HG008 bulk 的分群結果 → 用 `autoexp/20261208/feasible_trees.py` 列出相容樹形 → 從 119 顆細胞 VCF 做 alt／total 表 → `arborist` 排序，看第一名和 8 株參考樹是否一致、ELBO 差多少。需要：`conda install -c bioconda arborist`、HG008 bulk 分群、細胞 VCF（`/big8_disk/boyu114/benchmark_data/GIAB/HG008/single_cell_vcf/`）。第一步試探：只取兩個 subclone 群的 SNV，候選樹只放「直線」和「分支」兩棵，缺 call 的格先整格刪掉（只留有 call 的格），看兩棵 ELBO 是否明顯不同。
2. **問題 4（模擬上限）：要幾顆細胞才能把相容集合縮到 1 棵。** 做法：diplosim 真值樹 → 依 clone 比例抽 n 顆細胞、每個 SNV 給 Poisson(0.05–1) 條 read → Arborist 排相容集合。需要：diplosim 真值輸出＋一個抽細胞讀數的小腳本。（5 clone 時相容集合平均 5 棵，3 clone 時 1.7 棵；`autoexp/20261208/LOG.md` 第 128、140 行。）第一步試探：取 5 clone 批次裡相容集合最大的 5 棵模擬樹，n＝25／100，看真樹排第一的比例。

## 相關

- [M35](../M35_bscite_2019/summary.md) B-SCITE：bulk＋單細胞聯合建樹（單細胞要 0／1 基因型），Arborist 說的「沒有 low-pass 聯合方法」是相對這類方法。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md) bulk 解不唯一：Arborist 處理的就是這個問題。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：可產生候選樹（後驗樣本）。
- [M06](../M06_phylex_2023/summary.md) PhylEx：bulk＋scRNA 的另一種單細胞整合。
- [M38](../M38_paction_2022/summary.md) PACTION：同樣是「拿現成工具的輸出再整合」的路線。
