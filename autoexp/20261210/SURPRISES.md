# 意外清單（原本以為／實際看到／來源）

1. **TRACERx 大樹的深度差主要是觀測模型造成**（14:22；verify_1 PARTLY：同條件增益約 0.03，增益全在 6+ 層，S3 不算證據）
   - 原本以為：上一輪的「CCF 差 < 0.1 或 SNV < 5 併入」可以當 TRACERx 的觀測模型（上一輪 C 線用它解釋 5 clone 偏淺）。
   - 實際看到：真實 TRACERx clone 的 CCF 最近間距中位數 0.014；用間距規則時觀測 N 只對上 35%；改成只併 SNV < 5 後 TRACERx 距離 0.247 → 0.089，大樹深度分布重合。
   - 來源：`autoexp/20261210/LOG.md` 嘗試 1；`autoexp_20261210_data/sim/base_s*/score_a1/`。
2. **TCGA 樹形和「最分支相容樹」端點一致**（14:21；verify_1：數字確認，因果未證明）
   - 原本以為：TCGA N＝3 直線 11% vs diplosim 66% 是 diplosim 樹形不對（11-30 報告）。
   - 實際看到：模擬樹套「最分支相容樹」後和 TCGA 的距離 0.10，套真值 0.37。
   - 來源：`base_s*/score/score_tree.tsv` TCGA per_endpoint。
   - verify_1：單樣本分不開「重建偏好分支」與「腫瘤本來就較分支」；N ≥ 5 時最分支端點過頭，真實落在兩端之間。
3. **小樹（N 3–5）真實比模擬更星狀**（14:23；verify_1：小樹多半只取 2 區，2 區私有 clone 天生是兄弟）
   - 原本以為：觀測模型修好後各層都會對上。
   - 實際看到：TRACERx N＝3 真實 72% 星狀、模擬 28%；N＝5 深度 2：73% vs 38%（大樹已重合）。
   - 來源：`base_s*/score_a1/detail_TRACERx421.tsv`。
4. **PCAWG 間距差不在低 CCF，而在高 CCF subclone**（14:24，未處理）
   - 原本以為：真實間距較大是因為 CCF < 0.3 的小 subclone 偵測不到（Dentro 偵測下限）。
   - 實際看到：加下限後 S3 變差（0.185 → 0.265／0.313）。真實 subclone CCF 第 75 百分位 0.48、幾乎沒有 > 0.6 的；模擬有很多 0.6–0.95 的 subclone。單樣本 WGS 可能分不開和主幹 CCF 差 < 0.2–0.3 的 subclone（併進主幹）。
   - 來源：LOG 嘗試 2；`base_s1` 間距分位數。
5. **突變樹觀測模型讓 Morita 從太分支變成太直線**（14:26，未處理）
   - 原本以為：把 clone 展開成 driver 鏈會補上直線比例的差。
   - 實際看到：N＝4 直線 0.35 → 0.97（真實 0.59）。driver 數若和 SNV 數成正比，主幹會拿到大部分 driver。真實 AML 的 driver 分布可能和 SNV 分布不同（主幹 driver 少、subclone 各 1 個）。
   - 來源：LOG 嘗試 4；`base_s*/score_a4/detail_Morita2020_AML.tsv`。
6. **小樹要較分支、大樹要較深**（14:31，未處理）
   - 原本以為：換一個拓樸產生器會整體變好或整體變差。
   - 實際看到：遞迴樹讓 TRACERx 小樹改善（N＝5 深度 TVD 0.36 → 0.10）、大樹大幅變差（6+ 樹形 0.04 → 0.47）。CONIPHER 二元樹只在大樹對。可能是小樹的真實星狀來自 2 區取樣（verify_1），也可能是生成器缺「依 N 改變」的機制。
   - 來源：LOG 嘗試 7；`rec_s*/score_a1/`。
7. **同是骨髓性單細胞，Morita 要直線、Miles 不要**（14:37，未處理）
   - 原本以為：AML 樹較直線是疾病特性，可以用依癌種的參數（chain-prob）表示。
   - 實際看到：p＝0.6 讓 Morita 0.280 → 0.196，Miles 0.486 → 0.556。差在樹的定義：Morita 每個節點是一個 driver（突變樹），Miles 每個節點是一個基因型組合（clone）。
   - 來源：LOG 嘗試 8；`chain0.6_s*/score_a1/`。
