（子代理原文，T2：長讀甲基化能不能當 clone 標記；主代理未改寫，僅省略連結以外的排版。檔案：/bip8_disk/boyu114/autoexp_20261211c_data/t2/）

### 結論
- 文獻：能，但條件很明確。單細胞資料已經證明甲基化可以重建譜系樹，而且結果跟遺傳 subclone 對得上（CLL、造血系統）。bulk 資料只做到兩種事：推演化動力學（EVOFLUx），或把固定樹的分支和 DMR 對應起來（B01 黑色素瘤）。沒有找到用 bulk 長讀、逐條 read 的甲基化去重建 clone 樹的已發表方法。
- 遺傳性：「可遺傳但會翻轉」。維持甲基化的保真度每個位點每次分裂約 99.85–99.92%；修正量測誤差後的估計更低，約 0.976。甲基化標記會回復，不符合 infinite-sites 假設；比 SNV 密很多，但雜訊也大很多。
- 本地資料（HCC1395 5kHz，chr7:27–29 Mb）：區間內 9 個 TP SNV，帶 ALT 的 reads 與同一 HP 上帶 REF 的 reads，整條 read 的平均甲基化差距都在 0.05 以內（−0.038 到 +0.046）。HP 內部也呈「一群全甲基、一群全未甲基」的 1 kb 區段只有 2/1609 個（0.12%），兩個都在 HOXA 區。在這個小區間裡看不到明顯的 clone 專一甲基化。
- 建議：先在真實資料上用局部區段重做 SNV 連鎖測試，確認有訊號，再決定要不要在 diplosim 加 opt-in 的 epiallele 功能。現在不建議直接加。

### 1. 文獻
(a) clone／譜系專一的甲基化
- Landau 2014, Cancer Cell（CLL，RRBS）：PDR（proportion of discordant reads）。CLL 的甲基化不一致普遍高於正常，屬於局部、隨機的失序，跟不良預後有關；主要是隨機的，不是 clone 專一的穩定狀態。PMC4302418
- Li 2016, Nature Medicine（AML）：連續 4 個 CpG 的 16 種組合定義 epiallele；多樣化在發病與復發時演變，跟遺傳突變負荷可互相獨立；bulk ERRBS，沒有建樹。doi 10.1038/NM.4125、PMC4938719
- Guo 2017, Nature Genetics（MHL）：147,888 個甲基化 haplotype block，用於 cfDNA 組織來源與腫瘤負荷，不分辨 clone。
- Gaiti 2019, Nature（CLL，scRRBS）：只用 epimutation 就能重建單細胞譜系樹，遺傳 subclone 落在不同 clade；甲基化帶 clone 訊號最直接的證據，但是單細胞。PMC6533116
- EPI-Clone（Scherer 等，Nature 2025）：單細胞標靶甲基化 >23 萬細胞；隨機 epimutation 的 CpG 可當 clone 條碼。
- MethylTree（2024–2025）：稀疏單細胞全基因組甲基化做譜系重建。PMC12806027
- Siegmund／Shibata 2009, PNAS（大腸癌腺體）：passenger methylation 當中性標記推腫瘤祖先。PMC2651202
- 本地 M08 BitPhylogeny 2015：每條 bisulfite read 的 methyltype 當一次抽樣，聯合推 clone 和樹；單一 locus 短讀，沒有真值樹。
(b) 從 bulk 甲基化推演化或做分解
- Barnes 2022, Nature Biotechnology（fluctuating CpG）：反覆翻轉的 CpG 當高時間解析度時鐘。
- Gabbutt 2025, Nature（EVOFLUx）：單一 bulk 甲基化 array 推 1,976 例淋巴癌演化動力學；推的是動力學參數，不是 clone 樹。
- ROCIT（本地 L01，Baker 2026，HiFi）：逐條 read 甲基化分腫瘤／正常，平均 AUC 0.933；不是 clone 對 clone。
- MethylBERT（Nat Commun 2025）：read 層級腫瘤分率估計。
(c) 長讀、分 haplotype 的甲基化
- 本地 B01（Liu 等 2026, Nat Commun，小鼠黑色素瘤 sublines，ONT）：每個內部分支 DMR 數跟累積 SNV 數相關（r = 0.842，p = 0.018）；樹先用 SNV 建好，DMR 事後放上去，沒有用甲基化建樹；分開定序的 sublines，不是 bulk。
- PoreMeth2（Genome Research 2025）：epiallele 多樣性加甲基化頻率推 DMR 是否受選擇，不處理 clone。
- 長讀癌症世代（Cell Genomics 2024，189 例）：分相的啟動子甲基化。PMC11605692
- ONT 會議資料（2023）：分相 CpG 甲基化建黑色素瘤 sublines 的樹，與 exome 樹一致；未經同儕審查。
效應量：維持保真度約 99.85–99.92% / 位點 / 分裂（Ushijima 2003）；模型估計約 0.976（Fu 2010）。找到的論文都沒有直接報告「多少比例 CpG 帶 clone 專一狀態」。

### 2. 本地資料探針（約 15 分鐘，4 線程內，沒有下載）
- 資料：/big8_disk/data/HCC1395/ONT_5khz_simplex_5mCG_5hmCG/HCC1395.cram 與 HCC1395BL.cram，chr7:27–29 Mb。tumor 21,438 reads，normal 15,836。CRAM 帶 MM/ML 但沒有 HP 標記；用 HCC1395BL_methyl_phase.vcf.gz 自己 haplotag（≥2 位點、多數比 4:1 以上），約一半 reads 沒分到 HP；tumor HP1:HP2 ≈ 7402:3865。
- 方法：修飾機率 ≥0.8 甲基化、≤0.2 未甲基化，其他捨棄；每條 read 在每個 1 kb 區段至少 5 個 CpG。
| | 全甲基 | 全未甲基 | 混合 | read 間雙峰 1 kb 區段（≥20 reads） | 其中 HP 內也雙峰 |
|---|---|---|---|---|---|
| tumor | 36.1% | 0.9% | 62.9% | 8 / 1609 | 2 / 1609（27.156、27.162 Mb，HOXA） |
| normal（LCL） | 13.6% | 3.4% | 82.9% | 10 / 1574 | 1 / 1574 |
- 兩個 HP 一致度差不多（tumor HP1 全甲基 35.4%，HP2 39.4%）。tumor 一致度比 normal 高，但 normal 是 LCL，不能當基準。
- SNV 連鎖：9 個 TP SNV，同 HP 上 ALT vs REF reads 的整條 read 平均甲基化差 −0.038 到 +0.046。限制：整條 read 平均稀釋訊號；同 HP 帶 REF 的 reads 可能來自拷貝增加的另一份拷貝；這些 SNV VAF 0.27–0.43，大多接近 clonal。
- 實驗室已有：/big8_disk/liaoyoyo2001/InterSubMod/analysis/feature_matrix_20260315.tsv，HCC1395 5kHz 30,367 個 SNV，|AlleleDelta| 中位數 0.018，>0.2 只有 1.2%；其文件寫明 AlleleDelta 會被 HP 混淆，甲基化目前只適合剔除 SNV 偽陽性。
- 限制：一個 2 Mb 區間，HOXA 不具代表性；HCC1395 細胞株有 LOH；haplotag 粗。

### 3. 判斷、模擬器需求、下一步
- 頻率夠（20 kb read 約 190 個 CpG）；遺傳性中等（逐位點翻轉約 1e-3 到 1e-2 / 分裂，會回復，加 ONT call 雜訊與隨機失序）。最可能有用的形式是「跟 SNV 在同一條 read 上共現的輔助標記」或「區段層級的 clone 狀態」，不太可能單獨建樹。本地小區間看不到 clone 專一訊號。
- 若要模擬（opt-in）：K 個 epi 區段（0.5–1 kb，10–30 CpG），每個 haplotype 一個 0/1 狀態；沿樹每次分裂以 μ_epi 雙向翻轉；區段內 CpG 跟著區段狀態走，加每 CpG 獨立失序率 d 與 ONT call 錯誤率 ε；輸出逐條 read 區段狀態；參數盡量只有 μ_epi 和 d。
- 下一個實驗：(1) HCC1395 5kHz 用 SEQC2 VAF 挑真正的 subclonal SNV（CCF < 0.8），只用 SNV ±2 kb 的 CpG 比同 HP 的 ALT 對 REF，跟置換檢定比；同時統計全基因組每 Mb 有幾個 HP 內雙峰區段（4 線程約 1 小時）。(2) 只有第 1 步有訊號時，才在 diplosim 加上述 opt-in 功能。
檔案：t2/scripts/meth_probe.py、t2/tumor.json、t2/normal.json；region BAM 約 320 MB（可刪）。
