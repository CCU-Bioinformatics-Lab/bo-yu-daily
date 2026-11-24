# 學習網站各癌種圖的原文查證（2026-11-07）

用途：網站第三幕（`site/ch_e.py`）重畫成「主幹＋分枝」樹之前，逐項回原文核對。每組由一個子代理查證，主 agent 收錄重點。引句是子代理回報的英文原文片段，未逐字重抓；重要數字已在下方標出主 agent 是否另外核對。

判定：支持／部分支持／不支持／原文沒提。證據類型：直接比較、多區域或單細胞樹、跨病人排序、分子時鐘、數學模型、縱向取樣。

## 第 2 組：胰臟癌、前列腺癌、GBM、黑色素瘤

讀取範圍：全文 C-15 Notta（PMC5446075）、C-16 Yachida（PMC3148940）、C-17 Baca（PMC3690918）、C-18 Gundem（PMC4413032）、C-01 Gerstung（PMC7054212）；只讀摘要 C-19 Körber 2019、C-20 Shain 2015。

### 胰臟癌
- PanIN 前驅：**不支持**。兩篇都沒定序 PanIN；Notta 質疑 PanIN 線性路線（"some PCs may not progress through a linear series of PanIN lesions"，Discussion）。改成「起始突變」。
- 「一次分裂錯誤，多個 driver 同時壞」：**部分支持**。三分之二有分裂錯誤相關的複雜重排（"Two-thirds of tumours harbour complex rearrangement patterns associated with mitotic errors"）；「同時打掉」只在一部分病例（"In a subset of cases… simultaneous… knockout"；16%（17/107）同時有 KRAS、CDKN2A、TP53、SMAD4 的 allelic alterations）。原文是 "a single or few cataclysmic events"。
- 非轉移 founder、取得轉移能力：**支持**（Yachida）。
- 「≥10 年」：**位置錯**。是起始突變到 parental non-metastatic founder（"at least a decade between the occurrence of the initiating mutation and the birth of the parental, non-metastatic founder cell"，平均 11.7 年），不是從分裂錯誤起算。「≥5 年」支持（平均 6.8 年，之後到死亡平均 2.7 年）。都是數學模型。Notta 主張轉移潛伏期很短，和 Yachida 衝突。
- 分枝：parental clone 已帶 KRAS、TP53、SMAD4（founder mutations 平均 64%）；轉移的 subclone 已存在於原發腫瘤中，沒有一致的基因特徵。Yachida 只有 7 名第四期病人（尸檢）。
- hap：原文沒提。建議狀態：**還在爭論**（Notta 與 Yachida 衝突）。

### 前列腺癌
- chromoplexy：**部分支持**。50/57（88%）有五個以上重排的 chromoplectic chain；作者稱 "putative process"；可以多輪，也發生在後來的 subclone。mode 改成「幾次爆發」（"a handful of discrete events"）。
- 轉移灶互相播種：**支持**（Gundem："Metastasis-to-metastasis spread was found to be common… in five cases, through the transfer of multiple tumour clones"）；8/10 有轉移到轉移；17 個 AR amplification 只有 1 個在樹幹。
- 主幹（Baca 跨病人 consensus）：NKX3-1 或 FOXP1 缺失、TMPRSS2-ERG 融合在先，接著 CDKN1B 或 TP53，最後 PTEN 缺失（常是 subclonal）。Gundem 的 mother clone 含 40–90% 突變與多數 driver。作者不能排除從原發未偵測到的 subclone 播種。
- hap：原文沒提。建議狀態：確定，但註明 10 人小樣本。

### GBM
- 最早事件：**部分支持**。原文是 +7、−9p、−10 其中一個或多個（Körber）；Gerstung：chr10 loss、TP53、EGFR 常早於 +7／19／20。
- 「可能在發育期」：支持（Gerstung，6–39 次分裂，分子時鐘）。TERT 較晚、快速生長的前提：支持（Körber 摘要）。復發沒有固定模式、從 oligoclonal 長回：支持。
- 「最多診斷前 7 年」：**位置錯**，是腫瘤起源時間，不是兩步之間。且與 Gerstung 的發育期推論不一致。
- 90% 指 chr7、19 或 20 其中之一，分析 n=34 個有 trisomy 7 的樣本。
- hap：原文沒提。建議狀態：**還在爭論**（起源時間兩說）。

### 黑色素瘤
- 痣 BRAF V600E、侵襲期 CDKN2A 雙等位、晚期 PTEN／TP53：**支持**（Shain 摘要）。
- TERT 77%：**部分支持**，是中間病灶「加上」原位癌的合計；圖漏了中間病灶富含 NRAS 等 driver。
- 「路線很清楚」過度概括：原文 "distinct evolutionary trajectories for different melanoma subtypes"。UV 各階段都有：支持。
- 分枝：進展後出現 genetically distinct subpopulations；其他細節原文沒寫。證據是同一病灶相鄰區域的直接比較。
- hap：原文沒提。建議狀態：確定（標註亞型不同）。

## 第 4 組：神經母細胞瘤、Wilms、HCC、膀胱癌

讀取範圍：全文 C-29 Körber（PMC10101850）、C-33 Coorens、C-37 Brunner（PMC6837891）、C-40 Faltas；只讀摘要 C-30、C-31、C-32、C-34、C-35、C-36、C-38、C-39。

### 神經母細胞瘤
- 懷孕前三個月 aneuploidy（ECA）：支持，時間是分子時鐘＋模型校正。
- 出生一年內 MRCA：部分支持，模型只擬合 high-risk 腫瘤。
- 「良性」：**不支持**，原文是 favorable prognosis。改「預後好：短演化」。「惡性」改「預後差：長演化，81% 取得端粒維持」（早 MRCA 12%、晚 MRCA 81%）。
- 端粒維持在 ECA 與 MRCA 之間取得（晚 MRCA 類）。MRCA 之後原文沒有分枝細節。
- 1p 在 genome doubling 之前：只限 near-tetraploid 腫瘤（11/12）。
- 1p 親源有爭議：支持。建議狀態：確定（兩類演化，有驗證 cohort），時間標「模型」。

### Wilms
- 胚胎期 clonal nephrogenesis：部分支持，「早於左右腎原基分開」只由 2 名雙側病童證明；單側不能定時。
- H19 甲基化畫成 clone 之後的下一步：**不支持順序**，"hypermethylation pervaded the entire clone"，應在同一段主幹。
- 有兩條路徑：clonal nephrogenesis，或直接 11p15 LOH，兩者幾乎互斥。
- 58%：分母錯，是 12 份有 clonal nephrogenesis 的組織中 7 份。14/23（61%）支持。
- 分枝：多個腫瘤或雙側腫瘤從同一主幹在不同時間分出。證據是同病人正常腎、血液、腫瘤的直接比較。建議狀態：確定（只限 61% 病例），要畫另一條路徑。

### HCC
- 肝硬化 mm 大 clone、chromothripsis：存在支持，但**不支持是 HCC 的祖先**（"synchronous, clonally unrelated HCCs"；clone 沒有和遠處 HCC 共享）。要畫成旁邊獨立的 clone。
- DN 的 TERT 10.5%、小 HCC 的 TP53 23%、CTNNB1 11%：支持（C-38，跨病人排序）。C-37 在肝硬化和正常肝沒找到 TERT。
- 35%：是多結節病人中 35% 有肝內轉移；肝內轉移保留 85% 突變。
- 中性演化（20 clone）只來自一個腫瘤（C-36，n=1），和 C-38 的主幹模型衝突。
- hap：原文沒提。建議狀態：還在爭論。

### 膀胱癌
- 正常尿路上皮被選擇的 clone：存在支持，**祖先關係原文沒提**；2,097 個微切片來自 20 人（5 人有膀胱癌），不能全稱「正常」。
- 早早分枝、轉移：支持（Faltas："both branching evolution and metastatic spread are very early events"；每棵樹的原發腫瘤都是一個分枝）。化療後 APOBEC 富集：支持。16 組只有 28.4% 突變共享。
- 分枝：founder clone 在主幹；一例診斷時已有至少 5 波 clonal expansion，一支去淋巴結、另一支後來產生遠端轉移；化療後部分分枝消失。作者自述可能有其他解讀。
- hap：原文沒提。建議狀態：還在爭論（只在化療晚期 cohort）。

## 第 5 組：共同規律 5 張圖

- **years_before：** 腎改成 30–50 年區間（t(3;5)，36% 病人的多數，分子時鐘）；胰臟是「起始→轉移能力 ≥15 年」，不是到診斷；大腸 17 年是大 adenoma→晚期癌；STIC 7 年是 STIC→卵巢癌起始；這三條不符合「診斷前」軸。HGSOC WGD >10 年支持，但原文寫 ovarian adenocarcinoma；GBM 最多 7 年支持；神經母細胞瘤「最早可在懷孕前三個月」。
- **trunk_drivers：** 22/7/53/17、29/5/56/8、12 倍、8 倍、9 個／約 35 個基因都支持；分母是 2,583 個樣本。95.1% 的分母是 1,705 個有檢測力的 genome，作者稱保守下界；9.0% 那組 driver（3,933）和 5,913 不是同一組；85% 有 subclone 的樣本沒有 subclonal driver。
- **modes_map：** 膀胱引用 C-39（正常組織），不支持；Barrett's 和 C-27 相反（62.5% 經 genome doubling，不是逐步）；大腸 adenoma、AML 沒引用來源（應補 C-04、C-24）；肝只有 n=1；肺是「樹幹後分枝」，原文沒說「很早」；腎 7 亞型，高度分枝只是其中幾型；胰臟只有一部分，且和 C-16 衝突。
- **parallel_haps：** 「每個腫瘤」只對 C-14 的樣本成立（多為 PDX）；parallel 定義含 gain，>1% 細胞即算；平均只有 6%／15%／7% 片段有平行 CNA。C-14 也用 nanopore 驗證部分重排。乳癌例子只有一個腫瘤的 chr2。
- **parent_controversy：** Caron 2001 的 205 例 P = 0.0002 只限 MYCN 單拷貝的小缺失；MYCN 擴增大缺失親源隨機。「小研究偏媽媽，大研究沒偏向」**不支持**。Wilms「69% IGF2 兩份都打開」不支持，原文是 H19 或 IGF2 其一或兩者雙等位表現。「大部分癌症沒看到固定偏向」這四篇沒提，要另引或標推論。

## 第 3 組：HGSOC、AML、CLL、EAC

讀取範圍：全文 C-21、C-22、C-23、C-24、C-25、C-27、C-28；C-01、C-02、C-14 全文 grep；C-26 只讀摘要。

### HGSOC
- p53 signature／STIC 是前驅：支持（C-21，同病人直接比較，5 人＋4 人只取 STIC）。STIC 已有多數腫瘤突變（TP53、BRCA1/2、PTEN）：部分支持。
- 「約 7 年」：**位置錯**，是 STIC→卵巢癌起始，平均 6.5 年（1.4–10.7），數學模型。卵巢癌起始→轉移平均 2 年。
- WGD >10 年：是 PCAWG 跨病人中位數（ovarian adenocarcinoma），C-21 沒提 WGD；**不能畫在 STIC 之後**，樹上位置還不知道。
- 分枝：p53 signature／STIC 含祖先 clone；STIC、輸卵管癌、卵巢癌內部各自分枝；轉移幾乎不新增突變。平行事件：gain 比 loss 常見，「丟掉」改「增加或丟掉」。
- 建議狀態：輸卵管起源與 TP53 主幹確定；WGD 位置還不知道。

### AML
- HSC 累積背景突變、preleukemic HSC、再加 1–2 個合作突變：支持（C-22、C-23）。preleukemic HSC 是診斷時、治療前分離。
- 化療沒清除 founding clone：支持（8 對）。復發兩種：3/8 founding clone 直接延伸，5/8 由小 subclone 長大；4/8 原發 subclone 在復發消失。「從 preleukemic HSC 復發」只是推測，還不知道。
- 分枝：founding clone 在主幹，subclone 都由它衍生。hap：原文沒提。建議狀態：確定（8 人）。

### CLL
- MYD88、+12、del13q：各自在帶有的樣本中 80–100% clonal，**不是三者一起出現**；主幹寫「其中之一」。SF3B1、TP53 多為 subclonal：支持（跨病人排序，149 人）。
- 化療後 10/12、未治療 1/6；subclonal driver 獨立風險（HR 3.61）；擴張的 driver 治療前已可測到：支持（縱向，18 人）。
- 分枝：有分枝演化的 11 人中 5 人是兄弟 subclone 並存；未治療 6 人中 5 人多年平衡。hap：原文沒提。建議狀態：確定。

### EAC
- Barrett's 多株、TP53 早、WGD 62.5%（TCGA 重新分析）、放大較晚、54/60 TP53 在加倍前：支持。
- 單一路徑：**部分支持**，原文寫有兩條路徑（CDKN2A→TP53 漸進；TP53→WGD→放大）。
- 分枝：共同祖先很短，BE 與 EAC 重疊常 <20%（13/23）；3/4 例 BE 與 EAC 帶不同 TP53 突變；5 人中 2 人非 dysplastic BE 和 EAC 無關。hap：原文沒提。建議狀態：還在爭論。

## 第 1 組：大腸直腸癌、NSCLC、ccRCC、乳癌

讀取範圍：全文 C-01、C-05、C-06、C-08、C-09、C-10、C-11、C-12、C-13、C-14；只讀摘要 C-04、C-07。

### 大腸直腸癌
- APC → KRAS → 17p／TP53 → SMAD4：支持（C-01 跨病人排序）。SMAD4「變成癌」：**不支持**，改「較晚」。KRAS 在 adenoma 和癌頻率相近，只有 TP53 例外（C-06）。
- 17 年：支持（C-04 摘要，分子時鐘＋臨床觀察，大 adenoma → 晚期癌）。
- Big Bang：部分支持；C-05 也寫 "Not every tumor may exhibit Big Bang dynamics"，推論用 ABC＋3D 模型。15 個腫瘤（4 adenoma＋11 carcinoma）349 個腺體。
- 分枝：APC 多在主幹；TP53 只在癌的主幹；adenoma 的 subclone 分得很開、driver 未擴散全體；癌的私有突變散布全腫瘤，樹接近星形。WGD 在數個 driver 之後。
- 建議狀態：主幹順序確定；Big Bang 是否普遍還在爭論。

### NSCLC
- 主幹 driver：**改成 EGFR、MET、BRAF、TP53**（C-07 "almost always clonal"）；KRAS、TP53 在 C-08 也有 subclonal 選擇。
- 吸菸 signature 在主幹活躍（C-08）；「早期較多」來自 C-01（LUAD SBS4）。
- WGD 77%：支持，但不一定在主幹：19% 有 subclonal WGD，10% 在平行分枝上有多次。
- 轉移 25%：**位置錯**，是在最後一次 clonal sweep 之前從主幹分出；74.6% 晚期分出；32% 多 clone 播種；「小於 8 mm」來自模擬。
- 分枝：>75% 有後期異質 driver（PIK3CA、NF1 等）；CDK4、FOXA1、BCL11A 平行 SCNA。建議狀態：確定。

### ccRCC
- 3p 丟失＋5q 增加（36%，常經 chromothripsis）在兒童／青少年：支持。3p 丟失本身幾乎所有腫瘤都有。
- 「數十年」：**位置要改**，是 3p 丟失到 MRCA（"years to decades"），或到診斷 30–50 年；雙等位 VHL 失活到診斷 15–30 年（模型）。
- VHL 第二擊在 3p 丟失之後、總在主幹：支持（"typically" 是推論）；77/106 VHL clonal，11 個 VHL wild-type。
- 演化模式：**依亞型不同**（從多 driver 早固定、快速轉移，到高度分枝 >10 subclonal driver；VHL mono-driver 型幾乎不分枝）。clone 中位數 4（1–23）。
- 分枝：PBRM1 → SETD2、PI3K 或 SCNA；BAP1 不和其他 driver 在同一 subclone；平行演化常見。親代 3p：全文搜 parental 0 筆。

### 乳癌
- C-12 的 21 例是**混合亞型**（ER+、HER2+、BRCA1/2、3 例 TNBC），50–95% dominant subclone 不能標成 TNBC 特徵；「觸發診斷」是作者推論。
- TNBC CN 早期一次爆發、之後 clonal stasis：支持（C-13，12 人單細胞），但和 C-12、C-01「CIN 持續進行」衝突。
- 「突變慢慢累積」排在 CN 爆發之前：原文沒提。
- 平行 CNA：C-14 是 7 例 TNBC＋16 例 HGSC（含 PDX），gain 也算；C-12 只有一例 chr2 兩條各被等比例丟掉。
- 分枝：TNBC 主幹長（24–132 個 CNA），後期 subclone 只差 1–3 個 CNA；混合亞型的主幹含 PIK3CA、TP53、ERBB2／MYC／CCND1 放大。建議狀態：還在爭論。

## 所有組的共同修正
- 「爸媽兩條」寫「沒找到親代偏向」的，一律改成「原文沒有分析爸媽來源」；只有 C-12、C-14（平行 CNA）和 C-29–C-34（1p36、11p15）真的有親代或 haplotype 資料。
