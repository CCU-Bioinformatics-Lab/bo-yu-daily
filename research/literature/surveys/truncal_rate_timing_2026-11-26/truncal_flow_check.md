# 核對：附錄第 7 頁「癌化流程與 truncal 比例」示意圖（2026-11-27）

**結論：** 示意圖的大方向是對的：MRCA 帶的突變算 truncal，MRCA 之後的算 subclonal。這是 PCAWG 和 TRACERx 的定義。但有三個地方要修：
1. **truncal 指的是「所測細胞」的 MRCA，不是整顆腫瘤的 MRCA。** 決定是哪一個 MRCA 的是取樣（一塊 biopsy、8 株）、sweep 或瓶頸。瓶頸不是必要步驟（④）。
2. **①–③ 的順序不是固定的。** 老化、driver、暴露 signature 會同時、交錯發生。driver 可以有很多個，也可以在 MRCA 之後才出現。
3. **公式量到的不是示意圖畫的東西。** 實際算的是「bulk 判為 clonal 的 SNV ÷ 偵測到的 SNV」，這是觀測值，偏高，也和深度、exome 或 genome 有關。CONIPHER 的 `prop_truncal_snvs` 是模擬的真值參數，PCAWG 的 clonal fraction 是觀測值，兩者不能寫成同一個東西。另外，受精卵早期、正常組織也有的突變，會被 matched normal 扣掉，不進分子也不進分母。

**示意圖位置：** `report/2026_12_02_slides/gen_cancer_process.py:87-88`（括號文字），`project/slides/cancer-process.html:4`。公式頁：`gen_truncal_def.py:1-5`。

**標記：** 〔論文全文〕＝我從全文讀到原句（Europe PMC 全文 XML 轉成純文字，用關鍵字找到段落後讀整段）；〔論文摘要〕＝只讀了摘要；〔repo〕＝知識庫既有的內容；〔推論〕＝我的推論。WebFetch 經摘要工具轉述的部分另外註明。

---

## 0. 讀了哪些來源

| 來源 | 讀取層級 | 怎麼讀 |
|---|---|---|
| Gerstung 2020 Nature（PMC7054212） | 〔論文全文〕，只讀關鍵字附近的段落 | Europe PMC fullTextXML；關鍵字 most recent common ancestor、zygote/fertilized egg、decades、throughout、far from deterministic |
| Dentro 2021 Cell（PMC8054914） | 〔論文全文〕，只讀關鍵字附近的段落 | 同上；關鍵字 illusion、lower bound、clonal cluster、superclonal、0.9 |
| Frankell 2023 Nature（TRACERx421，PMC10115649） | 〔論文全文〕，只讀關鍵字附近的段落 | 同上；關鍵字 truncal、illusion of clonality、mutation loss、germline |
| Ju 2017 Nature（早期胚胎突變，PMC6169740） | 〔論文全文〕，只讀關鍵字附近的段落 | 同上；關鍵字 germline、tumour、shared |
| Coorens 博士論文 ch.3（Sanger，ftp.sanger.ac.uk/pub/resources/theses/tc16/chapter_3.pdf） | 〔論文全文〕（博士論文，沒經過同儕審查） | pdftotext；關鍵字 obscure、matched |
| Martincorena 2018 Science（PMC6298579） | 〔論文摘要〕逐字讀；本文句子是 WebFetch 轉述，沒有逐字核對 | Europe PMC 摘要；PMC 網頁經 WebFetch |
| Williams 2016 Nat Genet（PMC4934603） | 〔論文摘要〕 | Europe PMC 摘要；PMC 網頁被 reCAPTCHA 擋住 |
| Tomasetti 2013 PNAS、Gerstung 2020 細節 | 〔repo〕既有全文核對 | `truncal_rate_timing_2026-11-26/tomasetti2013_check.md`、`gerstung2020_check.md` |

**沒讀到（沒有開放全文，或沒取得）：** Jamal-Hanjani 2017 NEJM（Europe PMC 沒有 PMC 版本）、McGranahan & Swanton 2017 Cell 綜述、Coorens 2021 Nature 正式版、Lee-Six 2018／2019、Moore 2020（Europe PMC 沒有 PMC 版本）。這些只用 repo 既有的〔repo〕內容，或不引用。

---

## 1. 「truncal＝所測癌細胞 MRCA 帶的全部體細胞突變」是不是標準定義？clonal 等於 truncal 嗎？

**結論：** 是標準定義，但 MRCA 指的是「這次定序到的細胞」的 MRCA。clonal（單一樣本 CCF≈1）不等於 truncal（每個區域都 clonal）。單一 bulk 只能量到 clonal。

**定義的原文**
- TRACERx 421，Methods「Classifying the clonality of somatic mutations」：“we defined a mutation cluster as truncal if all other clusters could be nested within it; that is, if the mutation cluster has been assigned to the trunk node of the reconstructed phylogenetic tree. This corresponds to the most recent common ancestor (MRCA) cell of the tumour cells that we sequenced.”〔論文全文〕Frankell 2023
- 同一段：“Note that truncal mutations are defined as clonal mutations in every tumour region, but mutations that are clonal in a particular tumour region are not necessarily truncal.”〔論文全文〕Frankell 2023
- PCAWG，Results（Fig. 1 之前）：clonal 是 “common to all cancer cells”；subclonal mutations “are present in only a subset of cells and have occurred after the most recent common ancestor (MRCA) of all cancer cells in the tumour sample”〔論文全文〕Gerstung 2020。注意最後是 “in the tumour sample”。
- PCAWG ITH，Introduction：“Clonal mutations are shared by all cancer cells, whereas subclonal mutations are present only in a subset.”〔論文全文〕Dentro 2021
- 沒讀到 Jamal-Hanjani 2017 原文。repo 記錄：沒有多區域時，76% 的 subclonal 突變看起來像 clonal〔repo〕`tumor_evolution_processes_for_sim_2026-11-26.md:35`（標〔核對〕）。

**clonal 和 truncal 之間的四個落差**

| 落差 | 方向 | 原文或依據 |
|---|---|---|
| illusion of clonality（單一樣本） | subclonal 被算成 clonal → 比例偏高 | “Single-sample analyses can underestimate ITH because variants found to be clonal in one region may be subclonal in another (the “illusion of clonality”) … single-sample analysis establishes a conservative lower limit of ITH.”（Introduction）；5 個多區域前列腺腫瘤 “44% of variants are missed, and 26% of subclonal mutations appear to be clonal”（Results「Pervasive ITH」）〔論文全文〕Dentro 2021。TRACERx：“subclonal mutations present in 100% of cancer cells within at least one region, which would be incorrectly classified as truncal without multiregion sequencing”（Discussion）〔論文全文〕Frankell 2023 |
| 接近固定的 subclone | 和 clonal 群合併 → 比例偏高 | BayClone-C 方法：“we collapse all the CCF clusters with cluster means greater than 0.9 into a single clonal cluster”；PhyloWGS 去除 “superclonal” 群：clonal 群只有一個子群、而且子群的 SSM 至少多 3 倍時，“we assigned their SSMs to their single descendant”（STAR Methods，各方法說明）〔論文全文〕Dentro 2021。所以 CCF 0.9 以上的 subclone 可能被算成 clonal〔推論〕 |
| LOH／CNA 讓 truncal 突變消失 | truncal 被算成 subclonal 或消失 → 比例偏低 | TRACERx 的 PhyloCCF 是 “the fraction of cancer cells that either carry a SNV or which are estimated to have carried a SNV before a subclonal copy number loss of alleles carrying the SNV”；CONIPHER 要校正 “mutation losses”（Methods）〔論文全文〕Frankell 2023。HG008：共享 SNV 中 655 個可用拷貝數變少解釋，245 個在 LOH〔repo〕`hg008_evolution_knowledge_2026-11-26.md:46` |
| 偵測下限 | 低頻 subclonal 測不到，分母變小 → 比例偏高 | “provide a conservative lower bound because we are not powered to detect rare populations”（Results）〔論文全文〕Dentro 2021；nrpcc 10 時只能偵測 CCF ≥ 30%；CCF < 30% 的 subclone 漏 21% SNV〔repo〕`tumor_evolution_history_2026-11-05/03_mutation_rate_timing.md:161,166` |

---

## 2. 受精卵早期、癌化前的突變：會被扣掉，還是留下來？

**結論：** 生物上，MRCA 確實帶著從受精卵開始累積的全部突變，所以把「受精卵 → ①」畫進 truncal 括號，生物上是對的。但在實際計算中，正常組織也有的早期突變，會被 matched normal 扣掉，當成 germline。所以留在 truncal 分子裡的，只有「腫瘤那條譜系有、matched normal 沒有（或頻率太低）」的那一部分〔推論，依據如下〕。

- 體細胞演化從受精卵開始：“This process of somatic evolution begins in the zygote and only comes to rest at death”（Main）；Fig. 6 的時間軸 “Each timeline begins at the fertilized egg”（Methods「Cancer timelines」）；“fluid boundaries between normal ageing processes … and cancer evolution”（Discussion）〔論文全文〕Gerstung 2020。
- 胚胎早期突變在癌細胞裡「全有或全無」：“a breast cancer derives from a single somatic cell. Thus an early embryonic mutation would be expected either to be present in all cells of a breast cancer or in none … This was the pattern observed, with 37 mosaic mutations shared between the blood and the breast cancer from the same individuals, 105 non-shared and 21 uncertain”（Results）〔論文全文〕Ju 2017。所以腫瘤帶的胚胎突變，生物上屬於 truncal。
- 這些突變在正常血液 VAF 10–35%（第一次分裂約 25%）〔論文全文〕Ju 2017：“mutations … in the fertilized egg will show VAFs of ~25% … compared to ~50% for inherited heterozygous polymorphisms”。
- 用 matched normal 做 calling 會把它們遮掉：“a classic matched variant calling approach, for example when calling mutations in tumours by comparing to blood, will obscure some of the early embryonic mutations by virtue of their presence even in polyclonal aggregates of cells. Therefore, it is necessary to perform the variant calling in an unmatched fashion.”（§3.4 Reconstruction of phylogenies）〔論文全文，博士論文〕Coorens（Sanger）。
- TRACERx 用 VarScan2 somatic 比 “tumour and matched germline samples”（Methods「Somatic mutation calling」）〔論文全文〕Frankell 2023。正常樣本裡 VAF 明顯不為 0 的位點，somatic caller 通常不會叫成 somatic〔推論；VarScan2 的判定門檻沒有核對〕。
- **HG008：** matched normal 是同一人的正常胰臟和十二指腸組織〔repo〕`/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/README.md:45`。和腫瘤同器官的正常組織，最可能把共享的胚胎突變、甚至正常組織 clone 的突變扣掉〔推論〕。

**癌化前突變占 truncal 多少？**
- 自我更新組織的腫瘤，中位年齡病人的 passenger 突變有 68%（CLL）、57%（子宮內膜樣癌）、51%（大腸直腸癌）在起始前〔repo〕`tomasetti2013_check.md:11-16`（全文核對過）。限制：分母是 exome 偵測到的全部突變，不是 truncal；依賴假設的進展年數；胰臟、乳、卵巢癌不成立〔repo〕同檔 `:40-47`、`:56-58`。所以這個數字**不能套到 HG008（PDAC）**。
- 正常組織本身累積很多突變：腸幹細胞每年約 40–47 個〔repo〕`03_mutation_rate_timing.md:118,243`（Cagan 2022、Blokzijl 2016）。正常食道：“clones with cancer-associated mutations covered much of the epithelium, with NOTCH1 and TP53 mutations affecting 12 to 80% and 2 to 37% of cells”〔論文摘要〕Martincorena 2018。本文說每個細胞 20 多歲有數百個、晚年超過 2,000 個突變（WebFetch 轉述，沒有逐字核對）。
- 我沒找到直接量「truncal 中多少比例是癌化前」的研究。搜尋範圍：上列全文，加上 WebSearch（early embryonic mosaic matched normal germline tumour clonal）。

**對示意圖的含意：** 括號的生物意義對了，但要加一句：「正常組織也有的突變，會被 matched normal 扣掉」。另外 ★★★★「通常最多」只對自我更新組織、高齡病人有證據〔推論〕。

---

## 3. ①→②→③→④ 的順序固定嗎？一定要有瓶頸才有 MRCA 嗎？

**結論：** 順序不固定。瓶頸也不是必要的：任何一組細胞都有 MRCA。sweep、瓶頸和「取哪些細胞」只決定 MRCA 落在什麼時候。

- **signature 一直在作用：** “The mutational spectrum changes significantly throughout tumour evolution in 40% of samples”（Abstract）；外源 signature “predominantly active in the early clonal stages”，APOBEC “increases … from the early to late clonal stages”〔論文全文〕Gerstung 2020（另見〔repo〕`gerstung2020_check.md:101,118`）。所以 ③ 不是 ② 之後才有的一段：吸菸、UV 可以在 driver 之前，甚至造成 driver；APOBEC、MMR 會延續到 MRCA 之後〔推論〕。
- **driver 有很多個，而且可以在 MRCA 之後：** TRACERx “each tumour contained 4.2 truncal and 2.8 subclonal driver mutations”（Results）〔論文全文〕Frankell 2023。PCAWG 的 driver 時序是機率性的偏好順序，“none of these trends is absolute … cancer evolution follows trends, but is far from deterministic”（Discussion）〔論文全文〕Gerstung 2020。正常食道在癌化前就有 NOTCH1、TP53 clone〔論文摘要〕Martincorena 2018，所以 driver 也會出現在「正常幹細胞」階段。
- **MRCA 一定存在：** 單一 driver 起源的腫瘤，每一組取樣細胞都有一個共同祖先。這是定義上的事實〔推論〕。Gerstung 用 MRCA 當定義（“after the MRCA of all cancer cells in the tumour sample”），不要求瓶頸〔論文全文〕。
- **sweep 或瓶頸決定 MRCA 的時間：** “Late clonal expansions, spatial segregation, and incomplete selective sweeps result in genetically distinct cellular populations”（Introduction）〔論文全文〕Dentro 2021。sweep 完成時，MRCA 往後移，新 MRCA 之前的突變全變 truncal〔推論〕。HG008 truncal 帶 platinum signature，表示所測細胞的 MRCA 活在化療之後〔repo〕`tumor_evolution_processes_for_sim_2026-11-26.md:14`。這是 HG008 的特例，不是通則。
- **中性生長時也有 MRCA，但沒有後續 sweep：** “all clonal selection seemingly occurred before the onset of cancer growth”〔論文摘要〕Williams 2016。

**對示意圖的含意：** ④ 畫成必經的一步，會讓人以為「沒有瓶頸就沒有 truncal」。應改成「sweep、瓶頸或取樣決定 MRCA」。①②③ 應畫成重疊的時段，不是串聯。

---

## 4. 「MRCA 之後全部算 subclonal」對嗎？取樣怎麼改變 MRCA？

**結論：** 照定義是對的（Gerstung 的 subclonal 就是 “occurred after the MRCA”）。但「之後」要以**所測細胞**的 MRCA 為準，而且觀測上有兩種例外。

- **取樣決定 MRCA：** TRACERx 寫的是 “the MRCA cell of the tumour cells that we sequenced”〔論文全文〕Frankell 2023。只取一塊 biopsy 時，MRCA 是那一塊的共同祖先，可能比整顆腫瘤的 MRCA 晚。多出來的那段在單區域看起來是 clonal（illusion of clonality），所以單樣本的 truncal 比多區域高〔論文全文〕Dentro 2021、Frankell 2023。
- **HG008：** 8 株是 8 顆細胞的譜系，MRCA 是這 8 顆細胞的 MRCA〔repo〕`hg008_evolution_knowledge_2026-11-26.md:63`（解釋 E）。分母不同，比例差很多：只算 1+1、主線 4 層是 97.7%；8 株全部 12,580 個 SNV 是 61.9%–66.0%〔repo〕同檔 `:16-31`。bulk 和 119 顆單細胞來自第 23 代，8 株來自第 14、19 代〔repo〕同檔 `:40`，所以「所測細胞」也不同。GIAB 的 truncal 要在第 41 代的 HiFi 也看得到〔repo〕同檔 `:45`。
- **例外 1：MRCA 之後的 sweep。** 某個 subclone 在取樣時已完全固定，它的突變在樣本中就是 truncal。這時 MRCA 就往後移了，所以定義仍成立，但示意圖的 MRCA 位置會跟著移〔推論〕。沒有完全固定（CCF > 0.9）時，可能被方法併入 clonal 群〔論文全文〕Dentro 2021 STAR Methods（見第 1 節）。
- **例外 2：truncal 突變後來被 LOH 刪掉。** 在某些 subclone 裡消失，觀測上像 subclonal〔論文全文〕Frankell 2023（PhyloCCF 的定義）。
- **示意圖把 A → B 畫成直線，只是一個例子。** 真實歷程多分支：兩個 subclone 是兄弟的機率是親子的 3.11 倍〔repo〕`tumor_evolution_processes_for_sim_2026-11-26.md:43`（Dentro 2021）。

---

## 5. 實際算出的 truncal 比例和示意圖量的是同一件事嗎？

**結論：** 不是。示意圖畫的是真值：MRCA 之前和之後的全部突變。實際算的是觀測值：bulk 判成 clonal 的 SNV ÷ 偵測到的 SNV。觀測值大多偏高，而且受取樣、深度、定序範圍、matched normal 影響。

| 偏差 | 方向 | 依據 |
|---|---|---|
| 低頻 subclonal 測不到（分母變小） | 偏高 | Dentro 2021 “conservative lower bound”〔論文全文〕；中性尾巴的 subclonal 數 ∝ (1/f_min − 1/f_max)，偵測下限 f_min 直接改變比例〔repo〕`truncal_rate_timing_2026-11-26/summary.md:21-29`（公式來自 Williams 2016，repo 標〔摘要〕） |
| illusion of clonality、接近固定的 subclone（分子變大） | 偏高 | 第 1 節 |
| 已偵測 subclone 內漏掉的 SNV | 偏高 | PCAWG 只補已偵測 subclone 內漏掉的 SNV，不補沒偵測到的 subclone〔repo〕`03_mutation_rate_timing.md:167` |
| LOH／CNA 刪掉 truncal 突變 | 偏低 | Frankell 2023〔論文全文〕；HG008〔repo〕 |
| exome 與 genome | 分母、分子都變（只算外顯子） | TRACERx 是 WES，中位深度 416×〔論文全文〕Frankell 2023 Methods；PCAWG 是 WGS 中位約 46×〔論文全文〕Dentro 2021。深度不同，偵測下限不同，比例不能直接比〔推論〕 |
| matched normal 扣掉早期、正常組織共有的突變 | 分子變小 | 第 2 節〔論文全文〕Coorens；〔推論〕 |
| 分母選法（只算 1+1、只算主線） | 可以很大 | HG008 97.7% 對 61.9–66.0%〔repo〕`hg008_evolution_knowledge_2026-11-26.md:24,29` |
| PCAWG open 表再分析 | 數字和論文對不上 | 〔repo〕`03_mutation_rate_timing.md:167`、`lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/README.md` |

**公式頁的問題：** `gen_truncal_def.py:5` 寫「Definition matches CONIPHER `prop_truncal_snvs` and PCAWG」。兩者層級不同：
- CONIPHER 的 `prop_truncal_snvs` 是模擬器的**真值輸入**：把 SNV 切一部分放到 trunk 邊〔repo〕`diplosim/src/evolution.rs:273-281`（移植自 CONIPHER `evolution.py:48`）；TRACERx 模擬範例設 0.86 或 0.2〔repo〕`research/simulation_pipeline_research/upstream/TRACERx_simulation_tool/scripts/make_tx_simulations.ipynb:1044`、`simulate_evolution.ipynb:280`。
- PCAWG 的 clonal fraction 是**單一樣本的觀測值**。
- 公式本身（clonal ÷ (clonal＋subclonal)）兩邊寫法一樣，但一個是真值、一個是觀測。要分開寫（Q3、N1）〔推論〕。另外 Gerstung 的 clonal 是 point mutations（SNV＋indel），不是只有 SNV〔repo〕`gerstung2020_check.md:156`。

---

## 6. 判定表

| 元素 | 判定 | 理由 | 建議改寫（≤ 20 字） |
|---|---|---|---|
| 受精卵（起點） | 合理 | 體細胞演化從受精卵開始（Gerstung 2020） | — |
| ① 正常老化 ★★★★ | 過度簡化 | 「最多」只在自我更新組織有證據；胰臟不適用；和正常組織共有的部分會被 matched normal 扣掉 | 癌化前累積（量依組織而異） |
| ② driver ★ | 過度簡化 | 常有多個 driver（TRACERx 4.2 個 truncal），也有在正常組織或 MRCA 之後才出現的 | 多個 driver，散在各段 |
| ③ 環境／治療 signature | 需修正 | signature 和 ①② 同時作用，也延續到 MRCA 之後；治療 signature 在 truncal 是 HG008 的特例 | 暴露 signature 全程交錯 |
| ①→②→③ 的順序 | 需修正 | 順序不固定（“far from deterministic”） | 三者重疊，不是串聯 |
| ④ 瓶頸（3 顆留 1 顆） | 需修正 | MRCA 一定存在；sweep、瓶頸或取樣只決定 MRCA 的時間 | sweep／瓶頸／取樣定 MRCA |
| MRCA＝main | 合理，要加限定 | 是「所測細胞」的 MRCA（TRACERx 原文） | 所測細胞的共同祖先 |
| ⑤ 之後生長 → A → B | 過度簡化 | 直線只是例子；真實歷程多分支 | 之後分支生長（例：直線） |
| 括號「都算進 truncal（①–④）」 | 過度簡化 | 生物上對；計算上會扣掉 matched normal 共有的突變，也會漏掉被 LOH 刪掉的 | MRCA 帶的、正常組織沒有的 |
| 括號「算進 subclonal」 | 合理，有例外 | 照定義正確；觀測上可能看起來像 clonal（illusion、CCF > 0.9 合併） | 真值 subclonal，觀測可能像 clonal |
| 公式 clonal ÷（clonal＋subclonal） | 需修正 | 實際值是單樣本觀測，偏高，依深度與範圍；CONIPHER 參數是真值、PCAWG 是觀測，不能寫成同一個 | 真值≠觀測：bulk 值偏高 |

（「真值 subclonal，觀測可能像 clonal」是 16 字；其餘都在 20 字以內。）

---

## 7. 找過但沒找到

- 在 Gerstung 2020、Dentro 2021、Frankell 2023、Ju 2017 的全文中，用 truncal＋normal、pre-neoplastic、embryonic 搜尋，沒找到「truncal 突變中多少比例在癌化前」的直接量測。
- 在 WebSearch（關鍵字：early embryonic mosaic mutations matched normal filtered germline tumour clonal）中，沒找到同儕審查論文明確寫「matched normal 會把共享的胚胎突變當成 germline 扣掉」的句子；只有 Coorens 博士論文寫出這一點（見第 2 節）。正式發表版 Coorens 2021 Nature 在 Europe PMC 沒有開放全文，沒讀。
- 在 Frankell 2023 全文中，用 germline VAF、in the germline sample 搜尋，沒找到 matched normal 允許的 alt read 門檻。VarScan2 的判定細節沒有查。
- Jamal-Hanjani 2017 NEJM 在 Europe PMC 沒有開放全文。76% 這個數字只引用 repo 的〔核對〕紀錄。
- Williams 2016 的 PMC 頁被 reCAPTCHA 擋住，只讀了摘要。f_min、f_max 的定義仍是 repo 的〔摘要〕層級。
- 沒查 long read 量 truncal 比例的研究。repo 先前在 PubMed、WebSearch 到 2025 年內沒找到〔repo〕`03_mutation_rate_timing.md:267`。

---

## 摘要（≤ 10 行）

1. 「truncal＝MRCA 帶的突變」是標準定義（TRACERx、PCAWG 原文），但 MRCA 是「所測細胞」的 MRCA。
2. 單一 bulk 的 clonal ≠ truncal：illusion of clonality（26% subclonal 看似 clonal）、CCF > 0.9 被併入、偵測下限讓比例偏高；LOH 刪掉 truncal 讓比例偏低。
3. 受精卵早期、正常組織共有的突變：生物上是 truncal，但會被 matched normal 扣掉（Coorens 博士論文；Ju 2017 的全有或全無）。
4. 「①老化最多」只在自我更新組織有證據（Tomasetti 51–68%），胰臟不適用。
5. ①②③ 不是串聯：signature 全程作用，driver 有多個、也會在 MRCA 之後才出現。
6. 瓶頸不是必要步驟：MRCA 一定存在；sweep、瓶頸、取樣只決定它的時間。
7. 「MRCA 之後＝subclonal」照定義對，但觀測上可能看起來像 clonal；A→B 直線只是例子。
8. 公式頁把 CONIPHER `prop_truncal_snvs`（真值輸入）和 PCAWG clonal fraction（觀測值）寫成同一個，要分開。
9. 判定（11 項）：合理 1 項、合理但要加限定 2 項、需修正 4 項、過度簡化 4 項（見第 6 節）。
10. 全文讀了 Gerstung、Dentro、Frankell、Ju、Coorens（關鍵字段落）；Martincorena、Williams 只讀摘要。
