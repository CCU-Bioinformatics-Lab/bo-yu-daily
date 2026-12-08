# HG008 演化樹背後的腫瘤演化知識（2026-11-26）

**問題：** HG008 觀察到的是近直線的樹（4 層、約 98% truncal）。這個觀察背後可能是什麼演化過程？哪些解釋有實驗支持？目的是替「從癌症演化角度重新檢視模擬參數」（11-25 週會第 2 項，Q2、Q4、Q5）打底。這份文件不討論驗證方法。

**結論：**
- 「約 98% truncal」大半來自計算方式，不能當成 HG008 或胰臟癌的生物常數。
- 有實驗支持的解釋有三個：取樣前的瓶頸與培養中的選擇、偵測極限、只抽 8 顆細胞。每個都有盲點，現有資料分不出哪一個是主因。
- 對模擬器的含意：參數要描述「生長、選擇、瓶頸、取樣、偵測」這些過程，HG008 的 4 群與 98% 是要比較的輸出，不是輸入。

**方法與證據等級：**
- 4 個 subagent 分頭查：HG008 本身、胰臟癌演化、細胞株培養演化、觀察與完整歷程的落差。主 agent 回查本機檔案。
- 胰臟癌與細胞株兩組的引文，subagent 從全文逐字擷取，存在 scratchpad（不進 repo）。主 agent 抽查 2 句，與全文相符：Yachida「mean of 64%, range 48-83%」、Ben-David「45% of all observed mutations were determined to be subclonal」。
- 其他網頁引文標 〔subagent 擷取〕，引用到投影片前要回原文核對。
- 文獻大多是 short read、exome 或 panel，只能當背景，不能當驗證參考（需求表：long read only）。

## 1. 「約 98% truncal」怎麼算出來的 〔實測，已核對〕

- 來源：`lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim/README.md:22-37`。
- 分母是「嚴格 1+1」組：NIST bulk 是 1+1、8 株的 PURPLE 都是 1+1，而且 SNV 落在參考樹**主線的 4 層**上。共 3,381 個：
  - truncal：3,302
  - L111：72
  - L48：5
  - L16：2
- 3,302／3,381 = 97.7%，設成 `--prop-truncal-snvs 0.98`。
- **分母排除了三類 SNV，所以這個比例接近 98% 有一部分是定義造成的：**
  - 各株的 private SNV（225–792 個／株）。
  - 側枝的 SNV，例如 {2D6, 2E6}、{SC24, SC9}。
  - 非 1+1 區。
- 不限 1+1 重算（2026-11-26）：8 株全部 12,580 個 SNV 中，truncal 占 61.9%（exact）–66.0%（dollo，把缺席當丟失）；只算主線 4 層是 93.5%；private 3,593 個〔實測〕`lab_report/hg008_tree/2026-11-26_hg008_full_tree_composition/`。
- 胰臟癌病人跨病灶的 founder 比例平均 64%（48–83%，n=7）〔論文〕Yachida 2010, doi:10.1038/nature09515。
- **結論：** 98% 是「bulk 1+1、只算主線」的比例。不同的分母，比例差很多。報告時要寫出分母。

## 2. HG008 本身的事實

| 項目 | 內容 | 來源 |
|---|---|---|
| 腫瘤 | 胰頭原發 PDAC，ypT2 N1，3.2 cm；61 歲女性 | 〔論文〕Sci Data PMC12267650〔subagent 擷取〕 |
| 取樣前治療 | gemcitabine + cisplatin，之後 capecitabine 加放療；2020-12 在 MGH 切除。腫瘤是治療後殘留 | 同上 |
| 建株 | 約 50 mg 組織解離；至少養 20 代才算細胞株 | 同上 |
| 批次 | bulk 與 119 顆單細胞：MGH 0823p23（第 23 代）。8 株：NIST 收到第 13 代後，在第 14、19 代挑單細胞，再養 7–15 代 | 〔repo〕`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/HOW_TREE_WAS_BUILT.md:14-22` |
| Driver | KRAS G12V（含 2 Mb 串聯重複）、TP53 K132T（另一份缺失）、CDKN2A 缺失、SMAD4 frameshift；作者說「all of which appear to be in all tumor cells」 | 〔論文〕Sci Data〔subagent 擷取〕 |
| 倍性 | 低二倍體，LOH 多；PURPLE ploidy 1.48–1.68，沒有 WGD | 〔實測〕8 株 `*.purple.purity.tsv` |
| WGD | 培養中才出現，比例隨代數上升：第 21 代 9／40 細胞，第 53 代 28／40 | 〔論文〕bioRxiv 10.64898/2026.05.01.722316〔subagent 擷取〕 |
| subclonal 變異 | 「subclonal variants differ between passages」；部分「due to loss in descendent passages」；多數 subclonal 事件只在 1–4 顆細胞 | 同上 |
| GIAB truncal 定義 | 要在第 41 代的 HiFi 也看得到；VAF < 100% 的追蹤區被排除 | 〔程式〕`/big8_disk/yungjen114/data/HG008/NIST/somatic-smvar_v0.4_20261006/README.md:170`；preprint |
| 拷貝數遮蔽分支 | 共享 SNV 中只有 301 個拷貝數乾淨；655 個可用拷貝數變少解釋，245 個在 LOH | 〔實測〕`HOW_TREE_WAS_BUILT.md:55` |
| 單細胞 | 119 顆呈巢狀 111 ⊃ 48 ⊃ 16（約 93%、40%、13%），沒有違反 | 〔實測〕`lab_report/hg008_tree/2026-11-07_hg008_sc_check/README.md` |

沒找到的資料：
- MGH 建株的專文。
- HG008 的 mutational signature，例如 APOBEC、platinum。
- 作者發表的 subclonal 小變異數量、CCF 分布。
- 病人腫瘤本身的 subclone 結構。

## 3. 可能的解釋：假設、盲點、證據強度

| 解釋 | 假設 | 實驗證據 | 盲點 | 強度 |
|---|---|---|---|---|
| **A. 取樣前的瓶頸與選擇** | 治療後殘留、50 mg 建株、20 多代培養把多樣性壓縮成少數譜系，讓多數 SNV 變 truncal | MCF7 barcoding：各重複富集到相同 clone，是選擇不是 drift〔論文〕Ben-David 2018, doi:10.1038/s41586-018-0409-3；HeLa、K562 即使從單一 clone 開始也持續有 clonal dynamics〔論文〕Porter 2014, doi:10.1186/gb-2014-15-5-r75；NSCLC PDX 42 個中 28 個是單一 clone 植入，subclonal driver 變 clonal〔論文〕Hynds 2024, doi:10.1038/s41467-024-47547-3；HG008 自己的 subclonal 變異隨代數改變〔論文〕preprint | 2D 細胞株建株時的 SNV 層級證據很少；HG008 瓶頸的時間點不知道 | 中 |
| **B. 偵測極限** | 低 CCF 的 subclone 存在但測不到 | PCAWG：nrpcc ≥ 10 時只能偵測 CCF ≥ 30%；CCF < 30% 的 subclone 平均漏掉 21% SNV〔論文〕Dentro 2021, doi:10.1016/j.cell.2021.03.009〔subagent 擷取〕；TRACERx：沒有多區域時 76% 的 subclonal 突變會看起來像 clonal〔論文〕Jamal-Hanjani 2017 NEJM〔subagent 擷取〕 | 8 株本身接近 clonal，偵測極限主要影響 bulk，不影響株的樹；long read 的錯誤特性沒有建模 | 強（方法層面） |
| **C. 中性生長的低頻尾巴** | 擴張開始後沒有選擇，大量 private 突變頻率太低 | 904 個癌症中 323 個符合中性冪律〔論文〕Williams 2016, doi:10.1038/ng.3489；大腸癌 349 個腺體沒看到選擇性掃除〔論文〕Sottoriva 2015, doi:10.1038/ng.3214 | 冪律檢定不能排除選擇：模擬中 53.5% 的非中性腫瘤被判成中性〔論文〕Tarabichi 2018, doi:10.1038/s41588-018-0258-x；培養環境和腫瘤不同 | 機制可能，檢定弱 |
| **D. 間斷演化（胰臟癌）** | SNV 多在侵襲前的長期二倍體階段累積，之後大事件、快速擴張，分支上 SNV 少 | 107 例中三分之二有複雜重排、65.4% 有 chromothripsis；「most mutations preceded polyploidization」〔論文〕Notta 2016, doi:10.1038/nature19823 | 只有一個 cohort，靠拷貝數推論；HG008 preprint 沒寫 chromothripsis，WGD 是培養中才出現 | 中 |
| **E. 只抽 8 顆細胞** | 8 株是 8 顆細胞的譜系，不是克隆樹；生長中的族群，譜系傾向長主幹加星狀末端 | 理論：指數生長族群的譜系「tend to be star-shaped」〔論文〕Durrett 2013, doi:10.1214/11-aap824〔subagent 擷取〕；大腸癌單細胞 organoid 是分支樹〔論文〕Roerink 2018, doi:10.1038/s41586-018-0024-3 | 挑到哪幾顆細胞影響很大；Roerink 是體內歷史，不能代表長期培養 | 理論強，直接證據少 |
| **F. 克隆消失** | 消失的譜系不留痕跡 | 只有治療壓力下的證據：抗藥 clone 來自既有小族群〔論文〕Bhang 2015, doi:10.1038/nm.3841；AML 復發、CLL 化療後演化〔論文〕Ding 2012；Landau 2013 | 沒治療時的消失率沒有測量；但 HG008 確實經過化放療 | 間接 |
| **G. 拷貝數遮蔽** | LOH 與缺失抹掉分支 SNV，讓樹看起來更簡單 | HG008：900 個共享 SNV 被拷貝數變少或 LOH 解釋，乾淨的只有 301 個〔實測〕；Refphase：64／99 個腫瘤有不同樣本在相反單倍型上的事件〔論文〕PMC10621967〔subagent 擷取〕 | 目前模擬只做 SNV、1+1，不能產生這個效果 | 中（HG008 實測） |

## 4. 各株 private SNV 的來源 〔推論〕

- 單細胞挑出後新產生的突變，在株內是低頻，會被 VAF 門檻濾掉。這個設計邏輯見 Kuijk 2020（doi:10.1038/s41467-020-16323-4）與 Petljak 2019（doi:10.1016/j.cell.2019.02.012）〔論文〕。
- 所以每株 225–792 個 clonal private SNV，主要記錄的是「從最近共同祖先到被挑的那顆細胞」之間的分裂，不是挑出後的 7–15 代。
- 培養中的突變速率約每次倍增 3.5–8.3 個（正常幹細胞，Kuijk 2020），癌細胞株約每次分裂 39 個（RPE1，Brody 2018）〔論文〕。數百個 private SNV 對應約數十到數百次分裂，和挑選前的培養時間大致相容。HG008 的實際分割比例沒查到。
- 8 株在第 14 代與第 19 代兩批挑出，批次和分支有混淆（`HOW_TREE_WAS_BUILT.md`、README:42）。直線形狀有沒有一部分是時間巢狀造成的，還沒查。

## 5. 對模擬參數的含意（只列方向，方案帶到週會）

- 不把 4 群、98% 固定成輸入，改為描述過程：生長（中性或選擇）、瓶頸、克隆消失、抽樣細胞數、偵測門檻。輸出端再拿「同樣分母」的比例和 HG008 比較。
- 解釋 A、E、B 最有證據，可優先轉成模擬機制。解釋 G 需要 CNA，現階段只做 SNV，暫不做。
- 突變速率、分子時鐘目前暫停（CLAUDE.md「目前暫停」）。解釋 C、D 和第 4 節會碰到突變速率，要使用者同意才展開。

## 6. 待查

- ~~HG008 的 mutational signature~~：已查（2026-11-26），truncal 有 platinum signature，private 沒有，見 `lab_report/hg008_tree/2026-11-26_hg008_signature_batch/`。
- ~~挑株批次的影響~~：已查（2026-11-26），樹不照第 14／19 代分，見同上。
- 標 〔subagent 擷取〕 的網頁引文要回原文核對，特別是 Sci Data 與 preprint。
- Gerstung 2020、Dentro 2021 的胰臟癌專屬數字只在圖中，文字沒有。
