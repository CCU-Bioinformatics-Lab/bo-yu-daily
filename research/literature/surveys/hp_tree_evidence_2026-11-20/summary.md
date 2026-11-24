# 加了 HP 的模擬真值樹有沒有文獻根據（2026-11-20）

問題（使用者 11-20）：有沒有論文能證明「在演化樹上替每個 SNV 加 HP 資訊」是合理的？
做法：4 個 subagent 分頭搜尋（直接證據、打破假設的事件頻率、方法與模擬器前例、核對另一個 AI 引用的論文）。subagent 的報告是線索，不算證據。標〔核對〕的是主 agent 回原文逐字比對過的句子；其餘標〔subagent〕。用到的會議：11-18（主軸第 2 項、P1、P7）。

## 結論

1. **沒有一篇論文能整套證明這棵樹。** 樹裡有四個假設，各自的證據強度不同（見下表）。
2. **「後代在同一條 HP 上帶著祖先的 SNV」在腫瘤、long read 上沒找到直接檢驗。** 現有方法（Conbase、LiRA）把它當過濾條件，沒有檢驗它。最接近的直接證據是正常 T 細胞的個例（Hård 2023）。本 repo 的 HG008 分析（`lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/`）正好補這個缺口。
3. **「把 SNV 放在樹上某節點的某條 haplotype」有前例，不能說是第一個。** PSiTE 的真值檔就是（node, hap, SNV）。沒找到的是三件事的組合，見「新穎性邊界」。

## 四個假設各自的證據

| 假設 | 證據 | 強度 | 限制 |
|---|---|---|---|
| ① 一個 SNV 發生在一條同源染色體上 | Conbase："true sSNVs are expected to be observed only on either the maternal or the paternal allele in the population of cells"〔核對〕PMC6444814。Sakamoto 2022、Haga 2023 用「≥3 條突變 read 在同一 HP、另一條 ≤1」指派 SNV〔核對 Haga，本 repo B10 全文〕 | 強（領域共識，且真實 long read 量得到） | Demeulemeester 2022：559 個（21%）PCAWG 腫瘤至少有一個同位點雙等位突變〔核對〕PMC8837546；本 repo P04，所以不是零例外 |
| ② 後代繼承 SNV，且仍在同一條 HP | **腫瘤直接證據：在搜尋範圍內沒找到。** 正常 T 細胞個例：Hård 2023，同 clone 的 A1、A2 兩顆細胞的 SNV 都連在同一組鄰近 SNV 上〔核對〕PMC10449900 圖 3g。腫瘤間接：CHISEL，兩個分支各丟掉不同 haplotype，同一批 SNV 的 VAF 成鏡像〔核對〕PMC9876616 圖 4d（short read、由 VAF 推得）；Funnell 2022，9 個染色體區段的同一 SNV 在 `2|1` 與 `1|2` 兩群 VAF 對調〔核對〕補充圖 4（short read、由 VAF 推得、無一致率，見下方專節）。本 repo：HG008 8 株，3,893 對主幹 SNV 95.4% 一致〔實測〕 | 文獻弱；本 repo 實測補上 | Hård 2023 是正常組織、沒有一致率統計。HG008 是細胞株、只有相對關係 |
| ③ 沒有 CNA／LOH 的區域裡，上面兩點很少被打破 | Takahashi & Innan 2022：copy-neutral (1,1) 區，133 萬個 somatic 突變中 4,978 個（0.38%）因 gene conversion 變 homozygous〔核對〕PMC9248884。全基因組則常被打破：TCGA 9,686 個腫瘤平均 16% 的基因在 LOH 內，其中約 28% 是 copy-neutral〔核對〕Nichols 2020，PMC7239950 | 中（癌症、大樣本，但是 exome、累積比例） | 是一生累積比例，不是每次分裂的機率。人類體細胞每次分裂的 mitotic recombination 速率：在 PubMed 與網頁搜尋內沒找到 |
| ④ 新 SNV 落在 HP1／HP2 各 50%、彼此獨立 | 已在 `../sim_standards_2026-11-19/`、`../parental_snv_2026-11-07/` 處理。新增：Lefèbvre 2026 預印本（bioRxiv 10.64898/2026.09.02.748867，存在〔核對〕）：21 個 PCAWG 腫瘤，不對稱上限約 5.7%〔subagent〕 | 平均值有支持；獨立性沒有 | Lefèbvre 是 short read、親源由 ancestry 推定、只有 10 例有方向、沒檢定鄰近 SNV 的獨立性。Sakamoto 2022：15 例中 190 個 100-kb 區有 >80% 突變偏向一條 HP〔subagent〕。這個尺度比本 repo「1 kb 內局部聚集」大，要帶到週會 |

## 新穎性邊界（P7）

最接近的前例〔subagent 讀程式；PSiTE 一項〔核對〕`README.md:517`「hap: The haplotype copy of the chromosome on which the somatic variant locates」〕：

1. **PSiTE（2019）：** 真值檔每列是（node, chr, hap, …, var）。和 diplosim 的真值同構。輸出是 short read，不是逐 SNV 分 HP 的計數。PSiTE 已被排除在模擬器路線外，但作為前例要引用。
2. **SMC-Het 模擬流程（2020）：** 兩個親本 BAM，依設計樹加 SNV。short read、輸出 BAM。
3. **smrest 的模擬（2024）：** long read，先把深度分給兩條 haplotype 再抽 alt。只有一個腫瘤族群，沒有樹。
4. **推論模型：** Pharming 把「每條 haplotype 上的突變份數」當顯式潛變數，但輸入是單細胞、不分 HP 的計數。PhyloWGS、PyClone-VI、DeCiFer 把親本身分邊際化掉。

在 PhyloWGS、Canopy、TUSV-ext、Pharming、SPRUCE、DeCiFer、PyClone-VI、DPClust、HATCHet2、MEDICC2（方法），PSiTE、SMC-Het 流程、smrest、tHapMix、CellCoal、SISTEM、HeteroGenesis（模擬器），Nik-Zainal 2012、Haga 2023、Sakamoto 2022、LongPhase-S、Funnell 2022、CK-AML 2024、Sanders 2020（資料）中，沒找到：

- 把逐 SNV 的 HP1／HP2 分開 ref／alt 計數當**輸入**來重建 clone tree 的方法；
- 直接輸出這種計數、同時附真值 clone tree 的 long read bulk 單樣本模擬器；
- 把每個 SNV 的 HP 標在 clone tree 上的 long read bulk 腫瘤論文（Haga 2023 有 HP、有 clone，但沒合在同一棵樹上）。

未核對、不在這個敘述內：SCARLET、PACTION、CONIPHER 方法本體、Battenberg、MosaicSim、SCSIM、Pysubsim-tree、VISOR。（SIGNALS 已補查，見下方 Funnell 2022 一節。）

## 另一個 AI（ChatGPT）引用的論文，核對結果

| 引用 | 結果 |
|---|---|
| Lefèbvre 2026 預印本：父母源突變負荷對稱 | 部分成立。論文存在、21 例屬實；但是 short read、只有 10 例有父母方向、沒檢定獨立性〔subagent〕 |
| 「肺癌研究發現局部區段偏向一條 haplotype」 | 成立。是 Sakamoto 2022；Haga 2023 有同類結果 |
| de novo indel 的 parent-of-origin phasing（PMC7069802） | 不相關。是 germline de novo indel，只算背景 |
| Conbase 2019 圖 6「在同 clone 多顆細胞核對 HP」 | 不成立。圖 6 驗證的是突變有沒有，不是相位；相位一致是 Conbase 的過濾假設〔subagent 讀全文〕 |
| Rodriguez-Meira 2023（*TP53*） | 部分成立。後代帶著祖先突變、兩個突變在不同等位基因；但沒有逐細胞的 HP 標籤〔核對，主 agent 讀全文與延伸圖〕 |

## 補查：用 PTA 做腫瘤單細胞 WGS 的論文（主 agent 讀全文，2026-11-20）

問題（使用者）：有沒有單細胞論文能證明 main clone 的 HP1 SNV 在 subclone 仍在 HP1？
做法：Europe PMC 搜尋「primary template-directed amplification」「ResolveDNA／ResolveOME」等，176 筆中標題和腫瘤或 clone 有關的 30 筆，取 9 篇有全文的讀。**結論：9 篇都沒有檢驗這件事。** 一篇給了單一基因的 trans 證據；兩篇把「突變和一條 haplotype 完全連鎖」當過濾條件。

| 論文 | 資料 | 和問題的關係 |
|---|---|---|
| Burkitt lymphoma 單細胞 WGS（Nat Commun 2026，PMC13402838） | 6 位病人、250 顆細胞，PTA＋Illumina 15×；CellPhy 建樹 | **最接近。** "the truncal P2RY8 p.V178A mutation was phased in trans with the subclonal p.D177N mutation"；"the truncal ID3 p.D43G mutation was phased in trans with both p.P56S and p.L64F"〔核對〕。主幹突變和 subclone 突變在不同等位基因。限制：只有 2 位病人的 2 個基因、受選擇的位點、相距在一條 short read 內；另有 3 對「too distant to phase」；方法段沒寫 read-based phasing 怎麼做；補充圖 5 沒讀到 |
| 同上，去除 PTA 假訊號的步驟 | PTATO："uses a linked read analysis (Walker, v2.2.0)"〔核對〕 | 把連鎖當過濾條件，不是檢驗。PTATO 原論文沒讀 |
| 皮膚鱗狀細胞癌（Nat Commun 2025，PMC12660313） | 單細胞長成的 colony，MDA 或 PTA | "we considered a variant to be a true mutation if it occurred in complete linkage with one of the alleles from a nearby heterozygous SNP"〔核對〕。同樣是過濾條件 |
| 鉑類治療後髓系腫瘤（PMC11255340）、KMT2A 白血病復發（PMC12508131）、ALL 起始（PMC11325147）、CTC（PMC12297295）、髓母細胞瘤（PMC12222029） | PTA 單細胞 | 全文沒有處理突變在哪條等位基因（"haplotype" 只出現在 GATK HaplotypeCaller） |
| HG008 GIAB 資料論文（Sci Data 2025，PMC12267650） | 119 顆 PTA 單細胞（Illumina 低深度、Ultima 高深度） | 資料論文，沒有做 SNV 相位分析 |
| PTA 原始論文（Gonzalez-Pena 2021，PMC8214697） | 臍帶血 CD34+ 的 kindred cells | 正常細胞；用姊妹細胞量 SNV 準確度，沒有相位分析 |

〔推論〕為什麼 PTA 論文答不了：每顆細胞是 short read、約 15×，somatic SNV 要和 germline 異型合子 SNP 落在同一條 read 才連得起來，能定相的比例低；作者關心的是突變有沒有、樹怎麼分，不是在哪條 HP。
〔推論〕間接意義：連鎖過濾在這些研究裡能用（真突變通過），和「SNV 固定在一條 haplotype」相容；但被濾掉的不一致 read 沒有統計，算不出違反率。

沒拿到全文：Cancer Discov 2026（PMC12874418，Europe PMC 回錯誤）、ResolveOME 預印本（PPR488053）。食道老化單細胞演化樹預印本是正常組織，沒讀。

## 補查：Funnell 2022（SIGNALS）能不能支持「祖先 SNV 在後代仍在同一條 HP」（主 agent 讀全文與補充資料，2026-11-20）

問題（使用者）：Funnell 2022 有沒有很強的證據，支持 main clone 的 SNV1 在 HP1、subclone 的 SNV1 也在 HP1？
讀了：主文圖 5d–e、Extended Data 圖 3e–g、Supplementary Note「Validation of phasing and parallel copy number evolution with SNVs」與補充圖 4、SIGNALS 程式 `R/util.R:462`（`snv_states`）。

**結論：有腫瘤上的間接證據，方向和假設②一致，但不算「很強」。** 它比 CHISEL 多（多個樣本、每個 SNV 一條線），但作者沒有量 SNV 在哪條 HP，也沒有給一致率。

作者做了什麼：

1. 同一個腫瘤裡找兩群細胞，同一段染色體一群是 `2|1`（A 多一份），另一群是 `1|2`（B 多一份）。
2. 把每群細胞的 read 合併，算同一個 SNV 在兩群的 VAF。
3. 預期：SNV 在 CNA 之前就有、且一直跟著同一條 haplotype，VAF 會在 2/3 和 1/3 之間對調。〔核對〕補充資料：「the VAF of an SNV would be expected to flip between 1/3 and 2/3 in the 2 clones. Such inverting of the VAF of the same somatic point mutation provides a robust signature of the correctness of the phasing.」
4. 結果：補充圖 4 共 9 格（SA535 chr8、chr20、chrX；SA609 chr6、chr18；OV2295 chr9、chr6、chr12；SA501 chr15），多數線對調。`1|0` 對 `0|1` 的 3 格最清楚：同一個 SNV 在一群 VAF≈1、另一群 VAF≈0〔核對，主 agent 看圖〕。主文：「the VAF distribution inverted between two expected values, depending on allelic composition (Fig. 5d)」〔核對〕。

它能支持什麼：

- 如果祖先 SNV 在兩個後代群裡換了 HP，線會是平的（兩群都 2/3 或都 1/3），或在 `1|0`／`0|1` 兩群都是 1。圖上多數線是對調的。所以「祖先的 SNV 跟著原來那條 haplotype 傳給兩個後代群」和資料相容。〔推論〕
- 樣本是腫瘤（PDX、細胞株），不是正常組織，符合 O3。

它不能支持什麼：

- **SNV 的 HP 不是量到的。** `snv_states` 只把 SNV 對到所在 bin 的 copy number 狀態（`util.R:462–481`），沒有把 SNV 和 germline SNP 連在同一條 read 上。圖上的綠／紫是照「線往下或往上」上色（補充圖 4 圖說〔核對〕），等於用結果定義 HP。
- **作者把這件事當前提，不是結論。** 他們假設 SNV 固定在一條 haplotype，用它來驗證 copy number 的定相。和 Conbase、LiRA 的情況相同。
- **沒有一致率。** 圖上有不對調的線（例如 OV2295 chr12、SA501 chr15 各有幾條停在 0.5 附近）。作者沒有統計，也沒有分辨是雜訊、後來才發生的 SNV，還是真的例外。單細胞深度中位數 0.04×，VAF 靠合併。
- **作者自己限定範圍：**「This analysis is limited to cases where we can accurately infer ancestral mutations, and when we have sufficient depth」〔核對〕。
- **只看得到有 CNA 的區域。** 這個方法要兩群的 allele 份數不同才有訊號。diplosim 模擬的是沒有 CNA／LOH 的 SNV；在 `1|1` 區，兩群的 VAF 都是 0.5，這個方法看不出 SNV 在哪條。
- **比的是兩個兄弟群，不是親代對子代。** 兩群都從帶有該 SNV 的共同祖先來。
- short read；A／B 是每段染色體內的相對標記。

對假設②那一列的影響：腫瘤間接證據從 1 篇（CHISEL）變 2 篇（＋Funnell 2022，9 個染色體區段、4 個樣本）。「腫瘤、long read、直接量 SNV 的 HP 再比祖先和後代」仍然沒找到；本 repo 的 HG008 實測仍是唯一直接量的。

沒做的：沒有下載 Zenodo 6998936 的資料自己算對調比例（屬再分析；要不要做帶到週會）。

## 補查：其他候選論文（主 agent，2026-11-20）

問題（使用者）：除了 Funnell 2022，還有別篇能證明嗎？哪些還沒讀？
做法：Europe PMC 三組關鍵字（long read＋phased somatic＋轉移／復發／subclone，16 筆；單細胞 long-read WGS，6 筆；linked read＋same haplotype＋多樣本，51 筆；標題含 haplotype-resolved／Strand-seq＋癌症，14 筆），挑 6 篇讀全文；另查本 repo 已有全文的 5 篇 long read 腫瘤論文。

**結論：在這個範圍內，沒有找到直接檢驗「祖先 SNV 在後代仍在同一條 HP」的腫瘤論文。** 新增一篇把它當過濾條件的（Kester 2022），和一篇 SV 層級、但不是繼承的（Greer 2017）。

| 論文 | 資料 | 和問題的關係 |
|---|---|---|
| Kester 2022（Cell Genomics，PMC9903660） | 大腸癌 organoid 演化 100 代，1,641 顆單細胞 WGS（short read） | 過濾條件。"it was determined if phasing between the heterozygous gSNV and the sSNV is concordant in at least 95% of all cells, otherwise the sSNV was discarded"〔核對〕。最後留 106 個 sSNV。沒寫丟掉幾個，所以算不出違反率 |
| Greer 2017（Genome Med，PMC5477353） | 胃癌兩個卵巢轉移，linked read | SV 層級，不是 SNV。"The same haplotype (haplotype 1; black) is amplified in both metastases"〔核對〕。但兩處的斷點不同，作者認為是各自發生的事件。所以這是「同一條 HP 重複被擴增」，不是「繼承後留在同一條」 |
| O'Neill 2024（Cell Genomics，PMC11605692） | 189 個腫瘤 ONT，每人一個樣本 | 只有同一樣本內兩個突變的 cis／trans（33 對中 19 對可定相，17 trans、2 cis〔核對〕）。沒有跨 clone 比較 |
| PTATO（Cell Genomics 2023，PMC10504672） | PTA 單細胞 | 過濾條件。"only a minority of variants (10%–27%) can be linked to an informative germline variant"〔核對〕。這個數字說明 short read 單細胞能定相的 SNV 很少 |
| Rausch 2023（Cell Genomics，PMC10112291） | 髓母細胞瘤診斷＋治療後，ONT | 同病人兩個時間點、long read、有 germline 定相。作者沒有替 somatic SNV 定相，也沒有比兩個時間點的 HP〔核對，主 agent 讀全文與補充資料，見下方專節〕 |
| HiDENSEC（Nat Commun 2023，PMC10628133） | Hi-C，黑色素瘤 | 只做染色體層級重排，沒有 SNV 定相 |
| 本 repo 已有全文：Sakamoto 2022（B04）、Haga 2023（B10）、PRCGAP（P12）、COLO829 T2T（P13）、CK-AML（A04） | long read 或 Strand-seq | 都是每個樣本各自定相，沒有跨 clone 比同一 SNV。小鼠黑色素瘤 23 株（B01）是近交系，沒有 germline 異型合子，無法定相 |

〔推論〕為什麼找不到：要回答這題，需要同一個腫瘤的兩個以上 clone，每個 clone 都能把 SNV 連到 germline SNP。short read 單細胞只有 10%–27% 的 SNV 連得到；long read 腫瘤研究多數每人只有一個樣本。兩個條件同時滿足的資料很少，作者也都把這件事當成理所當然。

還沒讀的：LongPhase-S 全文；Cancer Discov 2026（PMC12874418）；ResolveOME 預印本；Burkitt lymphoma 的補充圖 5；Bohrson 2019 LiRA 與 Sanders 2020（只有 subagent 讀過）；BTN 蛤蜊傳染性腫瘤（PMC10663159）。

## 補查：Rausch 2023 深讀（主 agent 讀 PMC 全文與 48 頁補充資料，2026-11-20）

Rausch T, Snajder R, Leger A, et al. Long-read sequencing of diagnosis and post-therapy medulloblastoma reveals complex rearrangement patterns and epigenetic signatures. *Cell Genomics* 3, 100281 (2023). doi:10.1016/j.xgen.2023.100281。

**結論：這篇不能當證據，資料也不適合拿來再分析。** 作者問的是複雜 SV 和甲基化，不是 SNV 在哪條 HP。

作者問什麼、做了什麼：

- 一位 Li-Fraumeni 症候群病童的 SHH 型髓母細胞瘤。三個樣本：血液、診斷時的腫瘤、復發的腫瘤。
- ONT 深度：診斷約 30×，復發與血液各約 15×，"a median mapped read length of 5 kbp"〔核對〕。另有 Illumina 45–48×。
- 主要結論：組出 1.55 Mbp 的 chromothripsis；發現一種新的複雜 SV（TI thread）；用 long read 做 allele-specific methylation。

和本問題有關的部分：

1. **定相的是 germline 變異，不是 somatic SNV。** 三步：WhatsHap（long read）→ ShapeIt（族群定相）→ 用腫瘤的 copy number 不平衡修正 switch error。"our haplotype-phasing approach phased 2,642,137 bi-allelic heterozygous variants"〔核對〕。用途是把 read 分到兩條 haplotype，做 SV 組裝和甲基化。
2. **somatic SNV 來自 short read。** "we discovered single-nucleotide variants (SNVs) ... where ONT reads have limitations due to their relatively high error rate"〔核對〕。全文沒有一句把 somatic SNV 指派到 HP。
3. **診斷和復發只比了「有沒有」。** "only 34% of all somatic SNVs are shared between both specimens"〔核對〕。補充圖 S21：18% 在復發消失，48% 是復發新增，34% 共有〔核對〕。作者的解讀："primary and relapse evolved from a distant common ancestor"〔核對〕。沒有比共有 SNV 的 HP。

如果拿它的資料重做 HG008 那種分析，會遇到什麼〔推論，依上面的數字〕：

| 條件 | Rausch 2023 | HG008（本 repo 已做） |
|---|---|---|
| 樣本 | 1 位病人，2 個 bulk 樣本 | 8 株單細胞衍生 clone |
| 讀長與深度 | ONT，中位數 5 kb；復發只有 15× | PacBio Revio HiFi |
| SNV 來源 | short read 呼叫，還要自己用 ONT read 定相 | DeepSomatic＋HiPhase，已定相 |
| copy number | 兩次 chromothripsis，很多片段是非整數 copy number（補充圖 S3〔核對〕）；chr3 短臂只剩一份（補充圖 S1〔核對〕） | 有 LOH 區，但多數區段保有兩條 |
| 取得方式 | EGA 管制（EGAS00001006576），要申請 | NIST 公開 |
| 樣本種類 | 真實病人腫瘤 | 細胞株 |

- 唯一勝過 HG008 的是「真實病人」。其他條件都比較差。
- 5 kb 的 read 加上 15× 的深度，能把 somatic SNV 連到 germline SNP 的比例會很低。
- 這個腫瘤的 CNA 很多。diplosim 目前只模擬沒有 CNA／LOH 的 SNV，能對應的區段有限。
- 兩個樣本都是 bulk 混合物，不是 clone。共有的 34% 只能當主幹 SNV 來比；subclone 層級比不了。

建議：不做再分析。它的結果不太可能改變「SNV 固定在一條 HP」這個設定；成本是申請管制資料和重新呼叫、定相。要不要做，帶到週會。

沒讀的：Table S1–S6 的數字、mmc3（樣本間與 haplotype 間的表現差異表）；程式 lorax、rayas 沒讀。

## 補查：三篇新論文（2026-11-21）

來源：11-21 另開 3 個 subagent 重查（repo 知識庫、論文、公開資料集），找到下面三篇本檔原本沒收的論文。主 agent 用 PubMed MCP 取 PMC 全文，用字串搜尋逐字核對引文。三篇都沒有在腫瘤、long read 上直接檢驗「後代在同一條 HP 上帶著祖先 SNV」。本檔結論 2 不變。

| 論文 | 和問題的關係 | 引文〔核對〕 | 限制 |
|---|---|---|---|
| Foltz et al. 2024, bioRxiv, Somatic mutation phasing and haplotype extension using linked-reads in multiple myeloma。PMC11326269，doi:10.1101/2024.08.09.607342 | 腫瘤、多樣本。把體細胞突變定相到 germline allele，用來分 subclone | 「we can infer the haplotype of the somatic mutation since it is most likely the same as the linked alleles」；「79.4% (16,440/20,705 mutations) of somatic mutations with enough coverage were phased」；限制段：「copy number changes which disrupt the strict two haplotype paradigm」 | linked-read，不是 long read（需求表只收 long read，只當背景）。把它當前提，沒有檢驗樣本之間 HP 是否一致 |
| Koptagel et al. 2024, PLoS Comput Biol, Scuphr: A probabilistic framework for cell lineage tree reconstruction。PMC11125557，doi:10.1371/journal.pcbi.1012094 | 樹模型：每個突變綁在一個 gSNV allele 上，邊下面的細胞全部繼承 | 「The mutation is associated with the blue allele」；「all cells under the edge inherit the mutation」；「in the cancer case, the infinite sites assumption (ISA …) may be violated due to segmental deletions. However, for healthy tissue, the ISA is an appropriate assumption」 | 是模型前提，不是量測。模擬資料加正常細胞；作者自己說 ISA 在癌症可能被打破 |
| Watkins et al. 2023, PLoS Comput Biol, Refphase: Multi-sample phasing reveals haplotype-specific copy number heterogeneity。PMC10621967，doi:10.1371/journal.pcbi.1011379 | 同一病人多樣本間 germline phase 固定；CNA 會在不同樣本打在相反的 haplotype 上 | 「the phase of the underlying germline genetic variants is constant between samples from the same patient」；「we detected MSAI in 65% of tumours (64/99), affecting up to 34% of the genome」 | 講的是 germline phase 與 CNA，不是 SNV。short read 多區域 bulk。MSAI 屬於 CNA，SNV-only 階段不模擬 |

### 11-21 補讀 11-20 列為「還沒讀」的論文（主 agent，PMC 全文）

| 論文 | 判定 | 理由〔核對〕 |
|---|---|---|
| Foltz 2024（myeloma linked-read，初診／復發多樣本） | 不能證明 | NRAS G13R 在 27522 (P) 定相到 Haplotype 2、在 27522 (Rel) 定相到 Haplotype 1，作者寫「since haplotype numbering is arbitrary, such differences are trivial」。手上有 phase block 對齊方法（Fig. 4），卻沒拿來檢查 somatic 突變在兩個樣本是否同一條 |
| Bohrson 2019 LiRA（PMC6900933），含 Li et al. 膀胱癌 55 顆細胞 exome | 不能證明 | 用連鎖判斷每顆細胞的突變有或無，並要求「at least 2 cells showed only the sSNV-positive haplotype」，是過濾條件；沒有報告跨細胞 HP 一致率 |
| Cancer Discov 2026 scG2P（PMC12874418） | 不相關 | 老化食道的正常組織，標的熱點 amplicon；全文沒有 somatic 突變的 haplotype 分析 |

### Scuphr 深讀（主 agent 讀 PMC 全文，2026-11-21）

結論：Scuphr 用了 HP 資訊（read 上鄰近 germline het 的 read-phasing），但「同一突變在所有帶突變的細胞都在同一條 allele」是寫死在模型裡的前提，論文沒有量測或檢驗。真實資料是正常 fibroblast，沒有腫瘤的 main clone／subclone。〔核對〕

- **目的：** 重建健康組織的細胞譜系樹。「a distance-based cell lineage tree reconstruction method using bulk and single-cell DNA sequencing data from healthy tissues」；「Scuphr is designed for healthy, diploid scDNA-seq data」。癌症要等之後加 CNV。〔核對〕
- **方法：** 每對細胞算基因型不同的機率，組成距離矩陣，用 neighbor-joining 建樹。模型含 ADO、擴增錯誤（generalized Pólya urn）、定序錯誤。〔核對〕
- **HP 怎麼用：** paired site 是候選突變位點加上同一條 read 蓋到的最近 gSNV。圖 1e：「The mutation is associated with the blue allele」。read 帶藍色 gSNV、在候選位點看到 ref，就判定來自沒突變的基因體；帶粉紅色 gSNV 則無法判定（圖 1g–h）。用途是分辨突變、錯誤與 ADO。〔核對〕
- **前提：** 「The ISA implies that (i) a site can be mutated at most once, and (ii) all the mutated cells at the loci share the same mutation」。paired site 的突變型例如 B = (AA, AT)、Z = (AA, GT)，所有帶突變的細胞共用同一個 Z，等於突變永遠在同一條 allele 上，和 diplosim 的設定相同。〔核對；等同 diplosim 是推論〕
- **模擬資料：** 「the mutation sites are shared according to their placement in the cell lineage tree」。照前提產生，不是檢驗。〔核對〕
- **真實資料：** 18 顆健康 fibroblast（Conbase 的資料，MALBAC 擴增，短讀），兩個 clone（細胞 0–11、12–17），驗證只看 bootstrap TBE 邊支持度（兩主群 0.8），沒有任何「同一位點在各細胞是否同一條 allele」的一致率。paired site 很少：「far fewer paired sites selected from the biological dataset」，正文沒給數字（S1 Appendix 沒讀）。〔核對〕
- **作者自述的限制：** 癌症中 ISA「may be violated due to segmental deletions」。〔核對〕
- **能支持／不能支持〔推論〕：** 能當「正常二倍體譜系樹方法採用 HP 繼承前提」的前例引用。不能當腫瘤證據：不是實證、不是腫瘤、不是 long read（O3、需求表）。

對研究的意義〔推論〕：Foltz 與 Scuphr 增加「領域把 HP 繼承當前提」的例子，但沒有提供檢驗。Refphase 說明一旦有 CNA，不同分支會打在不同 haplotype。這和 diplosim「SNV-only、沒有 CNA 時 HP 不變」的設定不衝突。直接的實測仍然只有 `lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/`。

## 沒做的

- subagent 的原始報告沒有另存，只留本檔的整理。
- Rausch 2023（髓母細胞瘤成對 ONT）、LongPhase-S 全文沒讀到。
- Scuphr 的 S1 Appendix（paired site 數量、資料前處理）沒讀。
- Strand-seq／scTRIP 的腫瘤論文沒有查「SNV 相位跨細胞一致」。PTA 的已補查，見上一節。
