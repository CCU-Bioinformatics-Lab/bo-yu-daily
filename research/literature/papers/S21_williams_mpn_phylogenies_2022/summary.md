# S21 Williams 等 2022：MPN 病人造血 colony 譜系樹（Nature）

**結論：** 12 位 MPN 病人、1,013 個單細胞衍生造血 colony，short read WGS，每人一棵真值樹。第一個 driver（JAK2、DNMT3A、PPM1D）多在出生前或童年就發生（樹上前 200 個突變內），確診前數十年。作者「沒有看到」"長垂直 trunk＋下方爆發" 的樹形。之後的 driver 帶來接續的 clonal sweep，祖先克隆常常消失。〔論文 accepted manuscript〕
**對本題：** driver 越早、之後擴張越慢，腫瘤 clade 的 trunk 越短、分支越長，truncal 比例會低；接續 sweep 會把舊克隆淘汰、讓樣本內看到的 clade 變少〔推論，依作者描述〕。文中沒有每位病人的 truncal 比例或 clone 數表。
讀取層級：Cambridge repository 的 accepted manuscript（docx 轉文字）。Nature 正式版、Extended Data 圖、補充報告沒看。

## 逐字引句（位置）

- 規模（Abstract）："Using whole-genome sequencing of 1013 clonal haematopoietic colonies from 12 patients with myeloproliferative neoplasms, we identified 580,133 somatic mutations to reconstruct haematopoietic phylogenies"
- 預期的樹形沒出現（Results, driver timing 段）："On a phylogenetic tree, this would manifest as a long vertical branch harbouring a single driver mutation (eg JAK2) with a clonal burst with short emergent branches appearing low down in the tree. We did not observe any such instances."
- 早期 driver（同段）："the earliest driver mutations are acquired within 200 mutations of the start of life, corresponding to the first decade of childhood."
- 祖先克隆滅絕（Results）："could not find evidence that ancestral clades were present at a substantial fraction in blood, suggesting extinction of earlier mutant clones."
- 擴張速度與樹形（Results, "Clonal expansion dynamics"）："A clonal burst comprising long emergent branches downstream of a branch harbouring a driver mutation implies slow expansion. ... a clonal burst of multiple short branches suggests more rapid historical expansion"
- 接續 sweep（同段）："sequential driver mutation acquisition decades apart can lead to successive clonal sweeps during MPN disease course."

## 能支持什麼

- 真值樹裡，trunk 長短反映「driver 到擴張的時間」與擴張速度，不是固定值〔論文〕。
- 接續 sweep 讓祖先克隆消失：觀察到的 clone 數少於歷史上出現過的 clone 數（對應 Q2「觀察 ≠ 完整歷程」）〔論文〕。

## 不能支持什麼

- 沒有逐病人 truncal 比例、clone 數的表（文字層級）。
- MPN 是慢性血液腫瘤，colony 只取到 HSC／前驅細胞；不能直接外推到實體腫瘤。
- short read。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- 文中沒有。可從公開 VCF 或樹自己算（下節），未做。

## 可再分析的資料

- Mendeley：「A VCF file containing information on all somatic mutations identified is available on Mendeley」（AAM Data availability；Mendeley 連結本身未找到、未確認大小與授權）。
- GitHub `NickWilliamsSanger/mpn_phylogenies_and_evolution`（AGPL-3.0，約 109 MB）：`supplementary_reports/supplementary_note_5_per_patient_reports/<PDID>.html`（每病人 driver 分支時間）、`example/`（PD6629 從 read count 重跑）、`data/example_treedat.RDS`。
- 原始 BAM：EGA EGAD00001007714（受控）。
