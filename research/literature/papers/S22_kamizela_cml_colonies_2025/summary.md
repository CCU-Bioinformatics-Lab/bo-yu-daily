# S22 Kamizela 等 2025：慢性骨髓性白血病（CML）造血 colony 譜系樹（Nature）

**結論：** 9 位 chronic phase CML、1,013 個造血 colony，short read WGS。BCR::ABL1 陽性 colony 都在一條**長垂直 trunk** 下，trunk 上只有 BCR::ABL1 一個 driver；6 位病人的 trunk 下方立刻有快速爆發的分支（coalescence burst）。CML 是「one-hit」：克隆擴張開始到確診只有約 3–14 年。〔論文全文〕
**對本題：** 和 MPN（S21）相反。MRCA 晚、擴張快 → trunk 長、下方是星狀爆發 → 每顆細胞的 truncal 比例高，亞株少（多數病人沒有其他 driver）〔推論〕。文中沒有逐病人 truncal 比例。
讀取層級：全文（Europe PMC fullTextXML）。補充表、樹圖沒看。

## 逐字引句（位置）

- 規模（Abstract）："Using whole-genome sequencing of 1,013 haematopoietic colonies from nine patients with CML aged 22 to 81 years, we reconstruct phylogenetic trees of haematopoiesis."
- 樹形（Results, Fig. 2 段）："These colonies emerge below a long, vertical branch that only carries one identified driver among all somatic mutations assigned to this branch: the BCR::ABL1 translocation. The BCR::ABL1-positive clade in six patients has a rapid burst of coalescences emerging directly beneath this shared branch"
- MRCA 晚（同段）："These data indicate that the MRCA and commencement of tumour clonal expansion in patients with CML are recent events, contrasting with patterns observed for other driver mutations in haematopoiesis"
- 額外 driver 少（Results）：只有 PD51635、PD51634 有 ASXL1，PD57332 的 RUNX1 是「dominant subclone」。
- 晚期病人（blast crisis 段）："This clone shared at least 1,259 mutations ... Two subclones were detected"
- 突變速率：BCR::ABL1 陽性細胞「roughly 90 extra mutations (mean +91.7 ...)」。

## 能支持什麼

- 單細胞真值樹中，「晚 MRCA＋快速擴張」產生長 trunk、少亞株的樹形；和 S21 MPN「早 driver＋慢擴張」的短 trunk 形成對照〔論文＋推論〕。
- 這是 truncal 比例由「MRCA 時間」決定的直接例子，不需要亞株數變化〔推論〕。

## 不能支持什麼

- 沒有逐病人 truncal 比例與亞株數的數字（文字層級）。
- 血液腫瘤、n=9；short read。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- 文中沒有；Supplementary Table（MOESM4、MOESM5 xlsx）可能有每 colony 負擔，未下載。

## 可再分析的資料

- 補充檔 `41586_2025_8817_MOESM4_ESM.xlsx`、`MOESM5_ESM.xlsx`（Springer static，大小未查）。程式 rtreefit（github.com/nangalialab/rtreefit）。原始資料 EGA（受控，未查編號）。
