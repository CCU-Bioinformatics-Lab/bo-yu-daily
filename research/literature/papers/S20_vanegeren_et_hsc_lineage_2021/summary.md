# S20 Van Egeren 等 2021：JAK2 ET 病人 HSC／MPP 單細胞衍生 colony 譜系樹（Cell Stem Cell）

**結論：** 2 位 essential thrombocythemia（ET）病人，單細胞衍生的 HSC／MPP colony 做 short read WGS。每人的 JAK2-V617F 細胞形成**一個** clade；所有突變細胞共有 220 個（ET 1，34 歲）與 398 個（ET 2，63 歲）突變。每顆突變細胞平均 732 與 1,209 個突變。所以每顆細胞的 truncal 比例約 **0.30** 與 **0.33**〔再分析〕。〔論文全文〕
讀取層級：全文（Europe PMC fullTextXML）。Table S2、樹圖沒看。

## 逐字引句（位置）

- 每細胞負擔（Results, lineage trees 節）："the younger individual (ET 1, 34 years old) had, on average, 713 ± 45 somatic point mutations ... the older individual (ET 2, 63 years old) had 1,185 ± 75 ... the number of somatic mutations in JAK2 mutant (ET 1, 732 ± 26; ET 2, 1,209 ± 35)"
- 單一 clade 與 trunk（同節）："Two distinct clades were found in each individual that were defined by the presence or absence of the heterozygous JAK2-V617F mutation. ... there were many mutations shared across JAK2 mutant stem cells (220 in ET 1 and 398 in ET 2), indicating that all mutated cells descended from a single common ancestor in which the JAK2 mutation occurred."
- 時間：「disease-initiating mutation occurred ∼25 years prior to sampling in ET 1 ... ∼40 years prior to sampling in ET 2」
- 樣本數（STAR Methods）：ET 1 回收 62 個 MPP、22 個 HSC colony；其中 6 個 MPP、16 個 HSC 帶 JAK2。

## 再分析（不是作者結論）

- 每細胞 truncal 比例 = 共有數 ÷ 突變細胞平均負擔：ET 1 220／732 = 0.30；ET 2 398／1,209 = 0.33。
- 分母包含 JAK2 之前（含胚胎期）的全部體細胞突變，和 HG008 每株比例的分母定義相同（全部 somatic SNV）〔推論〕。

## 能支持什麼

- 一個真值清楚的人類腫瘤（MPN）例子：一個 driver 起始的單一克隆，driver 在 MRCA 之前很早發生，所以 trunk 占每細胞負擔的三分之一左右〔再分析〕。
- trunk 長度隨「起始到取樣」的時間改變：起始越早、之後時間越長，比例越低〔推論，依作者的時間估計〕。

## 不能支持什麼

- n=2；MPN 是慢性血液腫瘤，不是實體腫瘤。
- 文中沒報亞株數；不能檢查和 clone 數的關係。
- colony 培養會加入少量 in vitro 突變（作者用 VAF 0.3–0.7 過濾）。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- truncal：可（上述）。clone 數：沒有數字，要看 Figure 3 與 Table S2。

## 可再分析的資料

- Table S2（每 colony 突變），Cell Stem Cell 補充檔，未下載、未確認授權。StemCellSim 程式（Methods 提到）。
