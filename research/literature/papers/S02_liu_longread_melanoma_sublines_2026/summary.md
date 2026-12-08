# S02 Liu、Goretsky 2026 Nat Commun：23 株單細胞衍生小鼠黑色素瘤 sublines 的 Nanopore long read

**結論：** 同一棵單細胞衍生的真值樹，truncal 比例完全取決於分母。全部 SNV 中只有 7.89% 在 trunk；以單一 subline 為單位平均 62.23%〔論文全文〕。差別來自每顆細胞的 private 突變（83.73%），bulk 幾乎測不到。pseudobulk 測試也顯示：subclonal、private SNV 的 recall 明顯低於 clonal〔論文全文〕。這是 long read＋單細胞真值，最接近本研究的設定。

## 逐字引句（〔論文全文〕）

- 定義（Results, TreeHarmonizer 節）："We denote a variant as clonal, subclonal, or private, if they were placed at the trunk, internal branch, or terminal branch of the tree, respectively"。
- 比例（同節）："Of all placed SNVs, 7.89, 8.38 and 83.73% were clonal, subclonal and private, respectively. Within individual sublines, on average 62.23, 8.69 and 29.08% of SNVs were clonal, subclonal and private, respectively (Supplementary Table S4)."
- 樹（Results, major clades 節）："The constructed tree consisted of 4 clades ... representing 4 distinct subclonal populations (clades) in the B2905 cell line"。
- pseudobulk（Results, Fig. 7 節）："as compared to clonal SNVs, recall for subclonal and especially private SNVs was substantially lower, likely due to the decreased allelic fraction of such variants"。
- 解讀（Results, signature 節）："the SBS7 signature explained only around 20% of truncal mutations, which may suggest that another strong clonal sweep occurred after cancer initiation."（作者推測）

## 能支持什麼、不能支持什麼

- **能：** 「truncal 比例」沒有單一定義。單細胞樹含每顆細胞的 private 枝，比例可以從 ~8% 到 ~62%；bulk 看不到 private 枝，所以 bulk 比例天生偏向後者〔論文〕〔推論〕。對 diplosim 的 truncal 參數要寫清楚分母〔推論〕。
- **能：** long read pseudobulk 有真值，可量「bulk 漏掉 subclonal」的程度（ClairS、DeepSomatic 等）〔論文〕。
- **不能：** 只有 1 個腫瘤（小鼠、細胞株 B2905、UV 誘導），不能算相關。O3：小鼠細胞株不等於人類腫瘤，只當方法面證據。4 個 clade 是 23 顆細胞的取樣結果，不是腫瘤全部 clone 數。

## 可取得性（可再分析）

- Source data：Zenodo 10.5281/zenodo.20072601（大小、授權沒核對）。Nanopore 原始資料：SRA BioProject PRJNA1307171。程式：github.com/KolmogorovLab/TreeHarmonizer。
- 每 subline 的 clonal／subclonal／private 數：Supplementary Table S4。
