# S23 Steemers 等 2026：Burkitt lymphoma 單細胞 WGS（Nat Commun）

**結論：** 6 位兒童 Burkitt lymphoma、250 顆單細胞（PTA 擴增，short read WGS，平均 11.7×）＋21 個 bulk WGS。每位病人的腫瘤細胞都在一個 clade 下，有長 trunk，之後有 intermediate 分支（亞株）與大量 private。作者直接比了「單細胞樹的各層突變」在 bulk 看得到多少：trunk 98.4%、intermediate 74.4%、private 0.5%。〔論文全文〕
**對本題最重要：** 同一批腫瘤，trunk 占「樹上全部 SNV」只有約 6%，但占「bulk 看得到的樹上 SNV」約 70%〔再分析〕。truncal 比例的數字主要取決於分母，不是腫瘤本身。

讀取層級：全文（Europe PMC fullTextXML）＋補充檔 MOESM3（Supplementary Data 1–12）、MOESM6（Source Data）。圖本身沒看。

## 逐字引句（位置）

- 樹形（Results, "BL cells exhibit convergent evolution" 第 1 段）："A distinctive feature of the tumour phylogenies is the clustering of malignant cells into a single clade, marked by a long trunk."
- bulk 對照（同段）："98.4% (5447/5538) of all truncal mutations, defined as mutations arising prior to the MRCA, were detected in bulk sequencing. In contrast, 74.4% (1916/2576) of all intermediate mutations, acquired during early post-MRCA clonal expansion but before the emergence of private tumour branches, were also detected in the bulk tumour samples. Finally, 0.5% (460/86714) of all private branch mutations ... were detected"
- 亞株（同節第 2 段）："These intermediate nodes appear to have given rise to subclones that subsequently expanded, as inferred from the bursts of coalescences emerging directly beneath them"；"BL tumours exhibit substantial ITH, where multiple clonal lineages arise from a common ancestor."
- 突變速率（Abstract）："Phylogenetic reconstruction reveals an accelerated accumulation of mutations following the emergence of the most recent common ancestor"
- 復發病人（Discussion）："a linear evolutionary trajectory in which all driver mutations were present in the ancestral clone, with no evidence of subclonal diversification."
- 方法（Methods, tree validation）："Clonal (trunk) branch mutations displayed variant allele frequencies (VAFs) of ~0.5 ... mutations assigned to intermediate branches ... were either undetectable or detected at low VAFs in bulk sequencing"

## 再分析（本檔自己算，不是作者結論）

1. 合併 6 位病人（用作者文字的計數）：
   - trunk ÷ 樹上全部 SNV = 5538 ÷ (5538+2576+86714) = **0.058**
   - bulk 看得到的 trunk ÷ bulk 看得到的樹上 SNV = 5447 ÷ (5447+1916+460) = **0.696**
2. 逐病人（MOESM6 工作表 SuppFig10：每類分支的 signature refit 貢獻加總，近似 SNV 數；PRN4 沒有這張表）：

| 病人 | 腫瘤細胞數（Supp Data 4，MYC::IGH=Yes） | trunk | intermediate | private | trunk ÷ 全部 | trunk ÷ (trunk+intermediate) |
|---|---|---|---|---|---|---|
| P856 | 36 | 668 | 358 | 12,055 | 0.051 | 0.65 |
| PIA9 | 51 | 344 | 236 | 10,638 | 0.031 | 0.59 |
| P3G6 | 12 | 1,111 | 336 | 4,476 | 0.188 | 0.77 |
| PJBU | 58 | 648 | 646 | 24,259 | 0.025 | 0.50 |
| PVA9 | 62 | 472 | 224 | 25,661 | 0.018 | 0.68 |

- 限制：signature refit 是近似值。5 位合計 trunk 3,243，比作者文字的 5,538 少（可能少了 PRN4、或只算部分分支）；只當相對比較。
- 〔推論〕「trunk ÷ 全部」主要由 private 數決定，而 private 數隨定序的細胞數增加。P3G6 只有 12 顆細胞，比例最高，符合這個效應。
- 「每顆細胞的 truncal 比例」沒算：Fig5b 每顆細胞負擔用匿名 donor ID，對不回病人。每顆惡性細胞平均負擔約 1,200–2,300 個 SBS（callable 校正後），對照 trunk 344–1,111 個；粗估 0.2–0.7，不當證據。

## 能支持什麼

- 「bulk 看到的 truncal 比例」高於「單細胞真值的比例」：bulk 漏掉幾乎全部 private、約四分之一的 intermediate〔論文數字〕。
- 單細胞真值裡，帶 driver 的 intermediate 分支（亞株）真實存在，且有 convergent evolution〔論文〕。
- MRCA 之後突變速率變快，會讓 trunk 占比下降〔論文＋推論〕。

## 不能支持什麼

- 不能回答「truncal 比例和 clone 數的關係」：作者沒報每位病人的亞株數；n=6，兒童淋巴瘤。
- 細胞數是取樣選擇，「trunk ÷ 全部」不是腫瘤特性。
- short read、PTA 擴增；不是 long read。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- truncal 比例：可由補充檔近似算（上表）。亞株數：文中沒有數字，要看 Fig. 2 樹圖（未看）。

## 可再分析的資料

- 補充檔（開放，CC BY）：`41467_2026_74121_MOESM3_ESM.xlsx`（175 KB，Supplementary Data 1–12：臨床、driver、細胞 QC）、`41467_2026_74121_MOESM6_ESM.xlsx`（1.4 MB，Source Data：每類分支 signature 貢獻、每細胞負擔）。URL 前綴 `https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74121-w/MediaObjects/`。
- 程式：Zenodo records/19695227。原始 WGS：EGA EGAS50000001681（受控）。
