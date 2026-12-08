# S01 Wang 2014 Nature：Nuc-Seq 單核定序（ER+ 與 TNBC 乳癌各 1 位）

**結論：** bulk 只看到 clonal 突變；單細胞多找到一大批 subclonal 突變，bulk 完全沒偵測到。所以 bulk 算出的 truncal 比例偏高〔論文全文〕。只有 2 個腫瘤，不能算 truncal 比例和 clone 數的相關。

## 逐字引句（〔論文全文〕）

- 定義（Results, ER tumor 節）："1) clonal mutations that were detected in the population sample and in the majority of single tumor cells, 2) subclonal mutations that occurred in two or more single cells, but were not detected in the bulk tumor, and 3) de novo mutations that were detected in only one tumor cell."
- ER+（同節）："As expected the 17 clonal mutations identified by population sequencing were present in a many of the single tumor cells, however we also identified 22 new subclonal mutations."；CNA 樹："single tumor cells shared highly similar CNAs (mean R2 = 0.89), representing a monoclonal population"。
- TNBC（Results, TNBC 節）："the 374 clonal nonsynonymous mutations detected by bulk sequencing were found in the majority of the single tumor cells, however we also identified 145 additional subclonal nonsynonymous mutations that were not detected in the bulk tumor"；"MDS identified 4 distinct clusters, corresponding to three tumor subpopulations (H, A1 and A2) and the normal cells"。
- Discussion："we identified hundreds of subclonal and de novo mutations that were present at low frequencies (<10%) in the tumor mass."；"no two single tumor cells are genetically identical, questioning the definition of a clone."

## 每腫瘤數字（〔再分析〕，用上面引句自己算）

| 腫瘤 | clonal（bulk 有） | subclonal（只有單細胞） | clonal 比例 | 亞群數 |
|---|---|---|---|---|
| ER+ | 17 | 22 | 17/39 = 0.44 | CNA 1 群（monoclonal）；SNV 亞群數文中沒寫 |
| TNBC | 374 | 145 | 374/519 = 0.72 | 3 個腫瘤亞群 |

- 分母只算 exome 的 nonsynonymous（ER+ 是 coding），不含 de novo（只在 1 顆細胞）。加上 de novo，比例會更低。
- 兩個腫瘤的突變率不同（作者模型：TNBC 13.3 倍），比例差異不能只歸因於亞群數。

## 能支持什麼、不能支持什麼

- **能：** 同一個腫瘤，bulk 的 clonal 集合幾乎都被單細胞確認，但 bulk 漏掉大量低頻 subclonal 突變 → bulk 的 truncal 比例是上限、偏高〔論文〕。對 Q2「觀察 ≠ 完整歷程」是直接證據。
- **不能：** n = 2，不能談 truncal 比例和 clone 數的相關。兩腫瘤的方向（亞群多者比例反而高）只是個案〔推論〕。

## 可取得性

- 每個突變的細胞矩陣在 Supplementary Table 5、7（沒下載）。原始資料 SRA SRA053195（文中寫的 accession，沒打開核對）。
