# Gerstung et al. 2020（Nature 578:122–128）投影片 claim 核對

## 讀了什麼

- 來源：Europe PMC 全文 XML（PMC7054212，`/webservices/rest/PMC7054212/fullTextXML`）。內容和 PMC 網頁同一份 JATS 全文。我把它轉成純文字後，用關鍵字定位，再讀出前後整段。
- **逐字讀過的段落：** Results 的 "Timing of point mutations in driver genes"、"Timing of mutational signatures"、"Chronological time estimates"；Discussion 前半；Methods 的 "Timing of mutational signatures"、"Real-time estimation of WGD and MRCA"、"Cancer timelines"；Fig. 2、4、5、6 的圖說；Extended Data Fig. 1、7、8、9 的圖說。
- **沒讀：** Supplementary Information（含 section 5 signature 方法、section 6 real-time 方法的細節）。Fig. 1、3 與 Extended Data Fig. 2–6 的圖說只掃過。作者名單、致謝、參考文獻沒讀。
- 下面的英文引文都逐字複製自全文，並寫出所在段落。

---

## A. 「吸菸 SBS4 後期降為 0.43 倍」

**數字正確。比較的兩段時期，原文寫得不明確。**

Results，"Timing of mutational signatures"：

> "As one may expect, signatures of exogenous mutagens are predominantly active in the early clonal stages of tumorigenesis. These include tobacco smoking in lung adenocarcinoma (signature SBS4, median fold change 0.43, IQR 0.31–0.72), consistent with previous reports 37, 38, and ultraviolet light exposure in melanoma (SBS7; median fold change 0.16, IQR 0.09–0.43)."

- 癌別：**lung adenocarcinoma（肺腺癌）**，不是全部肺癌。
- 比較的兩段時期：這句沒有寫明。同一段的 SBS9 有明確寫 "from clonal to subclonal stages"，SBS4 這句沒有。這句說 "predominantly active in the early clonal stages"，而 Fig. 4c 畫的是 early → late clonal。所以 SBS4 **最可能是 early clonal → late clonal**。〔推論〕要確定，需要查 Fig. 4c 的 source data 或 Supplementary section 5。
- 「倍數」的定義。Fig. 4 圖說 c：

> "c, Fold changes between relative proportions of early and late clonal mutations attributed to individual mutational signatures. Points are coloured by tissue type. Data are shown for samples (n = 530) with measurable changes in their overall mutation spectra and restricted to signatures active in at least 10 samples."

  所以 0.43 是 **signature 占該時期突變的相對比例** 的倍數變化，不是絕對突變速率的倍數。而且它只算了 mutation spectrum 有顯著改變的樣本（n = 530），不是全部樣本。
- Methods，"Timing of mutational signatures"："Time-resolved exposures were calculated using non-negative linear least squares."

## B. 「APOBEC 後期 2.0 倍」

**數字正確。比較的是 early clonal → late clonal，涵蓋多種癌別。**

Results，"Timing of mutational signatures"：

> "Some mutational processes tend to increase throughout cancer evolution. For example, we see that APOBEC mutagenesis (SBS2 and SBS13) increases in many cancer types from the early to late clonal stages (median fold change 2.0, IQR 0.8–3.6), as does a newly described signature SBS38 (median fold 3.6, IQR 1.8–11). Signatures of defective mismatch repair (SBS6, 14, 15, 20, 21, 26 and 44) increase from clonal to subclonal stages (median fold 1.8, IQR 1.2–3.0)."

- 比的是 early → late clonal，**不是** clonal → subclonal。
- IQR 是 0.8–3.6，下緣低於 1。代表有相當比例的樣本其實沒有增加。
- 和 A 一樣，這是相對比例的倍數變化，只算 spectrum 有改變的樣本。

## C. 「CpG>TpG（SBS1）速率 1–10 倍」，選 5×（腦 2.5×、卵巢 7.5×）

**1–10 倍是作者的估計值。5× / 2.5× / 7.5× 是根據估計「選定」的模型假設。唯一直接量到的值，是復發配對樣本中的 7.5 倍。**

Results，"Chronological time estimates"：

> "Our supplementary analysis suggests that, although the baseline CpG>TpG mutation rate in cancers is very close to that in normal cells, there appears to be a moderate increase (1–10 times, adding between 20 and 40% of mutations) in cancers (Extended Data Fig. 8). As this shifts chronological timing estimates, we model different scenarios of the evolution of the CpG>TpG mutation rate (Fig. 5a)."

Methods，"Real-time estimation of WGD and MRCA"：

> "For tumours with several time points, the set of mutations shared between diagnosis and relapse (n D) and those specific to the relapse (n R) was calculated. The rate acceleration was calculated as: a = n R / n D × t D / t R. This analysis was performed separately for all substitutions and for CpG>TpG mutations. On the basis of these analyses, a typical increase of 5× for most cancer types was chosen, with a lower value of 2.5× for brain cancers and a value of 7.5× for ovarian cancer."

> "As this is generally unknown, we performed Monte Carlo simulations of rate accelerations spanning an interval of 15 years before diagnosis, corresponding roughly to 25% of time for a diagnosis at 60 years of age, noting that a 5× rate increase over this duration yields an offset of about 33% of mutations, compatible with our data. Subclonal mutations were assumed to occur at full acceleration."

Results（卵巢）："...a CpG>TpG rate increase of 20-fold, which would be far beyond the 7.5-fold rate increase observed in matched primary and relapse samples 39 (Extended Data Fig. 8f)."

Extended Data Fig. 8 圖題："Age-dependent mutation burden and relapse samples indicate near-normal CpG>TpG mutation rate in cancer, with moderate acceleration during carcinogenesis." 圖說 h："Increase in CpG>TpG mutation rate inferred from paired primary and relapse samples for six cancer types."

要注意的地方：
- 「1–10 倍」來自兩個分析：年齡回歸的 offset，加上少數癌別（6 種）的初發／復發配對。它是**範圍估計**，不是逐一量到的值。
- 5×、2.5×、7.5× 原文用 "was chosen"，是**建模用的設定值**。作者也拿 1×、2.5×、5×、7.5×、10×、20× 做情境分析（見 Fig. 6 圖說）。
- 原文寫的是 "CpG>TpG mutations" 在 NpCpG context，**沒有寫成 SBS1**。CpG>TpG 和 SBS1 大致對應，但投影片寫「SBS1」屬於轉述。〔推論〕
- 這個加速用來把 molecular time 換成年數。它不是用來改 clonal/subclonal 比例。

## D. 整體比例 22% / 7% / 53% / 17%

**正確。**

Results，"Timing of point mutations in driver genes"：

> "Out of the 47 million point mutations in 2,583 unique samples, 22% were early clonal, 7% late clonal, 53% unspecified clonal and 17% subclonal (Fig. 2a). Among a panel of 453 cancer driver genes, 5,913 oncogenic point mutations were identified 4, of which 29% were early clonal, 5% late clonal, 56% unspecified clonal and 8% subclonal."

- 單位：point mutations（SNV＋indel），跨 38 種癌別合計，不是每個腫瘤的中位數。
- 合計 clonal ≈ 82%，subclonal 17%。
- 小差異：本文寫 2,583 unique samples；Fig. 2a 圖說寫 "distribution of point mutations over different mutation periods in n = 2,778 samples"。
- subclonal 的定義（Results 開頭）："...subclonal mutations, which are present in only a subset of cells and have occurred after the most recent common ancestor (MRCA) of all cancer cells in the tumour sample"。

## E. 論文有沒有把 signature 變化或速率加速連到 truncal／subclonal 比例？

**沒有。在本文、Methods 與上列圖說中，我沒找到「signature 變化或速率加速會讓 clonal（truncal）比例變高或變低」的敘述。**（搜尋的關鍵字：truncal、trunk、inflat、MRCA、acceleration、fold change；範圍：全文 XML，Supplementary 除外。）全文完全沒有出現 truncal 或 trunk。

和這個問題最接近的原文有四段：

1. Results，"Chronological time estimates"："However, this relation will be nonlinear if the mutation rate changes over time, and is inflated by acquired mutational processes, as suggested by the analysis in the previous section."
   → 作者說後天獲得的突變過程會「膨脹」molecular time 和真實時間之間的關係。這句講的是**時間換算**，不是 clonal/subclonal 比例。
2. Fig. 5a 圖說："A greater increase before diagnosis indicates an inflation of the mutation timescale."
3. Methods："Subclonal mutations were assumed to occur at full acceleration. The proportion of subclonal mutations was divided by the number of identified subclones, thus conservatively assuming branching evolution."
   → 這是**假設**：subclonal 期的突變以加速後的速率累積。作者用它來換算 MRCA 時間，不是推論 subclonal 比例。
4. Extended Data Fig. 9d 圖說："Early molecular timing is thus caused by a depletion of early CpG>TpG mutations, rather than an inflation of late CpG>TpG mutations."
   → 這句和「起始後速率變快 → 後期突變變多」的簡化說法**方向不完全一致**。作者認為 WGD 的 molecular time 偏早，原因是早期 CpG>TpG 突變偏少，不是晚期突變被灌多。

所以：
- 「早期 signature 強 → truncal 比例變高」：**推論**。論文只報告 SBS4、SBS7 等在早期的相對比例較高（A），沒有說這會改變 clonal 比例。另一個因素：late clonal 和 subclonal 是兩種不同的比較；SBS4 的數字可能完全落在 clonal 期之內（early vs late clonal）。
- 「起始後速率變快 → truncal 比例變低」：**推論**。論文用加速來換算時間，並且「假設」subclonal 期是全速。它沒有分析加速對 clonal/subclonal 比例的影響。上面第 4 段還提醒，早期偏少也能解釋同一個現象。

## F. 判定與建議措辭

| 投影片 claim | 判定 | 建議措辭（≤ 20 字） |
|---|---|---|
| 吸菸 SBS4 後期降為 0.43 倍 | 論文數字；時期的寫法要修 | 肺腺癌 SBS4 早→晚期比例 0.43 倍 |
| APOBEC 後期 2.0 倍 | 論文數字（early→late clonal） | APOBEC 早→晚克隆期比例 2.0 倍 |
| CpG>TpG（SBS1）速率 1–10 倍 | 論文估計；5× 是模型設定 | CpG>TpG 估加速 1–10 倍，取 5× |
| 22/7/53/17% | 論文結論（數字正確） | 點突變 82% clonal、17% subclonal |
| 早期 signature 強 → truncal 比例變高 | 論文數字但連結是推論 | 推論：早期突變多，主幹可能較長 |
| 起始後速率變快 → truncal 比例變低 | 論文數字但連結是推論；ED Fig. 9d 提醒有其他解釋 | 推論：後期加速，分支可能較長 |

補充：
- A 的措辭用「早→晚期」，是依 Fig. 4c 推定的時期〔推論〕。如果要完全安全，可以寫「肺腺癌 SBS4 隨時間降至 0.43 倍」。
- 所有倍數都是「相對比例」的倍數，只算 spectrum 有顯著改變的樣本（early/late n = 530；clonal/subclonal n = 729）。不要寫成「速率」。
- 「SBS1」改寫成「CpG>TpG」，和原文一致。
