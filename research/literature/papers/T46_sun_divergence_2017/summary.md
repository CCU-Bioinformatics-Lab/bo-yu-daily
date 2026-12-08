# T46 Sun 等 2017：區域間遺傳分歧反映演化模式（Nat Genet）

**結論（3D 空間模型＋多區域 WES）：** 中性或弱選擇時，每個區域的 VAF 只有兩群：一群 public（VAF 0.5，起始前的突變），加上低頻 subclonal 尾巴。強選擇（s ≥ 0.02）時才出現多個高頻 subclonal 峰。模擬中 public 突變數是**固定輸入**（每顆虛擬腫瘤 100 個），不是模型產出。作者也指出 VAF 分群不等於唯一譜系。〔論文全文〕

## 逐字引句

- （Results）："under stronger selection (s≥0.02), multiple subclone expansions occur in different regions of the virtual tumor ... multiple peaks (mutational clusters) were observed in the SFS histograms due to the enrichment of high frequency (VAF>0.2) subclonal SSNVs under stronger selection"
- （同段）："under neutral growth, a neutral CSC-like model ..., or weak selection (s=0.01), subclonal composition is preserved in the final tumor. The SFS for these three modes were generally similar between regions consisting of two 'mutational clusters', namely a public cluster centered at VAF=0.5 composed of mutations that occurred prior to transformation ... and a right skewed distribution of private (subclonal) mutations at low VAF (<0.25)"
- （同段）："mutations that are subclonal in the whole tumor can appear 'clonal' within some samples due to sampling bias ... clonal SSNVs are not informative in this regard."
- （Online Methods）："For each virtual tumor, 100 clonal SSNVs were assigned to represent public mutations"
- （Results, COAD O）："mutational clusters do not guarantee unique lineages ... distinct lineages can have similar VAFs in the bulk tumor ... essentially every gland within a bulk region is a subclone ... emphasizing the star-like phylogeny predicted for a neutrally growing population"

## 能支持什麼

- 〔模型〕bulk 可偵測的亞株群數主要由選擇強度決定：中性 → 1 群 clonal＋尾巴（看起來像 0 個亞株）；強選擇 → 多峰。
- truncal 數在這類模型裡是外生參數；模型不預測它，也不預測它和亞株數的關係。
- 單一 bulk 會把局部 subclonal 誤認為 clonal（truncal 被高估）。

## 不能支持什麼

- 沒有算 truncal 比例；沒有真實腫瘤的逐一 truncal 比例 vs clone 數。
- 短讀 WES、多區域；本專案只優化一個 bulk sample。
