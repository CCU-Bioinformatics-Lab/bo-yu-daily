# T45 Williams 等 2016：跨癌種的中性腫瘤演化（Nat Genet）

**結論（模型＋bulk 再分析）：** 中性模型只描述 subclonal 突變：M(f) = (μ/β)(1/f − 1/f_max)。clonal（public）突變是第一顆癌細胞在起始前就帶有的，**不在模型內**。中性腫瘤的樹是自相似（fractal）、有大量混合的小亞株。〔論文全文〕

## 逐字引句

- （Results 模型段）："A cancer is founded by a single cell that has already acquired a significant mutation burden: these 'pre-cancer' mutations will be borne by every cell in the growing tumor, and so become 'public' or clonal."
- （Discussion 圖說 "Neutral evolution and tumor phylogeny"）："the tumor phylogeny displays a characteristic fractal topology that is self-similar ... Clonal mutations in a sample (not considered in the model) arose in to the most recent common ancestor of the sampled cells."
- （Online Methods）："The high boundary fmax is necessary to filter out public mutations that were present in the first transformed cell." 擬合範圍用 [0.12, 0.24]。
- （Online Methods 模擬）："we accurately recover (to within 15%) the mutation rate for 95% of simulations across different numbers of clonal mutations"

## 能支持什麼

- 中性理論中，truncal 數和 subclonal 尾巴是兩個獨立量：truncal = 起始前負擔；subclonal 數 ∝ μ/β 與偵測下限 f_min〔模型〕。所以 bulk 的 truncal 比例 ≈ T ÷ (T + (μ/β)(1/f_min − 1/f_max))，隨偵測深度改變〔推論，由本式推得〕。
- 中性下沒有離散的「亞株數」；bulk 看到幾群取決於偵測門檻。

## 不能支持什麼

- 不預測 truncal 比例與 clone 數的關係（clonal 被排除在模型外）。
- 中性模型的適用性有爭議（之後多篇回應），本檔沒讀回應。
