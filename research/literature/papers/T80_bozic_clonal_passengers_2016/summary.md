# T80 — Bozic I, Gerold JM, Nowak MA. Quantifying Clonal and Subclonal Passenger Mutations in Cancer Evolution. PLoS Comput Biol 2016;12:e1004731.

讀取層級：〔論文全文〕Europe PMC 全文 XML 轉純文字；Supplementary 與圖本身沒看。行號指本目錄 `fulltext.md`。

## 結論
- **同一個參數 δ = d/b（死亡率／出生率）同時決定樹形和 clonal passenger 數。**〔模型〕δ 小 → 前三個存活突變的樹最可能是星狀；δ 接近 1 → 最可能是直線。
- clonal passenger 期望數 δu/(1−δ)，subclonal（頻率 > α）期望數 u(1−α)/((1−δ)α)。兩者都隨 1/(1−δ) 放大。〔模型〕
- 〔推論，用式 (5)(6) 自算〕只看擴張期累積的 passenger，clonal 比例 = δα/(δα+1−α)：α=0.1 時 δ=0.72 為 0.074、δ=0.99 為 0.099。樹形從星狀變直線，這個比例幾乎不變。加上起始前突變負擔 C0 後，比例才會隨 δ 明顯改變。
- 模型只有中性 passenger，沒有新 driver；作者寫明加入 driver 會改變頻率與樹形。

## 逐字引句
- 第 27 行：「When δ = 0.72, the most likely phylogeny including the founding population (type-0) and the first surviving mutations is star-like (first tree in Fig 3A). In contrast, when δ = 0.99, the most likely phylogeny is linear (last tree in Fig 3A).」
- 第 36 行：「the expected number of subclonal mutations present at a frequency larger than α is m¯s=u(1-α)(1-δ)α(5) Similarly, the expected number of clonal passenger mutations is given by m¯c=δu1-δ(6)」（XML 轉文字後分式符號消失；原式為 u(1−α)/((1−δ)α) 與 δu/(1−δ)）
- 第 48 行：「The ratio δ also determines the shape of the cancer's phylogenetic tree, which is star-shaped for fast growth and linear for slow growth (Fig 3).」
- 第 56 行：「The addition of drivers may change both the observed mutational frequencies and the phylogenies of the occurring mutations.」

## 能支持
- 「樹形與 clonal 數被同一參數連動」的模型例子。
- 「不同樹形、相近 clonal 比例」在這個模型中可以出現（〔推論〕自算）。

## 不能支持
- 重建後的 clone 樹形（這裡的樹是前三個存活突變的真實譜系，不是 bulk 重建結果）。
- 有 driver、有空間結構時的情形。
