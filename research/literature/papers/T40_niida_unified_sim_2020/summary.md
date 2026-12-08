# T40 Niida 2020：統一模擬模型（PeerJ）

**結論（模型）：** 在這個 agent-based 模型裡，driver 效果強 → 線性取代（linear-replacing），clonal mutation proportion 大、腫瘤同質；driver 效果弱 → 多個亞株並存（driver-branching）。所以「clonal 比例高」和「亞株少」由同一個參數（driver 強度 f）一起決定，方向相反。中性模型的亞株數則取決於突變率和頻率門檻，門檻越低亞株越多（冪次律）。〔論文全文〕

## 逐字引句

- 定義（Results, summary statistics 段）："we defined the mutations that occur in 95% or more of the 1,000 cells as clonal mutations, and the others as subclonal mutations ... The degree of ITH was also measured by Shannon and Simpson indices, which were calculated based on the proportions of different subclones ... after removing mutations having a frequency less of than 5% or 10%"
- 選擇強度（Results, Driver model）："When the value of f is large (e.g., f = 10^0.9), driver-branching 0.05 is small, but the clonal mutation proportion is large, which suggests that the linear-replacing process generates a homogeneous tumor"
- 機制（同段）："under the assumption of weak driver mutations, before a clone that has acquired the first driver mutation becomes dominant, other clones that have acquired different mutations expand, leading to the driver-branching process ... under the assumption of strong driver mutations, a clone that has acquired the first driver mutation rapidly expands to obtain more driver mutations serially, leading to the linear-replacing process"
- 低突變率例外（同段）："in the case of a low mutation rate (e.g., md = 10^−3), a small f value is insufficient to cause expansions of multiple clones"
- 中性模型亞株數（Results, Neutral model）："the simulated tumor presents an increasing number of subclones as the frequency cutoff is lowered. The linearity of the log–log plot demonstrates that the power law is hidden in the mutation profile"

## 能支持什麼

- 模型層級：選擇強度（sweep 是否完成）同時推高 clonal 比例、壓低亞株數。這是「兩者負相關」的一個機制解釋〔模型〕。
- 「亞株數」不是固定的生物量：在中性模型中，它隨偵測門檻改變。

## 不能支持什麼

- 沒有真實腫瘤資料；沒有給出 clonal 比例對亞株數的定量曲線（只有 heat map，數值在圖上，本檔沒讀圖）。
- clonal 定義是「1,000 顆取樣細胞中 ≥95%」，不是 bulk CCF 分群；和 TRACERx／HG008 的 truncal 定義不同。
- 〔推論〕若真實腫瘤大多不在 linear-replacing 區，模型預測的負相關可能很弱。
