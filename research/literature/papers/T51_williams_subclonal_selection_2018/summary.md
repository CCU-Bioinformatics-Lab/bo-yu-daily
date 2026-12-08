# T51 Williams 等 2018：從 bulk 資料量化亞株選擇（Nat Genet）

**結論（分支過程模型＋Bayesian 推論）：** 模型中第一顆癌細胞帶的 clonal 突變數是可調輸入；亞株群的平均 VAF 代表亞株大小，群中突變數代表亞株年齡。深度 <100X 時，亞株結構被掩蓋，模型選擇會偏向中性（0 個亞株），即使真值有亞株。〔論文全文〕

## 逐字引句

- （Methods）："this first cell will therefore be carrying a set of mutations (the number of these mutations can be modified) that will be present in all subsequent lineages, and thus appear as clonal"
- （Results）："the mean VAF of the cluster is a measure of the relative size of the subclone within the tumour, and the total number of mutations in the cluster (i.e. the area of the cluster) indicates the subclone's relative age"
- （Results）："Depths of sequencing of less than 100X preclude a robust quantification of subclonal dynamics, and moreover the neutral model is preferred by our Bayesian model selection framework, even when it is false"

## 能支持什麼

- 〔模型〕觀察到的亞株數受深度限制（深度低 → 少算亞株）。
- 〔推論〕早出現、已長大的亞株帶較多突變；若它接近 sweep，這些突變在 bulk 會靠近 clonal 峰，拉高觀察 truncal 比例。
- truncal 數仍是外生輸入，模型不預測兩者關係。

## 不能支持什麼

- 沒有算 truncal 比例 vs clone 數；short read bulk 推論。
