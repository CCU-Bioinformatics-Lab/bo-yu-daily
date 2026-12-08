# T44 Durrett 2013：指數成長癌細胞族群中中性突變的族群遺傳（Ann Appl Probab）

**結論（數學定理）：** 指數成長族群中取 n 顆細胞，譜系樹近似星狀。被 2 ≤ m < n 顆細胞共有的位點數有上界、和族群大小 N 無關；只出現在 1 顆細胞的位點數約隨 n·log(N) 增加。所以「每顆細胞的突變」主要是 founder 帶來的 trunk 加上細胞自己的 private 突變，中間層級（亞株共有）很少。〔論文全文〕

## 逐字引句

- Theorem 2（XML 轉寫）："E η_{n,m} → Nν/γ · 1/(m(m−1)), 2 ≤ m < n；∼ nν/γ · log(Nγ), m = 1"。注意：XML 第一式寫成大寫 N，但同頁文字說 2 ≤ m < n 的值「bounded independent of the final population size」且「the sample size replaces the population size in formula (5)」，所以第一式應是 n。未對 PDF 核對，引用前要查原文。
- （Theorem 2 後）："genealogies in exponentially growing population tend to be star-shaped ... (i) for a fixed sample size, Eη_{n,m}, 2 ≤ m < n are bounded independent of the final population size"
- 有 driver 波（Section 3 前後）："the genealogies of the most prolific type 1 mutants will be approximately star-like so they will mostly have different mutations."

## 能支持什麼

- 理論解釋〔模型〕：單細胞或單細胞衍生株的 trunk 比例 ≈ T ÷ (T + private)；private 隨族群成長時間（log N）增加。中性指數成長下，亞株共有突變少，樹形接近「trunk＋星狀」。
- 和 T42、B2905、HG008 每株約 0.6 的觀察方向一致〔推論〕。

## 不能支持什麼

- 中性、well-mixed、指數成長假設；沒有空間、沒有選擇（driver 波部分只談近似）。
- 定理沒有 truncal 突變數 T 本身（T 是 founder 前累積，在模型外）。
- 〔推論〕原式在 XML 轉文字時可能有排版損失；引用前請對原 PDF。
