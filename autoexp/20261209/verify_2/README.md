# 獨立驗證 2（2026-12-09）：嘗試 7、8b、9 與探索線 C

所有分數用 `autoexp/20261208b/score_clusters.py` 對原分群檔重算（`rescore/`）：**38 組全部和 score.txt 逐字相符**。

## 1. 嘗試 7（`precluster_mprior.py`）
- 重算相符：cnHCC 15→14、cnHG 17→17、hold3 17→17、subc3 14→6、subc5 0→4。配對：subc3 mp 0 勝 8 負；subc5 4 勝 0 負；cnHCC 2 勝 3 負。重跑 s851 結果逐字相同（seed 固定）。
- hold3 的 mp 與 c1 輸出 20／20 逐檔相同（1+1 只有 c＝1），符合預期。
- 所有樹的 K（擬合群數）＝k_pre（非空群數），計數只由擬合決定，分派差異不影響 count_ok。
- EM：π_c 更新（每個 c 對 j 加總責任再正規化）、w 跨 c 合併、比率格點 M 步都正確。
- **問題 a（bootstrap 虛無資料）**：`simulate` 在 `while a[i]==0` 迴圈內重抽 (j, m)，等於「整體截斷」；擬合用的是「每個成分各自零截斷」，兩者不一致（低比率成分在虛無資料裡被低估）。修正版 `precluster_mprior_fixnull.py`（j、m 抽一次，只重抽讀數）：見下方「修正版結果」。
- **問題 b（分派和擬合不一致，小）**：分派用 logaddexp 對 m 取邊際（和擬合一致），但用未截斷 binomial、忽略 ρ（嘗試 7 ρ＝0，只差截斷項），上限 1−1e-4 vs 擬合 0.999。未分相（c＝0）與 c>6 的 SNV 用 ce＝2 並套用學到的 π_2——π_2 是「一條 HP 有 2 拷貝」的 m 比例，不是「總讀數、兩條 HP」的意思，語意錯置（不影響 K）。
- **`--only-c1`**：擬合確實只剩 c＝1（D.cs＝[1]，π≡1，等同普通混合）。但分派對 c≥2 用均勻 m 先驗＋logaddexp；嘗試 2 的 proto（`precluster_jointrho.py`）用 max over m；所以 c1 ≠ proto（subc3 14 vs 13、subc5 0 vs 1，分群檔不同），也 ≠ Rust 基線（ceil：14／1）。LOG 寫「即嘗試 2 的 proto」應改為「同框架、只擬合 c＝1」。
- 更正：數字不用改；機制敘述可保留（subc3 的 8 棵全是多切）。

## 2. 嘗試 8b（diplosim `--site-rho`）
- 分數重算 16 組全相符（3 clone ×2：14、13 最好）。
- 實作理論：給定 Beta 抽出的總 VAF q，alt 全在自己 HP、ref 依 p_o＝1/(2−CCF) 二項拆分 → 自己 HP 內 alt ~ Bin(n_x, h(q))，h(q)＝q/(q+(1−q)a)，a＝(1−c)/(2−c)。delta 法：**hVAF 有效 ρ／site_rho ≈ 4(1−c)/(2−c)**：CCF→0 時 2、0.5 時 1.33、0.8 時 0.67、CCF＝1 時 0（主幹 hVAF 恆為 1）。均值偏差 < 0.006（可忽略）。
- 實測（`eff_rho.txt`，自己 HP 深度 ≥ 10，HP 由真值 allele 定，含 alt＝0；動差法）3 clone、site_rho 0.008：CCF 0–0.1 **2.10**、0.1–0.3 1.70、0.3–0.5 1.82、0.5–0.7 1.27、0.7–0.9 1.08、0.9–0.99 ≈ 0；數值積分理論 1.92／1.75／1.48／1.09／0.86／0.29，相符。0.016 與 5 clone 同型。總 VAF 的 ρ／site_rho 0.8–1.3（≈ 1，模型正確）。
- 「中間 CCF」的 1.21／1.37 **依區間而變**（`mid_defs.txt`）：0.05–0.95 且 alt>0 → 1.23／1.40（可重現）；0.1–0.9 全部 → 1.52／1.60；0.5–0.9 → 1.19／1.20。單一倍數沒有意義。
- **反例（主要更正）**：宣稱「主幹附近 CCF 高的群有效 ρ 較大、單一 ρ 在高 CCF 補償不足 → 主幹旁多切」**方向相反**。有效 ρ 隨 CCF **遞減**；主幹 hVAF＝1 從不被切。多切位置（`split_where_try8.txt`，×1 3 clone）：被切開的真 clone CCF 0.15–0.65，0.008：<0.5 有 4 個、≥0.5 有 2 個；沒有一棵切主幹。
- 更正：「×2 好，是因為 3 clone 樹的 subclone 多在 CCF < 0.5，那裡 hVAF 有效 ρ 是 site_rho 的 1.5–2 倍；有效 ρ 隨 CCF 遞減（≈ 4(1−c)/(2−c)），主幹處為 0」。意外 #7 的「隨 CCF 變」成立，方向要寫清楚。

## 3. 嘗試 9（`--total`）
- 重算 12 組全相符：hv1 13+0+9+0＝22，tot 12+0+9+0＝21，淨 −1；tot 少切（vs detect）3 clone 5／5、5 clone 10／12。
- 程式檢查：`global P`＝P/2 後 logpmf、em、fit、simulate 都讀同一個模組層 P，一致；starts 用總 VAF a/d，和半格點同尺度；simulate 用 VAF 尺度的 rates 與總深度，一致；指派時 rates×2 回到 CCF、用自己 HP 讀數 p＝CCF·m/c，正確。在 diplosim 裡 alt 全在自己 HP，所以「HP alt>0」＝「總 alt>0」，零截斷一致。
- 小瑕疵：隨機起點 uniform(0.01,1) 在半格點下一半被夾到 0.4995（起點多樣性降低，不影響正確性）；fm 只要求自己 HP c＝1、沒要求另一條 HP c＝1，用在 CNA 資料時期望 CCF/2 會錯（本次 1+1 資料不受影響）。
- 機制補強（`merge_where_try9.txt`）：tot 併群裡「主幹吸收 subclone」3–4 組 vs hv1 1 組（3 clone）。原因比「解析度差」更具體：hVAF 下主幹恆為 1（零離散），總 VAF 下主幹在 0.5 且帶完整 ρ。
- 注意：同資料、同 ×1，Python 原型（13／0、9／0）與 Rust 8b（11／1、9／3）差到 2–3 棵，實作差異約等於雜訊量級，跨嘗試比較時要標明是哪個實作。

## 4. 探索線 C（TRACERx 深度）
- 獨立重寫（`tx_check.py`，主幹由邊表找唯一無親代節點，401 棵都和 `tree_meta.trunk` 一致；5 棵自環 n＝1）：n＝5 真實 30 棵、深度 2／3／4＝0.73／0.23／0.03、diplosim 0.31／0.56／0.13、**TVD 0.427 相符**；去掉多叉後 18／7／1 相符；9–15 平均深度 4.86 vs 5.11 相符。diplosim n＝腫瘤 clone 數含主幹，和真實定義一致；作者模擬 n 只有 15–24（500 棵，已核對）。
- 偵測試算：失敗 seed n14_s1450228 的殘留檔已用 SKIP 排除（檔案確實是上一個 seed 的複本）。`--n-snv 1000` 接近 TRACERx 每腫瘤突變數（中位 668、四分位 398–1111），合理。
- **措辭更正**：「n ≥ 9 diplosim 與作者模擬一致」只在 n 15–24 有比較；n 9–14 沒有作者模擬。另外 16–30 層葉子數真實 vs diplosim TVD 0.28（p 0.002），「n ≥ 9 沒有差異」只對深度成立，多叉每層都不同。

## 修正版結果（問題 a）
- subc3 6（K 20／20 相同）；subc5 4→3（2 棵 K 改變，一升一降）；cnHCC 14→13（s803 K 3→4）。修正後對 c1：cnHCC −2、subc3 −8、subc5 +3，合計淨 −7（原 −4）。**「不採用」的結論不變**，但數字建議改報修正版或註明虛無資料不一致。

## 檔案
`rescore/`、`eff_rho.{py,txt}`、`mid_defs.txt`、`split_where.py`／`split_where_try8.txt`、`merge_where.py`／`merge_where_try9.txt`、`tx_check.{py,txt}`、`precluster_mprior_fixnull.py`、`run_fixnull.sh`、`fixnull_mp_*`。
