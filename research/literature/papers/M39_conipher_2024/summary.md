# M39 CONIPHER（Grigoriadis et al.；Nature Protocols 2024）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。**讀的是 2023-02 預印本（Protocol Exchange，CC-BY），不是期刊正式版**；Supplementary Methods（檢定、SCE、edge probability 公式）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。diplosim 的模擬步驟就是照 CONIPHER 的模擬程式（TRACERx_simulation_tool）移植的（`diplosim/docs/conipher_steps.md`）。

## 一句話

- 真值來源：150 組 TRACERx 風格模擬（每腫瘤 2–3／4–7／> 7 個樣本各 50 組）[L.243–252]；模擬框架細節在 M40。輸入：處理好的 SNV 表＋拷貝數、purity、ploidy [L.153–154]。**設計給多區域樣本**；單樣本不是測試情境。程式公開（R）[L.995–997]。〔論文〕
- 方法：PyClone 分群前後各加一道「去錯」關卡，再用成對巢狀檢定建樹、列舉全部可行樹並排序。〔論文〕

## 方法〔論文〕

- **分群四步** [L.162–177]：(1) 用拷貝數與 purity 把 VAF 換成 PhyloCCF（含 subclonal CN 校正）；(2) 依「各樣本有無突變」先分組；(3) 每組分別跑 PyClone；(4) 刪掉少於 5 個突變的群；**兩個 subclonal 群若只因 subclonal CN 校正才分開，就撤掉校正併回去** [L.175、L.1174–1176]。
- **建樹** [L.189–235]：每群每樣本算 PhyloCCF 95% CI；成對做兩個單尾檢定判斷能否巢狀；能包住所有群的是 truncal [L.192–196]。群內突變在染色體上比 truncal 群更集中的，視為 CN 造成的假群並刪除 [L.199–201]。
- 修剪祖先圖成樹，**偏好較線性的樹形** [L.206]；造成環、或同層 CCF 總和超過門檻（預設多 10%）的群刪掉，刪的突變越少越好 [L.207–210]。
- 列舉所有符合巢狀結構的替代樹；全部樹都有的邊叫 consensus 邊 [L.216–222]。用兩個指標排序：巢狀誤差最小（sum condition error，SCE）與邊出現頻率最高（edge probability）[L.224–230]。

## 結果〔論文〕

- 找對 truncal 群：CONIPHER 141/150（94%），Pairtree 83/150、LICHeE 84/150 [L.297–299]。CITUP 在真值群上 150/150 失敗 [L.295–296]。
- 偵測植入的雜訊群：51%（77/150）；LICHeE 2% [L.310]。**樣本少（2–3 個）時 38/50 沒抓到**，因為雜訊群照樣放得進樹 [L.312–314]。
- 替代樹中，SCE 低、edge probability 高的樹，descendant accuracy 較高 [L.323–333]。
- PhyloWGS 在低樣本組 50 組只跑完 3 組（8 小時限制）[L.272–273]。

## 限制

- 〔論文〕不吃原始讀數，要先有 SNV 與 CN 呼叫 [L.346–348]。
- 〔推論〕所有正確率來自作者自己的模擬框架（同一團隊），沒有外部真值。去錯關卡（巢狀檢定、crossing rule）靠多樣本；作者自己的數據顯示 2–3 個樣本時雜訊群大多抓不到，單樣本只會更差。
- 〔推論〕「偏好線性樹」是建樹的選擇，不是生物結論；拿 CONIPHER 樹當樹形參考時要記得這個偏向。

## 對本研究的意義〔推論〕

- **問題 2（subclonal CN 多切）：** CONIPHER 第 (4) 步正是對症：「兩群的差別只來自 subclonal CN 校正 → 併回」[L.175]，以及「群內突變集中在少數染色體 → CN 造成的假群」[L.199]。haploclone 現在只用 CN = 1 的 HP 擬合、再依 m 分派；多切的群可用同樣兩個檢查判斷。兩者都是已發表規則，不必自己調門檻。
- **問題 4（相容集合大）：** 「列舉全部可行樹＋SCE／edge probability 排序＋consensus 邊」[L.216–230] 是處理相容集合的現成做法。haploclone 多了 HP 共現證據，可當額外的邊權重。
- **問題 5（模擬真實性）：** diplosim 的樹形產生方式繼承自這套模擬（見 M40）。CONIPHER 的基準測試會植入一個「假群」當雜訊 [L.306–310]；diplosim 目前沒有雜訊模型，這是最接近、且和原框架一致的雜訊形式。使用者 2026-12-09 已允許 diplosim 再模擬雜訊（預設關、用旗標開），這一項可以直接做。
- **問題 1：** 預設刪除 < 5 個突變的群 [L.175]，等於承認小群分不出來；haploclone 併掉 SNV 少的 clone 與此一致，不一定是缺陷。

## autoexp 可能方向

1. **用 CONIPHER 兩道 CN 去錯規則處理多切（問題 2）**
   - 做法：預先分群後，對每個群 (a) 算它的 SNV 落在 subclonal CN 區段的比例；(b) 照 CONIPHER 比較該群與 truncal 群的染色體分布；(c) 若把該群 SNV 的 CN／m 換回「不校正」時 CCF 和另一群一致，就併回。規則照論文定一次，不跟著結果調。
   - 需要：autoexp 20261208b 的 CN-aware EM 輸出、diplosim 真值 CN 區段。
   - 第一步：在已知多切的樹上，列出每個多出來的群的 (a) 值，對照真群。多出來的群 (a) 明顯偏高、真群接近全基因組平均，規則才可分；否則放棄。
2. **在相容集合上用 edge probability＋HP 共現排序（問題 4）**
   - 做法：用真值群列舉 sum rule 相容的所有樹，算每條邊的出現頻率；再把 `--pair-pool` 的上下游／分支判斷當加權，排出第一名。
   - 需要：haploclone 的相容集合列舉（12-08 計分法）。
   - 第一步：40 棵 5 clone 樹，比較真樹在「只用 edge probability」與「加 HP 共現」兩種排序下的名次；名次沒變就停。
3. **diplosim 加 CONIPHER 式假群（問題 5）**
   - 做法：照 TRACERx 模擬，加少量 SNV，其 VAF 用隨機 clone 比例算（M40 [L.118]）。
   - 第一步：10 棵樹、5% 假 SNV，看 haploclone 是否多出一群；只回答「有沒有影響」，不碰真實雜訊比例。

## 相關

- [M40](../M40_tracerx421_2023/summary.md) TRACERx421：CONIPHER 的伴隨論文，模擬框架數學細節在那篇。
- [M27](../M27_alpaca_2025/summary.md) ALPACA：在 CONIPHER 樹上推 clone 的 allele-specific CN。
- [M17](../M17_submarine_2021/summary.md) SubMARine、[M13](../M13_pairtree_2022/summary.md) Pairtree：比較對象／相容集合處理。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：TRACERx 多解問題。
- [M01](../M01_phyclone_2025/summary.md) PhyClone；[truncal 比例 0.5 的來源](../../surveys/truncal_fraction_2026-11-21/summary.md)。
