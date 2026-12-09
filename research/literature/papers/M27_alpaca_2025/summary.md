# M27 ALPACA（Pawlik et al.；Nature 2025）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Supplementary Information（MILP 與模型選擇細節）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組看單倍型／allele-specific 拷貝數，對應「subclonal CN 讓分群多切」（問題 2）。

## 一句話

- 真值來源：MASCoTE 模擬 64 組 [L.29]、CONIPHER 產生的 TRACERx 風格模擬 150 組 [L.31、L.159]；另用兩組單細胞資料（肺鱗癌 SPRINTER、乳癌）當參考 [L.39–41]。輸入：SNV 建好的 clone 樹、每份樣本的 clone 比例、allele-specific 小數 CN（含信賴區間）[L.23、L.117]。**必須多樣本** [L.93]。程式公開（求解器 Gurobi）[L.127、L.401]。〔論文〕
- 方法核心：先只用 SNV 建樹（CONIPHER），把樹和 clone 比例當固定骨架，再逐段用 MILP 推每個 clone（含已滅絕的祖先 clone）的整數 allele-specific CN [L.23–25、L.89]。

## 方法〔論文〕

- 演化限制：LOH 不可逆；每條根到葉的路徑上，增／減的切換次數上限 2；在能解釋資料的解中取 CN 事件最少的 [L.111]。
- 目標：先讓「預測小數 CN 落在信賴區間外的樣本數」最少，再讓預測與觀測的絕對差最小 [L.125]。
- 每段獨立求解，事件數上限 λ_s 用 Kneedle 找肘點選 [L.133]；中位每腫瘤 19 分鐘，最長 36 小時 [L.139]。
- 前提：SNV 突變率夠高，每個 clone 都有 SNV 當條碼；模擬估計每次分裂約 0.3 個 SNV 就夠 [L.21]。也檢查過移除 CN 變異最大的 5–50% 基因組後，CONIPHER 的突變對關係是否改變 [L.203、L.357]。

## 結果〔論文〕

- MASCoTE：準確度勝過 HATCHet2（P = 5.3×10⁻¹⁰）與 cloneHD（P = 0.0011）[L.29]。
- Tx 模擬：> 99%（3,170,094／3,179,926）clone×allele 段的 CN 正確 [L.33]；CONIPHER＋ALPACA 對 HATCHet2＋MEDICC2：平均 HD 0.12 對 0.35、TVD 0.16 對 0.48 [L.35]；對 TUSV-ext：HD 0.19 對 0.58 [L.37]。
- 單細胞參考：肺鱗癌 HD 0.24 對 HATCHet2＋MEDICC2 的 0.50 [L.39]；乳癌 510/522 段與單細胞一致 [L.41]。
- TRACERx421：395 個原發、126 組原發＋轉移，得 4,024 個原發與 1,847 個轉移 clone 的 CN [L.47]；低比例 clone（如 18–42%）的 LOH、amplification 在樣本層級分析中會被漏掉或時序判反 [L.49–51]。
- 臨床：clone 間 CN 差異最大值（CCD）高者無病存活較差；轉移播種 clone 的 CIN 較高 [L.83–85、L.89]。

## 限制〔論文〕

- 需要多樣本；結果依賴上游 SNV／CN 呼叫、樹與 clone 比例的品質；目前不把 clone 比例的不確定性納入，作者建議之後可「推完 CN 再回頭修 clone 比例」[L.93]。

## 對本研究的意義〔推論〕

- **問題 2：** ALPACA 和 haploclone 現行流程的分工一樣：先用 SNV 定 clone（haploclone 只用 CN = 1 的 HP 擬合），再處理 CN。差別在 ALPACA 第二步是「在樹上推每個 clone 的 CN」，而 haploclone 第二步只是依輸入的整數 CN 和 m 分派 SNV。把輸入 CN 換成「樹上推出的 clone CN」，正是解決 subclonal CN 的方向；作者建議的「推完 CN 再修 clone 比例」[L.93] 就是一次迭代。
- **單一樣本時：** 每段每條 allele 只有一個方程式，比 ALPACA 的多樣本更不唯一；但長讀長多出兩個訊號：HP1／HP2 各自的深度，以及該段 SNV 的 hVAF（在 CNA 前後發生，期望值不同）。加上「CNA 只發生在樹上一條邊」的節約假設，候選組合只有「邊數 × 事件種類」，可以窮舉。
- **問題 1：** ALPACA 靠「每個 clone 都有 SNV 條碼」[L.21]；5 clone 少切正是條碼太少的 clone。反過來，若某 clone 有私有 CNA，HP 深度偏移可當第二種條碼。
- **問題 5：** Tx 模擬來自 CONIPHER 的模擬器 [L.159]，和 diplosim 同源，拿它比樹深度解釋不了「TRACERx 樹比 diplosim 淺」。TRACERx 是短讀長；使用者 2026-12-09 已允許 short read 當驗證參考，可以用來比較。

## autoexp 可能方向

1. **在樹上推 clone 的 HP CN，再重新分派 SNV（問題 2）**
   - 做法：預先分群後，對每個 subclonal CN 的位置窮舉「CNA 在哪條邊、哪條 HP、增或減或 LOH」，用該位置的 HP 深度與 hVAF 選最佳；遵守 ALPACA 的限制（LOH 不可逆、最少事件）[L.111]。選好後用新的期望 hVAF 重新分派這些 SNV，必要時更新群的 CCF（一次迭代）。
   - 需要：haploclone 預先分群輸出（群 CCF、群數）、diplosim 含 CNA 的真值（`CN_A`、`CN_B`、`CN_PREVALENCE`、`TRUE_CCF`）。
   - 第一步：可辨識性檢查。只用真值群 CCF 與真值樹，對每個 subclonal CN 位置窮舉候選，看在深度 40 下正確候選是第一名的比例。若 < 50%，單樣本做不起來，就不往下做。
2. **用私有 CNA 救回被併掉的 clone（問題 1）**
   - 做法：5 clone 少切時，檢查被併掉的 clone 是否帶私有 CNA；若有，用該 CNA 位置的 HP 深度偏移當額外條碼，判斷併掉的群該不該拆。
   - 需要：40 棵 5 clone 樹的真值與 haploclone 結果（20261208b）。
   - 第一步：統計被併掉的 clone 中，有私有 CNA 的比例；若接近 0（例如目前 CN 參數下 CNA 多為 truncal），此方向在現行模擬設定下無用，直接放棄。

## 相關

- [M24](../M24_hatchet_2020/summary.md) HATCHet：比較對象，也是 MASCoTE 的來源。
- [B05](../B05_medicc2_2022/summary.md) MEDICC2：比較對象（HATCHet2＋MEDICC2）。
- [M05](../M05_tusv_ext_2022/summary.md) TUSV-ext：比較對象 [L.37]。
- [A02](../A02_sprinter_2025/summary.md) SPRINTER：肺鱗癌單細胞參考資料 [L.39]。
- [M26](../M26_refphase_2023/summary.md) Refphase：同團隊的 haplotype 定相。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：CN 當已知輸入的建樹器，ALPACA 是其下游互補。
