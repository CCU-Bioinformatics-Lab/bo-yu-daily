# M37 CONET（Markowska … Szczurek；Genome Biology 2022）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Additional files 1–7 沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（自訂生成模型）；真實資料（乳癌異種移植 DLP 260 顆、ACT 1024 顆）沒有真值，只和其他工具比 CN 呼叫與事件樹。讀長：無關（輸入單細胞全基因體 bin 的校正讀數）。輸入：每顆細胞每個 bin 的校正讀數＋候選斷點清單。單樣本：不適用（純單細胞 CN）。程式：公開（`szczurek-lab/CONET`）。〔論文〕[L.6、L.20、L.46、L.74]
- 方法：樹的每個節點是一個 **CN 事件**（一對斷點），邊是事件發生的先後；細胞掛在節點上，從根到掛點的事件決定它的 CN。用 MCMC 同時推樹與 CN 呼叫。〔論文〕[L.25、L.27]

## 方法〔論文〕

- 事件＝同一條染色體上的斷點對 (i, l)；每個事件只發生一次，但事件可以重疊、斷點可以重複使用 → 不是 ISA，是 finite sites。[L.119–120]
- 似然只看「相鄰 bin 讀數差的絕對值」：有斷點的位置差大、沒有的接近 0，兩種分布的參數一起估；細胞掛點積分掉。[L.124–128]
- 刻意不模型化每個事件的 CN 變化量，縮小狀態空間；CN 事後由「經過相同事件組合的 bin」取平均、取整數得到。[L.130、L.152–155、L.163]
- 正則化：樹大小先驗 exp(−k1·|V|·m)（隨細胞數 m 加重，避免細胞越多樹越大）[L.135–136]；短事件較常見的先驗 [L.137]；讀數不一致懲罰（CN 呼叫和原始讀數的 L2 距離，加上「CN 回到基礎倍性」的懲罰）。[L.157–160]

## 結果〔論文〕

- 模擬：樹大小 20／40、細胞 200／1000、兩種雜訊，各 50 組。[L.30–31]
  - 給真斷點時，CONET 的邊 precision 中位數 0.68–0.82、邊 sensitivity 0.62–0.87、事件 precision 0.84–1；SCICoNE 沒給斷點時邊 precision／sensitivity 只有 0.11–0.25。[L.35]
  - 斷點偵測 24 個情境贏 21 個。[L.38]
- SA501X3F（260 顆 DLP）：CN 呼叫 RMSE 0.43，CBS+MergeLevels 0.39 但獨有 CNA 3860 個對 CONET 374 個（後者較不過擬合）。[L.58–65]
- 加入下一代繼代 SA501X4F（共 513 顆），主幹與兩大 subclone 結構維持。[L.71–72]
- 正則化強弱直接決定樹大小，precision 與 sensitivity 互換。[L.92、L.95]

## 限制

- 〔論文〕候選斷點要靠外部工具（HMMCopy、CBS）給，結果受它影響。[L.24、L.110]
- 〔論文〕不做 allele-specific CN（列為未來方向，類似 CHISEL）。[L.100]
- 〔推論〕只管 CN，不管 SNV；真實資料沒有真值。

## 對本研究的意義〔推論〕

- **問題 2（subclonal CN 讓分群多切）**：CONET 的關鍵想法是「CN 事件掛在樹上，bin 的 CN 由它經過的事件組合決定」。換到 haploclone：把每段 subclonal CN 當成掛在 SNV clone 樹某節點上的事件，段內 SNV 的 multiplicity m 就由樹路徑決定，而不是逐個 SNV 自己猜 → 不會因為 m 估錯而多開一群。這正是整數 CN 與小數 CN 輸入都卡住的地方：CN 是「哪些 clone 有」，不是一個數。
- **問題 1／2 的取捨**：CONET 的樹大小先驗與懲罰明確顯示「多切 vs 少切」是一個旋鈕的兩端 [L.92]；這提醒我們不要反覆調門檻（與「不反覆調門檻」的規則一致），應該固定一個有根據的懲罰。
- HG008 的單細胞是 PTA 全基因體，理論上可以跑 CONET 得到細胞層級 CN；但本機只有 VCF，細胞 CRAM 沒下載。

## autoexp 可能方向

1. **問題 2：事件掛樹（oracle 上限）。** 做法：diplosim 開 subclonal CN 的批次，用真值把每段 CN 事件掛到真的 clone 節點，依樹路徑算段內每個 SNV 在各 clone 的 m，再跑預先分群；比較「逐 SNV 估 m」與「事件掛樹給 m」的群數對比例。需要：diplosim 真值 CN 段與 clone 歸屬、haploclone 預先分群。第一步試探：只跑先前多切的那幾棵樹，看 oracle 版本是否不再多切；若 oracle 都救不回，這條路就不用做推論版。
2. **問題 2（推論版）：在預先分群裡加入「CN 段掛點」這個離散變數。** 做法：每段 subclonal CN 的 HP 深度比 → 候選掛點＝各 SNV 群（CCF 應等於該段的細胞比例）；EM 時段內 SNV 的 m 由掛點決定。需要：改 haploclone 預先分群（Python 原型即可）。第一步試探：只處理一段 CN、兩種掛點，在 3 clone 模擬上看選對掛點的比例。

## 相關

- [M36](../M36_scarlet_2020/summary.md) SCARLET：需要拷貝數樹當輸入；CONET 可產生。
- [M04](../M04_pharming_2026/summary.md) Pharming：單細胞 SNV＋CNA 聯合樹，haplotype-specific CN。
- [B05](../B05_medicc2_2022/summary.md) MEDICC2：另一種拷貝數演化模型（CONET 背景提到，沒拿來比）[L.17]。
- [M38](../M38_paction_2022/summary.md) PACTION：把 CN 樹和 SNV 樹整合成一棵。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：bulk 端靠外部給 CN，CN 錯會影響分群。
