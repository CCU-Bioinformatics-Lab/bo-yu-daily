# M41 THEMIS（Liu et al.；Scientific Reports 2017）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（一段一行）。Supplementary Notes 1–4（模擬設定、單細胞分類器、多切片樹列舉）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：以 3 個三陰性乳癌切片的位點為底做模擬（和前身 TITAN 比）[L.44]；另用同一淋巴結 79 個單細胞驗證 bulk 推得的 2 個腫瘤 clone [L.46–47]。輸入：germline 異合子位點與體細胞 SNV 的 allelic ratio＋腫瘤／正常深度 log ratio [L.41、L.64]。**單樣本可跑**，也能聯合多切片 [L.41]。程式公開（GMTK）[L.61]。〔論文〕
- 方法：沿基因組的動態圖模型（兩條隱馬可夫鏈：每個位點的 CN 基因型、該事件屬於哪個 clone），SNV 與 CNA 一起推 clone 數、各 clone 基因型與比例 [L.41、L.73]。〔論文〕

## 方法〔論文〕

- 觀測：allelic ratio 與 log ratio 都當高斯；平均值由基因型、clone、clone 比例決定，**變異數用 EM 從資料估，germline 位點與體細胞位點各估一個** [L.76、L.80]。
- clone 比例只取 20 個離散值（0.05 間隔）[L.78]；基因型最多 5 copies [L.77]。
- 假設：兩事件比例相同 ⇔ 同一 clone；每個位置只有一個 CNA 事件、只屬一個 clone。作者承認兩個 clone 比例相同時第一條不成立 [L.66–67]。
- 轉移機率隨相鄰位點距離變化，從資料估 [L.74、L.80]。
- clone 數：看圖、BIC、或以染色體做三折交叉驗證；模擬 2、3 clone 與一個真實切片三種方法都對 [L.85–87]。作者提醒 clone 比例相近或深度低時看圖不準 [L.88]。
- 多切片：先各自分析，再列舉候選樹、選最大概似 [L.90]。

## 結果〔論文〕

- 模擬：比 TITAN 的錯誤率平均少 13.3%（基因型與 clonal／subclonal 判定都顯著較好）[L.44]。
- 單細胞：79 個細胞分成 2 normal、57 parent、20 child；比值 2.85 對 THEMIS 推的 1.14 不一致，作者歸因於事件太少、且單細胞是另一份同時取的樣本 [L.47]。
- ITOMIC 病人 3 個切片：推得 A → B → (C, D) 的樹，對應治療階段 [L.52]。

## 限制

- 〔論文〕WES 通常 3–5 萬個 germline 異合子位點，深度 > 約 100× 才準 [L.68]；審稿人指出會過度切段 [L.57]。
- 〔推論〕單細胞驗證只有 2 個 clone，比例對不上；模擬只比前身 TITAN。clone 數最多測到 3。

## 對本研究的意義〔推論〕

- **問題 3（ρ 要外部給）：** THEMIS 對 germline 異合子位點與體細胞位點**分開從資料估變異數** [L.80]。long read 有一個更乾淨的內部校準：1+1 區的 germline 異合子 SNP，HP1／HP2 讀數比例的期望值固定 0.5，和 clone 結構無關；它的離散程度可直接估「深度抽樣」那一部分的 ρ。體細胞 SNV 可能有額外離散（比對、呼叫偏差），所以要像 THEMIS 一樣分開看。
- **問題 2（subclonal CN）：** 「每個 CNA 指派到一個 clone，比例取自 clone 比例」[L.73] 等於把 subclonal CN 的比例綁到 SNV 群的 CCF。haploclone 可以用 HP 深度比在區段層級估 CN 比例，再對到預先分群的群 CCF；做法和 M27 ALPACA 方向重疊。
- **問題 1：** 0.05 的比例格點 [L.78] 和「CCF 差 < 0.05 分不開」是同一個解析度；這篇沒有更好的辦法。

## autoexp 可能方向

1. **用 germline 異合子 SNP 估 ρ（問題 3）**
   - 做法：在 1+1 區取 germline 異合子 SNP，用 HP1 讀數數／總 HP 讀數擬合 beta-binomial ρ；把估到的 ρ 給 haploclone，和目前外部給的 ρ 比。
   - 需要：HG008、HCC1395 的 HP 標記 BAM 與 germline VCF、CN 區段（見 `docs/index.md`）。
   - 第一步：只在 HG008 算一次 ρ，對照之前手給、效果最好的 ρ。差在 1.5 倍內就採用；差很多就表示體細胞位點另有離散，記下後停。
2. **區段層級的 HP 深度比估 subclonal CN 比例（問題 2）**
   - 做法：在 diplosim 的 subclonal CNA 區段，把整段的 HP1／HP2 深度合併，估該 CNA 的 clone 比例，再對到最接近的群 CCF。
   - 第一步：40× 下，看不同長度（SNP 數）的區段估出的比例誤差是否 < 0.05；做不到就不往下。

## 相關

- [M24](../M24_hatchet_2020/summary.md) HATCHet、[M25](../M25_chisel_2021/summary.md) CHISEL：同樣用 BAF＋深度推 clone CN。
- [M27](../M27_alpaca_2025/summary.md) ALPACA：在樹上推 clone CN（問題 2 的另一條路）。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：CN 當已知輸入，與 THEMIS「邊推 CN 邊推 clone」相反。
