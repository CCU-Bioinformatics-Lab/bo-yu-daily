# M24 HATCHet（Zaccaria & Raphael；Nat Commun 2020）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。補充資料沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組看單倍型／allele-specific 拷貝數，對應「subclonal CN 讓分群多切」（問題 2）。

## 一句話

- 真值來源：自製模擬器 MASCoTE（64 位病人、256 份樣本、每份 1–3 個 tumor clone，一半有 WGD）[L.37]；真實資料（前列腺 49 份、胰臟 35 份）沒有真值，只用「是否解釋 SNV／indel 的 VAF」當旁證 [L.71]。輸入：多份 bulk 的 50 kb bin RDR 與 BAF [L.27–29]。單樣本：可跑（single-sample HATCHet），但設計目標是多樣本 [L.39]。程式公開 [L.185]。〔論文〕
- 方法核心：先估 allele-specific 小數拷貝數 F^A、F^B，再分解成 F^A = AU、F^B = BU（A、B 是每個 clone 的整數 CN，U 是 clone 比例）[L.29–31]。

## 方法〔論文〕

- 全基因組、跨樣本一起把 bin 依 RDR／BAF 分群（非參數貝氏），不是沿基因組局部切段 [L.29]。
- 「小數 CN 估不唯一」和「分解成整數 CN × 比例不唯一」是兩個來源；HATCHet 對有／無 WGD 各算一組 F，等分解完才選 [L.29、L.33]。
- 分解的限制：總 CN ≤ c_max；clone 比例 ≥ u_min 或 0；同一段同一 allele 不能在一個 clone 增、另一個 clone 減（θ = 1 或 2）[L.129]。用 coordinate descent，小題目有 ILP [L.133]。
- 模型選擇：在 A、B、U 的座標上，權衡「多加 clone／subclonal CNA」和「WGD」，選最簡單的解 [L.135]。作者批評 purity／ploidy 是複合變數，不適合當選模座標 [L.33]。
- MASCoTE：模擬多個 clone 混合時，每個 clone 的 read 比例要依基因組長度加權 v = uL／ΣuL，作者指出多數舊模擬器忘了這點 [L.149–151]。

## 結果〔論文〕

- 模擬：給真參數時 HATCHet 誤差最低，單樣本版也勝過 Battenberg、TITAN、THetA、cloneHD、Canopy、ReMixT [L.41]；全自動時仍最好，且只有它在「有 WGD／無 WGD」兩邊精確率與召回率都 > 75% [L.43]。
- 前列腺：Battenberg 在 49/49 份都報 subclonal CNA，HATCHet 只在 29/49；另外 20 份 Battenberg 的 subclonal 段在 BAF-RDR 圖上和 clonal 段分不開 [L.51]。Battenberg 每段各自擬合，參數約為 HATCHet 的 6 倍，沒有模型選擇 [L.53]。
- 用 HATCHet 的 CN 計 CCF，Battenberg 判為 subclonal 且無法解釋的突變中約 11%（每人約 200 個）變成 clonal；A22 一群 8p 突變原本被當作多株轉移證據，換成 HATCHet CN 後是 clonal [L.75–77]。
- 作者提到：短讀長下只有 < 0.2% 的突變和異型合子 SNP 在同一條 read 上 [L.85]。

## 限制

- 會漏掉小的或低比例的 CNA [L.85]。〔論文〕
- 不直接建樹 [L.145]；WGD 假設最多一次且為 clonal [L.85]。〔論文〕
- 〔推論〕BAF 不分 HP1／HP2（unphased），所以 mirrored subclonal CNA 看不到（Refphase M26 也這樣說它）。

## 對本研究的意義〔推論〕

- **問題 2：** HATCHet 的主訊息是「subclonal CNA 可以用更多 clone 解釋，也可以用 WGD／clonal CN 解釋，必須在模型選擇時一起權衡」。haploclone 現在把 CN 當固定輸入，再在 SNV 層做群數檢定；subclonal CN 造成的 hVAF 偏移就被當成多一群。換成 HATCHet 的做法，要讓 CN 狀態 × clone 比例和 SNV 群一起被選。
- **問題 2：** 「同一段同一 allele 不能一個 clone 增、另一個減」這類限制，可直接拿來縮小 subclonal CN 的組合。
- **問題 5：** diplosim 每個 SNV 位置各有自己的 CN（`DECISIONS.md` 2026-10-29；沒有 segment），深度 ∝ Σ u_i c_i 已等同 MASCoTE 的長度加權（`src/sequencing.rs`）。但真實的 CNA 是成段的，一段內很多 SNV 一起偏移，最容易長成一個假群；diplosim 目前做不出這種結構。
- 長讀長讓「SNV 和異型合子 SNP 同 read」從 < 0.2% [L.85] 變成大多數，HP 分開的 BAF 與 hVAF 是 HATCHet 沒有的訊號。

## autoexp 可能方向

1. **假群是否集中在少數 CN 狀態（問題 2）**
   - 做法：HATCHet 認為多出來的 subclonal 群其實是 CN 解釋不當。拿 20261208b 多切的結果，看每個多出的群裡，SNV 的真值 CN 狀態與 HP 是否高度集中（例如 > 80% 來自同一種 subclonal CN）。若是，就加「群內 CN 組成熵」當懲罰或合併規則。
   - 需要：`autoexp/20261208b/run_bootcn_*` 的 `clusters_*.tsv` 和 diplosim 真值表。
   - 第一步：一支 Python 腳本，對每個多出的群算 CN 狀態分布。不跑新模擬。
2. **CN 狀態和 SNV 群一起選（問題 2）**
   - 做法：照 HATCHet 的 D-CACF 思路，對 subclonal CN 的 SNV 只列出少數假設（CNA 在哪個群、哪條 HP、增或減），每個假設給出期望 hVAF；EM 時用這些假設的混合，不再讓它們自成一群。用 BIC 或現有 bootstrap LRT 比較「多一群」與「subclonal CN」。
   - 需要：haploclone `precluster` 的 EM（Rust branch `precluster-pairs`）。
   - 第一步：先用真值 CN 狀態算期望 hVAF，看多切的 SNV 是否落在這些期望值上（純計算，不改 Rust）。
3. **diplosim 加成段的 CNA（問題 5）**
   - 做法：照 MASCoTE 依泛癌大小分布產生 CNA [L.151]，讓同一段的 SNV 共用 CN（`DECISIONS.md` 2026-10-29 已記「若有 segment 要改 SNV 放 allele 的方案」）。
   - 第一步：先不改模擬器；把現有每位置 CN 依染色體位置排序、合併相鄰同狀態，量化「假群若是成段的，會有多少 SNV」。

## 相關

- [M25](../M25_chisel_2021/summary.md) CHISEL：同一團隊，把全域分群搬到單細胞並加上 haplotype 定相。
- [M26](../M26_refphase_2023/summary.md) Refphase、[M27](../M27_alpaca_2025/summary.md) ALPACA：都拿 HATCHet（或 HATCHet2）比；ALPACA 用 MASCoTE 模擬。
- [B05](../B05_medicc2_2022/summary.md) MEDICC2：HATCHet 的整數 CN 可接 MEDICC2 建 CN 樹 [L.145]。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：建樹時把 CN 當已知輸入，正是 HATCHet 要改善的上游。
- [M05](../M05_tusv_ext_2022/summary.md) TUSV-ext：同樣是 CN 分解＋建樹的 ILP。
