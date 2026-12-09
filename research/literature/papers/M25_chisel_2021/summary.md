# M25 CHISEL（Zaccaria & Raphael；Nat Biotechnol 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（PMC 作者稿）。補充資料沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組看單倍型／allele-specific 拷貝數，對應「subclonal CN 讓分群多切」（問題 2）與模擬器真實性（問題 5）。

## 一句話

- 真值來源：沒有模擬真值；2 位乳癌病人、10 份 10x 單細胞 DNA（每份約 2,000 個細胞、每細胞 0.01–0.05×），用 SNV 與空間分布當旁證 [L.5、L.31]。輸入：單細胞低深度 DNA 讀數＋參考面板定相的 SNP [L.25]。不是 bulk；單一切片也能跑 [L.33]。程式公開 [L.163]。〔論文〕
- 方法核心：把很多細胞的微弱 BAF 合起來算 allele-specific CN，再用「最少 CNA 事件」把每段的 minor allele 定到 haplotype A 或 B，得到 haplotype-specific CN [L.27]。

## 方法〔論文〕

- 5 Mb bin 算 RDR；BAF 先用參考面板把 SNP 定相成 50 kb 小塊，再跨細胞把小塊定相到同一條 allele [L.25]。
- 全基因組、全細胞一起把 RDR／BAF 分成少數 CN 狀態（延伸 HATCHet 的全域分群）；用最大的平衡（BAF ≈ 0.5）群加模型選擇決定 ploidy [L.25]。
- 單一樣本無法決定每段 minor allele 在哪條 haplotype [L.111]；CHISEL 用 interval event 模型，以動態規劃找讓相鄰 bin 間 CN 變化總數最少的定相 [L.113–115]。
- clone：以「haplotype-specific CN 不同的基因組比例」為距離做階層分群，設最少細胞數；可抓到 10–20 個細胞的 clone [L.121]。

## 結果〔論文〕

- 病人 S0 每切片 5–6 個 clone，S1 2–3 個，占 70–93% 細胞 [L.33]。
- 第 2 號染色體 total CN 都是 4，但 {3,1} 與 {2,2} 把 clone III、IV 分開；只看 total CN 會併成一個 [L.35]。
- 最常見的 allele-specific CNA 是 copy-neutral LOH {2,0}，total CN 看不見；多數是 clonal [L.37]。
- Mirrored-subclonal CNA：同一段，168 個細胞是 (1,2)、812 個是 (2,1) [L.41]。CNLOH 與 16p 增加推在 WGD 前，1 號兩個 CNA 在 WGD 後 [L.45]。
- 合併 10,202 個細胞：8 個 tumor clone [L.49]；比起 total CN 樹，多約 40% SNV 和樹一致（3,994 對 2,858），14/14 分支有顯著 SNV 支持，total CN 樹只有 3/11 [L.53]。
- **只用某分支細胞的 read 算 VAF（restricted VAF）：** 2 號染色體 WGD 前的 clonal SNV 在被刪的 haplotype 上約 0.33，在另一條約 0.67，兩分支相反，直接支持兩條 haplotype 各被刪一次 [L.55]。
- 左右兩支細胞數相近（1,952 對 2,133），SNV 數卻差很多（594 對 1,632）[L.57]。

## 限制

- 低深度只能看大 CNA；BAF 估計可再用跨多個 SNP 的 read 改進 [L.69]。〔論文〕
- 同一個 CHISEL clone 內細胞帶不同 SNV，SNV 顯示更多異質性 [L.71]。〔論文〕
- 〔推論〕定相靠「事件最少」的假設；它本身不建完整 CN 樹。

## 對本研究的意義〔推論〕

- **問題 2：** CHISEL 的「restricted VAF 依 haplotype 分成 0.33／0.67」[L.55] 和 haploclone 的 hVAF 是同一個想法：只要知道 SNV 在哪條 HP、該 HP 在各 clone 的 CN，期望值就確定。long read 直接給 HP，不需要 CHISEL 的最少事件定相 [L.111–115]。
- **問題 2：** {3,1} 對 {2,2} 這種 total CN 相同、HP CN 不同的情況 [L.35]，表示 CN 輸入若只給 total 或 unphased major/minor，hVAF 期望值會錯，可能就是多切的來源之一。
- **問題 5：** CNLOH 最常見、mirrored-subclonal CNA 存在 [L.37、L.41]；diplosim 有 `cnloh_A/B` 與 `mirrored()`（`src/evolution.rs`），但沒有「兄弟 clone 在同一位置各打一條 HP」的設定。注意這是短讀單細胞資料，依記憶規則只能當機制，不能當參數範圍。
- 「細胞數相近但 SNV 數差近 3 倍」[L.57] 是 clone 大小和 SNV 數脫鉤的實例，和問題 1「SNV 少的 clone 被併掉」有關。

## autoexp 可能方向

1. **用 HP 分開的深度估 subclonal CN 比例（問題 2）**
   - 做法：bulk long read 每個位置有 HP1、HP2 深度；HP1 深度 ∝ Σ u_i a_i、HP2 ∝ Σ u_i b_i。這等於 CHISEL 的 haplotype-specific BAF，不需定相。用它估每個位置（或每段）的小數 HP CN，取代整數 CN 輸入，再算期望 hVAF。
   - 需要：diplosim 輸出的 `HP1_REF+HP1_ALT`、`HP2_REF+HP2_ALT` 與真值 `CN_A`、`CN_B`、`CN_PREVALENCE`。
   - 第一步：在現有含 CNA 的模擬上，算每位置 HP 深度比和真值小數 HP CN 的相關；深度 40 下單點雜訊多大，需要幾個 SNV 平均才夠（決定要不要先做方向 3 的成段 CNA）。
2. **diplosim 加 mirrored subclonal CNA 的情境（問題 5，也測問題 4）**
   - 做法：兩個兄弟 clone 在同一段各丟一條不同 HP。這種事件讓同一 SNV 在兩支的 hVAF 相反 [L.55]，是 HP 才看得到的分支證據。
   - 需要：diplosim `Event::mirrored()` 已有，但每個位置最多一個 CNA、第二個只限 truncal（`DECISIONS.md` 2026-10-31），所以目前做不出 mirrored；要加「同位置、兄弟 clone 各一個 CNA」的選項（12-09 起非 CONIPHER 參數可加）。
   - 第一步：不改程式，先用公式算深度 40、兩兄弟 CCF 各 0.3 時，mirrored 位置的 hVAF 和單一事件位置差多少、要幾個 SNV 才分得開；差太小就不加。

## 相關

- [M24](../M24_hatchet_2020/summary.md) HATCHet：CHISEL 的全域分群來自這裡。
- [B05](../B05_medicc2_2022/summary.md) MEDICC2：haplotype-specific CN 樹、mirrored subclonal allelic imbalance。
- [M26](../M26_refphase_2023/summary.md) Refphase：bulk 多樣本版的 haplotype 定相，引用 CHISEL。
- [A01](../A01_ovarian_cfDNA_2025/summary.md)、[A02](../A02_sprinter_2025/summary.md)：單細胞 DNA 的 allele-specific CN 應用。
