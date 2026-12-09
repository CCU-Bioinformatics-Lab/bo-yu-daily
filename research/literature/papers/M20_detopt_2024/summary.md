# M20 DETOPT（Wu, Joshi, Robinson, Robbins, Schwartz, Sahinalp, Malikić；bioRxiv 2024）

閱讀日：2026-12-09。**只讀摘要**（bioRxiv 全文在本環境無法自動下載）；方法細節另讀 GitHub README 與 `src/detopt_placements.py`。標記：〔論文〕＝摘要明寫；〔程式〕＝README／原始碼所見；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（只有摘要，在 L.9）。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組關注有拷貝數時的 CCF、multiplicity、突變流失（對應問題 2）。

## 一句話

- 真值來源：模擬（細節未讀）＋一位轉移性乳癌病人的多樣本 exome（無真值）[L.9]。輸入：多樣本 bulk 讀數＋clone 層級 allele-specific CN（HATCHet）＋**一棵已建好的基底樹**（只用 CN 中性 SNV 建）〔程式〕。單樣本：論文定位是多樣本 [L.9]；程式有 `--n_samples`，單樣本可否未知〔推論〕。程式公開（需 Gurobi）〔程式〕。
- 核心：兩階段。先用不受 CNA 影響的 SNV 建樹，再用組合最佳化把「受 CNA 影響的 SNV」放到樹上，同時決定 CN 增減發生在哪條邊，使各樣本預測 VAF 與觀察 VAF 差最小 [L.9]。

## 方法

- 摘要：既有方法要嘛只用 CN 中性位點的 SNV，要嘛逐一列舉 copy-number tree、只能處理少量 SNV；DETOPT 以「VAF 失真最小」放置 CNA 影響的 SNV。〔論文〕[L.9]
- 輸入檔〔程式〕：(1) SNV 檔：每個 SNV×樣本的 var／ref 讀數，以及正常與各腫瘤 CN 狀態（如 `2|1`、`2|0`）和比例；(2) tree 檔：基底樹節點、父節點、節點上的 CN 中性 SNV、各樣本節點頻率。
- 整數規劃（Gurobi）〔程式〕：二元變數選 SNV 發生的節點、各節點每個 allele 的總拷貝數與突變拷貝數；有每個 allele 的「增加／減少／不變」變數，減少可把突變拷貝降到 0（允許突變流失）。
- 目標〔程式〕：每個樣本加總 |預測 VAF − 觀察 VAF| ＋ ρ·|預測平均 CN − 片段平均 CN|，ρ 預設 0.25（README 也叫 ρ，和我們的 beta-binomial ρ 無關）。
- 存在性限制〔程式〕：節點頻率 > 0.03、VAF ≥ 0.05 才算存在，用硬門檻。
- 輸出〔程式〕：每個 SNV 的放置節點、CN 增減事件放在哪個節點、每節點的突變拷貝數表。

## 結果

- 〔論文〕模擬上放置準確度優於現有替代方法；病人資料的樹「生物上合理」，能定位影響臨床重要基因的 CN 增減 [L.9]。具體數字未讀。
- 〔程式〕demo 病人 4355 有 18 份樣本。

## 限制

- 〔推論〕基底樹固定，不回頭修改；CN 中性 SNV 建錯樹，CNA SNV 只能將就放。
- 〔推論〕目標是 VAF 絕對誤差，不是讀數似然；深度差異與過度離散都沒進模型。
- 〔推論〕多樣本靠樣本間 VAF 變化區分放置點；單樣本時多個節點可能給同樣 VAF，放置不唯一。
- 〔程式〕`Chih-Hao-Wu/DETOPT-P` 描述為「加入 phased variants」，但 2026-12-09 比對程式與 DETOPT 相同，沒看到 phase 實作。

## 對本研究的意義〔推論〕

- **問題 2**：和 haploclone 的「CN 1 的 HP 擬合、其他 SNV 依 m 分派」同一思路，但多一步：分派時同時決定 CN 事件在 CN 中性群形成的樹上哪條邊、SNV 在事件前或後。這讓受 CNA 影響的 SNV **不能自己開新群**，直接擋住多切。
- HP 的優勢：DETOPT 的 CN 狀態 `A|B` 不分親源〔程式〕；我們知道 CN 改變發生在哪條 HP，候選放置數更少，單樣本的歧義可能因此變小。
- **問題 4**：把 CN 事件與 SNV 一起放上樹，多了「CN 事件必須在某條邊」的限制，可能縮小 sum rule 相容集合。

## autoexp 可能方向

1. **（問題 2）CNA SNV「只放置、不開群」。** 做法：先用 CN 1 的 HP SNV 定群與樹；其餘 SNV 對每個（群／節點 × CN 事件前後 × 是否流失）算 hVAF 似然，取最大，不參與群數 LRT。需要：haploclone 分群輸出、diplosim 片段 CN 與真值。第一步：用真值樹當基底樹，量 CNA SNV 的放置正確率，對比目前依 m 分派的正確率。
2. **（問題 2／4）CN 事件定位到樹的邊。** 做法：每個 subclonal CN 片段列出「事件在哪個群之後」的候選，用該片段所有 SNV 的 hVAF 共同評分；被排除的樹形從相容集合拿掉。第一步：在 3–5 clone 模擬上數，事件定位後相容集合縮小多少棵。
3. **（問題 2）DETOPT 當比較基準。** 做法：把 diplosim 輸出轉成 DETOPT 的 SNV 檔與 tree 檔跑一次。需要：Gurobi 授權（學術免費）。第一步：先確認單樣本（`-h 1`）能否執行。

## 相關

- [M19](../M19_decifer_2021/summary.md) DeCiFer：也處理 CNA 下的 multiplicity 與流失，但是邊選基因型邊分群，不需基底樹。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：一次建樹＋分群；DETOPT 是先樹後放。
- [M12](../M12_orchard_2024/summary.md) Orchard：同樣要求 CNA 突變給可靠 ω，否則剔除。
- [M10](../M10_sapling_2024/summary.md) Sapling、[T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：單樣本樹形不唯一（問題 4）。
