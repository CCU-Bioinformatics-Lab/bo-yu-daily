# M13 Pairtree（Wintersinger … Morris；Blood Cancer Discov 2022＋STAR Protocols 2022）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（Part A 期刊版 L.3–136，Part B STAR Protocols L.137 起）。Supplementary Information 沒讀（Pairs Tensor 數學在那裡）；bioRxiv 預印本沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（Pearsim）＋14 例 B-ALL 專家手工樹（不是真值）。輸入：每個突變各樣本的 alt／total 讀數＋`var_read_prob`（CN 校正，二倍體 0.5），突變群由使用者給或用 `clustervars`。單樣本：可跑，但設計與評估重點是多樣本（最多 100 份）。程式公開（`morrislab/pairtree`）。〔論文〕[L.12, L.27, L.85, L.169]
- 方法：先算每對群的三類關係機率（Pairs Tensor），再用它當 MCMC 提議分布在樹空間取樣。〔論文〕[L.31, L.73]

## 方法〔論文〕

- 每對群 A、B 只有三種關係：A 是 B 祖先、B 是 A 祖先、分支（沒有細胞同時帶兩者）[L.67–70]。每種關係限制兩群頻率的可行範圍；用「先驗（關係約束）×讀數似然」算後驗，得到三類關係機率 [L.71]。
- MCMC：挑「目前位置和 Pairs Tensor 最不一致」的群去搬，新父節點也按 Pairs Tensor 選 [L.73]。樹分數用 MAP 頻率的 binomial 似然（含 CN 校正）[L.74]。
- 先驗只要求根頻率 1、每群頻率 ≥ 子群和（sum rule）[L.74]。
- 評估指標：VAF reconstruction loss（相對真值頻率的每突變對數似然差，負值＝比真值更貼資料）[L.77]；relationship error（方法輸出的樹集合 vs. **所有與真值頻率相容的樹**列舉出的 Pairs Tensor，算 JSD）[L.78]。
- 分群：可每個突變一群（建議 ≤ 30 個突變時）或用 `clustervars`；分群錯（不同頻率的突變併在一起）時建樹必錯 [L.32, L.207, L.222]。
- 前處理：`fix_bad_var_read_prob` 抓沒叫到的 LOH，`removegarbage` 用成對關係剔除違反 ISA／技術雜訊的突變 [L.47, L.199–200]；ISA 違反 > 20% 時不適用 [L.222]。

## 結果〔論文〕

- 576 組模擬，3／10／30／100 個 subclone，樣本 1–100 份 [L.35, L.81]。≤ 30 群時 Pairtree 全部成功且 VAF loss 中位數為負；唯一例外是**3 群、單樣本**有兩組 CALDER 稍好（≤ 0.002 bits）[L.34]。
- 樣本數多於群數時 relationship error 幾乎 0，此時只有一棵樹相容 [L.34]。30／100 群的模擬沒放 1 或 3 份樣本，因為太多小頻率群會讓排列幾乎等價 [L.82]。
- 作者明寫：單一樣本在一般 WGS 深度通常最多分出 3 個 subclone [L.23, L.81]。
- B-ALL 14 例（13–90 份樣本、5–26 群、深度中位 212）：12/14 和專家持平或略好，2 例明顯更好（−0.32、−1.42 bits）[L.49, L.51]。
- 100 群時，只用 Pairs Tensor 的關係誤差反而比完整 Pairtree 低 [L.41, L.60]。
- 共識圖：邊權＝該父子關係的後驗邊際機率；B-ALL 一例從 1 份到 90 份樣本，父節點不確定度逐步消失 [L.54–55]。

## 限制

- 作者：多棵樹都相容時，Pairtree 只能指出資料約束得到的部分，不一定給出唯一最佳樹 [L.223]。〔論文〕
- 〔推論〕單樣本、3 群以上幾乎沒測；Pairs Tensor 在單樣本只靠頻率大小，A 頻率 > B 時「A 祖先」和「分支」常分不開——這正是本研究用 HP 共現要補的資訊。

## 對本研究的意義〔推論〕

- 問題 4：Pairs Tensor＝「每對群三類關係的後驗」，正好是相容集合的低維摘要；relationship error 的真值是「列舉所有和真值頻率相容的樹」，與 12-08 改用的相容集合計分同一思路，可直接借用 JSD 指標。
- 問題 4：haploclone 的 `--pair-pool` 共現證據可當作 Pairs Tensor 的額外似然項；單樣本下頻率只能排除「頻率小者是祖先」，共現能區分祖先與分支。
- 問題 1：VAF reconstruction loss 為負時表示方法的樹比真值更貼資料，可用來分辨「少切是資料本身分不出」還是「方法搜尋錯」。

## autoexp 可能方向

1. **共現＋頻率的成對關係後驗（問題 4）**
   - 做法：對每對群，用單樣本 hVAF 算 Pairtree 式三類關係後驗，再乘上 read 共現（11/10/01/00）似然；輸出共識圖，與真值相容集合比 JSD。
   - 需要：40 棵 diplosim 樹、haploclone pair-pool 計數、Pairtree 公開程式（關係後驗在其 pairwise 模組〔推論〕，需確認）。
   - 第一步：只用頻率（不加共現）算 40 棵樹每對真群的三類後驗，統計「祖先 vs 分支」機率接近 0.5 的比例，作為共現能補多少的上限。
2. **用 VAF loss 判斷少切是否可識別（問題 1）**
   - 做法：在同一份資料上比較 haploclone 4 群樹與真值 5 群樹的似然（按 Pairtree VAF loss 定義）；loss ≤ 0 表示資料無法支持多切一群。
   - 需要：haploclone MAP 樹的群頻率、真值頻率。
   - 第一步：對 40 棵中群數 ≠ 5 的 34 棵算 loss 分布。
3. **用成對關係剔除可疑 SNV 後再分群（問題 2）**
   - 做法：仿 `removegarbage`，把和多數 SNV 關係矛盾的 SNV 標為可疑，看是否集中在 subclonal CNA 區段。
   - 第一步：在含 subclonal CNA 的 diplosim 資料跑 Pairtree `removegarbage`，比對被剔除者與 CNA 區段的重疊率。〔推論〕單樣本下成對證據弱，可能抓不到。

## 相關

- [M12](../M12_orchard_2024/summary.md) Orchard：同實驗室後續，beam search 取代 MCMC。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：本研究 haploclone 的基礎。
- [M10](../M10_sapling_2024/summary.md) Sapling、[M15](../M15_fastbe_2024/summary.md) fastBE：都拿 Pairtree 比。
- [M17](../M17_submarine_2021/summary.md) SubMARine：同實驗室，用部分樹摘要相容集合。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：多棵等價樹的理論。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)：單樣本低估 subclone 數，與 [L.23] 一致。
