# M14 CALDER（Myers, Satas, Raphael；Cell Systems 2019）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Method S1（ILP、列舉演算法、證明）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（El-Kebir 2018 的 agent-based 分支過程改成縱向取樣）；真實資料是 CLL 病人，沒有真值樹。輸入：多個**按時間排序**的 bulk 樣本 VAF（由讀數算信賴區間），突變先分群。單樣本：不適用（核心是時間順序約束）。程式公開（`raphael-group/calder`）。〔論文〕[L.24, L.104–105, L.117]
- 方法：把「F = UB」分解加上縱向約束（clone 滅絕後不再出現、親子出現時間要連續），用 MILP 求解，並要 U 盡量稀疏。〔論文〕[L.43, L.50–51, L.85]

## 方法〔論文〕

- VAFFP：給頻率矩陣 F，找 perfect phylogeny 矩陣 B 與 clone 比例 U 使 F = UB；樹可行的充要條件是每個樣本都滿足 sum condition（父頻率 ≥ 子頻率和），且 U 由 F 與樹唯一決定 [L.38, L.76–78]。
- 縱向版 LVAFFP 再加兩條：permanent extinction（clone 比例變 0 後不再回來）、lineage continuity（子 clone 出現時間 ≤ 父滅絕時間）[L.81, L.85]。
- 帶不確定性的 LVAFFP-U：每個 f 給信賴區間（Beta 後驗＋Bonferroni，90% 家族信心），**最小化 ‖U‖₀**，且 U 的非零值必須 ≥ h（文中 h = 0.01）[L.47, L.50, L.109]。理由：否則幾乎總能找到「所有 clone 在所有時間都存在但比例極小」的平凡解 [L.47, L.89]。
- 列舉：在 ancestry graph 上改 Gabow–Myers 演算法，只加入滿足 SC／PEC／LCC 的邊 [L.91–92]。
- Absence-aware 分群：先用 binomial（缺席，誤差 10⁻⁴）vs beta-binomial（存在，f ~ Uniform）算每個突變在每個樣本「存在」的後驗，> 0.95 判存在；按存在樣式分組後各自跑 PyClone [L.95–98]。
- 下限 f⁻ > 0.5 的突變視為 CN 異常直接丟掉；只分析二倍體區 [L.65, L.109]。

## 結果〔論文〕

- 無誤差模擬：在 L < S 的 423,328 組裡，縱向約束平均把解數降到 0.7 倍，最少到 0.07 倍 [L.53]。
- 178 個模擬腫瘤（2–5 個時間點、65–234 個突變、200×）：tree error 中位 CALDER 0.269、PhyloWGS 0.297、CITUP 0.552 [L.55–56, L.105]。PhyloWGS 178/178、CITUP 170/178 給出「平凡縱向解」[L.56]。
- Absence-aware 分群比直接 PyClone 的 tree error 顯著低（p < 2.9×10⁻²³）[L.99]。
- CLL003：CALDER 樹含 15/17 個突變；AncesTree 只用 5/17，且有 clone 只靠 45,586 reads 中 42 條（0.09%）支持，在 Illumina 錯誤率內 [L.61–62]。

## 限制

- 作者：分群在建樹前做；只用二倍體區 SNV，忽略 CNA；未處理不完整取樣 [L.65]。〔論文〕
- 作者：不確定性用信賴區間，不是讀數生成模型 [L.48]。〔論文〕
- 〔推論〕單樣本時縱向約束全部失效，只剩 sum condition＋‖U‖₀＋門檻 h。

## 對本研究的意義〔推論〕

- 問題 2：「‖U‖₀ 最小＋非零比例 ≥ h」是對抗多切的直接工具——subclonal CN 造成的假群，放進樹裡常只能當一個 usage 很小的節點。
- 問題 4：單樣本下 CALDER 退化成 AncesTree 式列舉；它的 ancestry graph＋Gabow–Myers 列舉法可精確計算「相容集合大小」，配信賴區間即是帶雜訊的相容集合。
- 問題 1：absence-aware 分群的精神（先按「存在樣式」分層再分群）在單樣本沒用；但 HP 是另一種樣式（HP1／HP2、CN 狀態），haploclone 依 CN 分派已有類似做法。

## autoexp 可能方向

1. **用 usage 門檻壓多切（問題 2）**
   - 做法：分群後建樹時，若某群在最佳樹上的 usage（自身頻率減子群和）< h，就併回父群或兄弟群；h 由深度與群內 SNV 數的信賴區間寬度決定，不手調。
   - 需要：haploclone 的分群與 MAP 樹輸出；含 subclonal CNA 的 diplosim 資料。
   - 第一步：在已知多切的 run 裡，列出多出來的群在真值樹上與推論樹上的 usage，看是否都偏小。
2. **信賴區間版相容集合列舉（問題 4）**
   - 做法：照 CALDER STAR Methods，用每群 hVAF 的 Beta 區間建 ancestry graph，Gabow–Myers 列舉滿足 sum condition 的樹，得到「資料允許的樹集合」，再看共現證據能刪掉幾棵。
   - 需要：群層級的讀數合計；列舉器（CALDER 有，或自寫 ~100 行）。
   - 第一步：40 棵真值樹用真值群、模擬讀數，計算區間版相容集合大小分布，與無誤差版比較。

## 相關

- [M09](../M09_spruce_2016/summary.md) SPRUCE：同組，ancestry graph 列舉與 sum condition 的前身。
- [M13](../M13_pairtree_2022/summary.md) Pairtree、[M15](../M15_fastbe_2024/summary.md) fastBE、[M12](../M12_orchard_2024/summary.md) Orchard：都拿 CALDER 當比較對象，指出它群數多時常失敗。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：非唯一解。
