# M42 Lineage-Based Subclonal Reconstruction of Cancer Samples（Sundermann；Bielefeld 博士論文 2019）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號（pdftotext 轉檔，數式與圖會碎成多行）。只細讀摘要、2.3、3.5、4.1／4.3、5.1–5.2、6.2–6.3、第 7 章；MILP 細節與第 5 章效能實驗沒細讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。作者是 SubMARine（M17）第一作者，指導教授含 Quaid Morris [L.30–33]；第 4 章的模糊性處理後來發展成 SubMARine〔推論〕。

## 一句話

- 真值來源：自寫模擬 300 組（2／4／6 個 lineage）[L.7947–7950]；真實資料為乳癌 PD4120a，對照 Nik-Zainal 半人工分群（不是真值）[L.8501–8520]。輸入：SSM 讀數＋各區段的平均 allele-specific CN，**lineage 數要給定**。**實作只吃單一樣本** [L.5982–5984]。程式公開（Python＋CPLEX）[L.5980、L.5995–5996]。〔論文〕
- 方法：第一個同時用 SSM 與 CNA 的「lineage-based」重建：把 CNA 當成某 lineage 上的拷貝數**變化**（±1，指定在 allele A 或 B），用 MILP 求解 [L.102–118]。〔論文〕

## 方法〔論文〕

- lineage 與 population 的差別：lineage 是同一祖先細胞的所有後代；突變只指派到它發生的 lineage [L.88–101]。
- CNA 以相對變化指派給 lineage，並標明在哪條 allele；SSM 也指派 lineage 與 phase（A、B 或 unphased）；SSM 只有在同段、同 allele、後代 lineage 有 CN 變化時才受影響 [L.2676–2680、L.3763]。
- 祖先關係分「有／沒有／模糊」三態，只有資料看得出來時才定 [L.102–110]。用 sum rule、crossing rule、lineage precedence 推可定的關係 [L.1578–1600]。作者明寫：**單一樣本時，線性樹永遠符合 sum rule** [L.1587–1592]。
- lineage 數：對多個 K 各跑一次，用兩段式最小描述長度（MDL）選；描述長度包含 SSM 的 lineage、phase 等編碼 [L.3701–3770]。
- 模擬：給定 lineage 比例與祖先關係，CNA 從 6 種型態抽，SSM 指派到 allele 與 lineage（可依 lineage 比例加權）[L.5998–6060]。

## 結果〔論文〕

- lineage 數：真值 2 全對、4 幾乎全對；**真值 6 時 93% 低估為 4 或 5** [L.8068–8071]。PhyloWGS 高估 4、低估 6；Canopy 大幅高估 [L.8071–8076]。
- 作者推測低估原因：MDL 的模型描述長度太大，建議不編碼 SSM 指派 [L.8443–8450]。
- 乳癌：PhyloWGS（所有取樣平均）SMC-Het 2B 0.94，Onctopus 0.77；只看高信心突變時兩者相當 [L.8566–8570]。

## 限制

- 〔論文〕模擬直接產生輸入數值，不是從讀數呼叫；PhyloWGS 拿到真值 CN，比較不完全公平 [L.8638–8643]。
- 〔推論〕MILP 慢（每資料集跑數小時，需 50 GB 記憶體）；最多測到 6 個 lineage；沒有多樣本實作。

## 對本研究的意義〔推論〕

- **問題 1（5 clone 少切）：** 這裡也是「lineage 多時被低估」，而且作者把原因指向**選群數的懲罰太重**，不是資料分不開 [L.8443]。haploclone 的 bootstrap LRT 少切，也應先分清楚是「選群數太保守」還是「CCF 差太小、資料本來就分不開」。
- **問題 4（相容集合大）：** 「有／沒有／模糊」三態與「單樣本線性樹永遠合法」[L.1590] 說明單樣本下大量關係本來就該標成模糊。報告時把成對關係分三態，比挑一棵樹誠實；HP 共現能把部分「模糊」變成「有」或「沒有」，這就是 HP 的增益可量化的地方。
- **問題 2：** SSM 帶 phase、CNA 指定 allele、只有同 allele 的後代 CN 變化才影響 SSM——這套規則在 long read 下 phase 已知（HP），可以直接用，不必推。M17 SubMARine extended 版是同一套規則。

## autoexp 可能方向

1. **分辨 5 clone 少切是「選群數太保守」還是「分不開」（問題 1）**
   - 做法：對群數 ≠ 5 的 34 棵樹，固定 K = 5 跑 EM，比較 K = 5 與選中 K 的對數概似差，和 bootstrap LRT 的臨界值比。
   - 需要：haploclone 預先分群（固定 K 的選項）、40 棵 5 clone 樹。
   - 第一步：只看 K = 5 的解是否真的把被併的 clone 分開（對真值）。分開了但 LRT 不收 → 選群數問題，再試已發表的準則（BIC／MDL）一次定案；分不開 → 資料極限，停止調方法。
2. **成對關係三態報告＋HP 增益（問題 4）**
   - 做法：在 sum rule 相容集合上，把每對群標成「一定是祖先／一定不是／模糊」；再加 `--pair-pool` 共現，算模糊對數減少多少。
   - 第一步：真值群、40 棵樹，算「只用 sum rule」的模糊比例；接近 0 就不需要 HP，太高才值得做第二步。

## 相關

- [M17](../M17_submarine_2021/summary.md) SubMARine：同作者，第 4 章模糊性規則的期刊版。
- [M13](../M13_pairtree_2022/summary.md) Pairtree：同實驗室（Morris）。
- [M07](../M07_smchet_benchmark_2024/summary.md) SMC-Het：評分指標 1C／2B／3B 的來源。
- [M01](../M01_phyclone_2025/summary.md) PhyClone。
