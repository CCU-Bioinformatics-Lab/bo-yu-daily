# M43 SU2C-SARC032 個人化 ctDNA（Subramanian et al.；J Clin Oncol 2026）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Data Supplement 沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。**和本研究關聯弱**：這是臨床試驗的 ctDNA 預後分析，不重建演化樹。

## 一句話

- 真值來源：無；臨床結局（DFS、OS）當終點。輸入：106 位軟組織肉瘤病人、313 份血漿；依每人腫瘤 WES 設計個人化 panel，中位追 46 個 SNV（2–2,372）[L.7、L.30]。腫瘤為單一 bulk WES；clone 用 PyClone-VI 分群 [L.25]。沒有公開程式。〔論文〕

## 重點〔論文〕

- 治療前 85% 偵測到 ctDNA，中位 AF 0.13% [L.33]；ctDNA 量在各時間點都獨立預測 DFS（治療前 HR 1.74，多變量）[L.35]。
- 用各 clone 的 SNV 在血漿追 clone：多數病人腫瘤有多個 clone，血漿也多偵測到多個；血漿偵測到的 clone 在腫瘤中比例較高；術後 3 個月仍有多個 clone 者 DFS 較差 [L.44]。

## 對本研究的意義〔推論〕

- 只有一點間接關係：單一 bulk 樣本的 PyClone-VI 分群直接拿來當臨床 clone 定義 [L.25]，沒有驗證分群正確性。若單樣本少切（問題 1），「偵測到幾個 clone」這種臨床指標也會跟著偏低。
- 對問題 1–5 沒有可借的方法或資料。

## autoexp 可能方向

- 無。關聯太弱，不建議投入。

## 相關

- [M29](../M29_pyclone_vi_2020/summary.md) PyClone-VI：本篇的分群工具。
- [A01](../A01_ovarian_cfDNA_2025/summary.md)：另一篇 cfDNA 研究。
