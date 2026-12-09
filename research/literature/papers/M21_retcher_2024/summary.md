# M21 RETCHER（Wang, Fang, Wang, Kong, Liang, Tao；Briefings in Bioinformatics 2024）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。補充資料（模擬生成細節、Supp. Fig. 1–4）沒讀；公式本體在轉檔時遺失，只讀文字描述。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組關注有拷貝數時的 CCF、multiplicity、突變流失（對應問題 2）。

## 一句話

- 真值來源：模擬（3／6／9 樣本 × 5／7／9 clone，每組 20 組，200×、purity 0.9、CNV 比例 0.2、每樣本 200 SNV）[L.46]＋5 種癌別 13 人 40 樣本（無真值，用輪廓係數比）[L.55]。輸入：SNV 的 VAF、purity、整數局部 CN。單樣本：文中說可處理「一個或多個」樣本 [L.73]，但模擬與實例都 ≥ 2 樣本。程式公開（R，Apache-2.0）[L.86]。
- 核心：用「離 m=1 的鄰近 SNV 的 CCF 最近」來選 multiplicity，再用 SciClone 的 beta 混合對 CCF 分群，加一連串後處理合併／刪群，最後用 sum condition 貪婪建樹。〔論文〕[L.13]

## 方法〔論文〕

- multiplicity：舊法把 CCF 四捨五入成 m，無法區分 CN-LOH 的 m=1／2，且 CCF ≤ 1.5 時永遠給 m=1 [L.18]。RETCHER 先算所有 m 必為 1（CN 1+1 或 CN 1）的 SNV 的 CCF，對其他 SNV 逐一試 m=1…major CN，選和最近 n 個 m=1 SNV 的 CCF 歐氏距離最小者 [L.19–20]。
- 分群：先濾掉 CCF 明顯超範圍的 SNV，用 SciClone beta 混合對 CCF 分群；刪群內 outlier 與 SNV 太少的群；bootstrap 算各群 95% 信賴區間，在所有樣本都不顯著差異的群合併；某樣本中 subclonal 群 CCF 高於 clonal 群就併入 clonal [L.22]。
- 建樹：依各樣本 CCF 大小建祖先鄰接矩陣，交叉（一樣本 i>j、另一樣本 j>i）就排除父子關係 [L.25]；從根依 CCF 排序貪婪加子節點，直到違反 sum condition，容忍 ε 預設為父群 CCF 的 5% [L.25–26]。
- 也可列舉所有符合 sum condition 的生成樹，依「邊在所有樹中出現頻率總和」排序；若建不出樹，就刪 SNV 最少的群重試 [L.27]。
- 另有樣本樹（樣本為葉）[L.30–31]，和我們單樣本無關。

## 結果〔論文〕

- multiplicity：CNV 比例 20% 時兩法無差；60% 時距離法約高 10% 準確度；距離法各情境都 > 80% [L.35]。
- 和 SciClone、PyClone、CITUP、ClonEvol、LICHeE、PICTograph 比，RETCHER 分群與建樹都最好、隨樣本數與 clone 數波動最小；PICTograph 嚴重多切 [L.36]。
- 注意：「分群正確」定義為推得群數／真群數的比，建樹正確為正確邊／總邊 [L.46]——只比群數，不看 SNV 是否分對。
- 真實資料：PyClone 在類器官樣本推出 440、50、25 群，RETCHER 為 3、2、3 [L.68–70]；RETCHER 13 人都建得出樹，LICHeE 10 人、ClonEvol 9 人 [L.55]。

## 限制

- 〔論文〕假設 VAF、purity、CN 都準確；會刪 SNV 以求穩定；依賴無限位點假設 [L.77]。
- 〔推論〕只吃整數 CN，沒有 subclonal CN 模型，也沒有突變流失。距離法的前提是「每個 CCF 附近有 m=1 的 SNV」；若某 clone 的 SNV 全在 CNA 區，會被拉到別群的 CCF。
- 〔推論〕後處理全是門檻與檢定（outlier、最小群大小、Wilcoxon／bootstrap 合併、5% ε），和「不反覆調門檻」的原則衝突；群數評估方式太寬鬆。

## 對本研究的意義〔推論〕

- **問題 2**：「用 m 必為 1 的 SNV 當錨，其他 SNV 選 m 時靠近錨」和 haploclone 只用 CN 1 HP 擬合的設計一致；差別在 RETCHER 用鄰近 CCF 分布而非已擬合的群中心。可借的是「以錨點群中心決定 m」，而非距離門檻。
- **問題 1**：多個後處理步驟都偏向合併（併群、刪小群），會加重少切；不宜照搬。
- **問題 4**：「列舉所有 sum-condition 相容樹、依邊頻率排序」和我們相容集合的計分同類，可當簡單基準。

## autoexp 可能方向

1. **（問題 2）m 改由群中心決定。** 做法：先用 CN 1 HP SNV 擬合群中心；其他 SNV 對每個候選 m 算到最近群中心的似然（不是到鄰近 SNV 的歐氏距離），選最大。第一步：在含整數 CN 的模擬上比較三種 m 分派（現行、RETCHER 鄰近距離、群中心似然）的 m 正確率與多切群數。
2. **（問題 4）邊頻率排序當基準。** 做法：在相容集合中依邊出現頻率排序，看真樹排第幾。需要：haploclone 已列出的相容樹。第一步：40 棵樹上算真樹的平均名次。

## 相關

- [T28](../T28_miller_sciclone_2014/summary.md) SciClone：RETCHER 的分群核心。
- [M19](../M19_decifer_2021/summary.md) DeCiFer：同樣不信任四捨五入的 m，但用機率模型同時選 m 與群。
- [M23](../M23_cnaqc_2024/summary.md) CNAqc：m 不確定時給 NA，而不是硬選。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)、[M10](../M10_sapling_2024/summary.md)：相容樹不唯一（問題 4）。
