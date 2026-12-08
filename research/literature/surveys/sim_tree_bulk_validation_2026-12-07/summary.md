# CONIPHER 這類模擬器怎麼驗證演化樹與 bulk 資料（2026-12-07）

**問題（使用者 2026-12-07）：** CONIPHER 這類有真值樹的 bulk 模擬器，作者怎麼驗證模擬的演化樹和 bulk 定序資料？對應 12-02 週會本週主軸第 3 項（R5、R6）。

**做法：** 3 個 subagent：A CONIPHER 本身、B 其他 bulk 模擬器（14 個來源）、C 模擬 vs 真實的定量比較方法。原始報告在 `subagent_reports/`。subagent 摘要不算證據；下面標「已核」的是主 agent 回原文或程式抽查過的。

## 結論

1. **CONIPHER 沒做逼真度驗證，只驗證重建能力。** 論文、補充資料、`eval/` 內，用 simulat／realistic／empirical 搜尋，沒找到模擬輸出和真實 TRACERx 資料的比較（A §2–3）。
2. **同類 bulk 模擬器也都沒做。** B 查的 14 個來源，沒有一篇把模擬樹分布（樹形、clone 數、truncal 比例、枝長）和真實腫瘤做統計比較（B §1）。「像真的」只靠輸入端：從真實隊列抽參數（CONIPHER←TRACERx421；PhylogicSim500、SimClone1000←PCAWG）、照真實重建樹設計（SMC-Het 2025）、用真實 read 當底（SMC-Het 用 GIAB）。其他模擬器只有手設參數或隨機樹。
3. **CONIPHER 的輸入也有缺口。** 已核〔程式〕：
   - subclonal SNV 用均勻隨機切點分到各節點（`TRACERx_simulation_tool/src/evolution.py:35-45`），不是論文說的經驗分布。
   - clone 數均勻抽 8–30（`src/make_simulation.py:30,38`）；病人表的 `NClusters` 欄在 `src/`、`scripts/` 沒被讀（grep 0 筆）。
4. **定量比較的前例在演化模擬文獻，不在建樹模擬器。** 判準只有三種（C §2）：
   - 真實值落在模擬分布區間內。Coggan 2025 比 3 個模型對 TRACERx：每個統計量算「模擬落在真實 90% 區間的機率」。已核〔論文〕T29 fulltext 第 27、83 行。
   - 固定門檻，例如 Williams 2016 R² ≥ 0.98。
   - 用模擬訓練分類器，再投影真實病人，例如 Sun 2017 SVM。
5. **單一統計量分不出演化過程。** bulk 層 R² 被反駁（McDonald 2018）；樹層 Colless／Sackin 在中性與選擇下分布相近，枝長、cophenetic 距離才有區分力（Chkhaidze 2019）（C §3–4，未逐句核）。這和 HG008 已有實測一致：Colless 沒有矛盾，枝長在 diplosim 分布尾端（`../sim_validation_methods_2026-11-18/summary.md` 結論 4）。
6. **跨癌種與 long read 都沒有前例。** 依據資料全是 short read 或單細胞；沒找到同一模擬器逐癌種做逼真度檢定的研究（C §6）。
7. **一個可用的真實樹形參考值：** PCAWG 用同 read 兩個 SNV 的相位，估出兄弟 subclone 是 parent–child 的 3.11 倍（95% CI 1.71–7.50），TRACERx 2.86（B §3、§4）。沒人拿來檢查模擬器；條件（haploid 區、powered pairs）能否和單一 bulk 模擬比，待查。

## 能支持什麼、不能支持什麼

- **能：** 「新版比原版逼真」沒有可直接套用的文獻方法；比較方法要自己設計，並事先定判準（區間覆蓋最常見）。
- **不能：** 文獻沒做，不代表逼真度不重要；也不代表任何單一統計量相符就夠（N3）。

## 未讀到（列為待查）

Tarabichi 2018 全文、CONIPHER Nature Protocols Supplementary Methods 4（A 讀了 AAM 版，B 沒讀到）、Pairtree SI、CALDER／Canopy 全文、CITUP 全文、Noorbakhsh 2017。樹距離（Kendall–Colijn、RF）用在模擬 vs 真實的研究沒搜。
