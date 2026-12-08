# truncal 比例 vs clone 數：單細胞方向調查總結（2026-11-28）

**問題（使用者 2026-11-28）：** 往單細胞方向的資料集與論文深入調查，3 個 subagent：線 A 單細胞 DNA 論文、線 B 單細胞衍生 clone／colony、線 C 單細胞資料再分析。接續 `../truncal_vs_subclones_2026-11-28/summary.md`。

## 結論

1. **單細胞資料也看到同方向的相關，所以它不只是 bulk 分群軟體造成的。** Morita 2020（AML 81 位）：bulk 算的 truncal 比例 vs 單細胞直接數的葉節點數 ρ −0.56，控制突變數後 −0.51；Miles 2020（111 樣本）：單細胞 clone 數 vs truncal 比例 ρ −0.45，偏 −0.29〔再分析〕。兩份都只是 driver panel、血液腫瘤。
2. **沒有理想資料。** 在已查來源內，沒有多腫瘤、全基因組 SNV、用單細胞同時報 truncal 比例與 clone 數的研究；全基因組的單細胞研究每篇只有 1–12 位病人。
3. **truncal 比例很依賴分母。** 同一棵真值樹：Burkitt 2026 trunk 占樹上全部 SNV 約 0.06，占 bulk 看得到的約 0.70（S23）；小鼠黑色素瘤 long read 亞株整樹 7.9%、單株平均 62%（S02）；每顆細胞約 0.3–0.7（S20、T42、HG008）。bulk 幾乎看不到 private，所以 bulk 比例是上限〔論文〕〔再分析〕。
4. **trunk 長短主要由 MRCA 時間與擴張速度決定。** CML：MRCA 晚、trunk 長、下方爆發；MPN：driver 早、多次 sweep 抹掉祖先克隆；t-MN 依 TP53 狀態而不同；FAP 息肉 sweep 抹掉多克隆歷史（S21、S22、S24、S25）〔論文〕。
5. **因果仍不能判定。** 算術效應（每個 clone 要有自己的突變）在單細胞資料裡也存在；Miles 資料的多起源 clone 與 dropout 假 clone 分不開。

## 能說／不能說

- 能說：「clone 數改用單細胞直接數，相關仍在；所以不是單一 bulk 重建方法的假象。」
- 不能說：「truncal 比例影響 clone 數。」也不能把 driver panel 的結果直接推到全基因組 SNV。

## 各線紀錄

- 線 A：`laneA_scdna.md`（S01–S06）
- 線 B：`laneB_sc_derived.md`（S20–S25）
- 線 C：`lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/`、`2026-11-28_morita2020_sc_truncal_vs_clones/`

## 未做

- Funnell 2022 DLP+（20 GB，超過上限）、Williams 2022 MPN colony 全突變表（找不到公開連結）、Borgsmüller 2023 的 15 個 scDNA 資料集樹檔（未核對）。
- MPN＋CML colony 樹（同實驗室 21 位）可能可做相關，但 clone 數要先定義，且是血液腫瘤。
- Kim 2018 Cell、Gawad 2014、Casasent 2018 等拿不到全文。
