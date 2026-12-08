# 單細胞 colony 樹：trunk 比例相近時樹形是否不同（MPN 12 位、CML 8 位）（2026-11-30）

**問題：** 同疾病內，trunk（truncal）比例相近的病人，樹形會不會不同？延續 `../2026-11-30_truncal_vs_treeshape/`（bulk 重建）的單細胞對照。

**真值來源：** 單細胞衍生 colony 的 WGS 系統發生樹（比 bulk 重建更接近真值，但仍是推論樹）。讀長：short read WGS，單細胞例外可當參考（CLAUDE.md 需求表）。輸入：Williams 2022 MPN `PDD_TELO.RDS`、Kamizela 2025 CML `export/v1/*.txt`（本機副本與來源見 `/big8_disk/boyu114/benchmark_data/Williams2022_MPN_phylogenies/`、`/big8_disk/boyu114/benchmark_data/Kamizela2025_CML_colonies/`）。由論文線 B 的 subagent 算出，主 agent 只搬檔、沒有重算。全部是〔再分析〕。詳細方法與表格：`research/literature/surveys/truncal_vs_treeshape_2026-11-30/laneB_singlecell.md`「已算」。

## 結論〔再分析，n 小〕
1. **MPN：** trunk 比例都約 0.1 的病人，樹形可以不同。PD7271（0.09）是 MRCA 後快速爆發（5 年內 coalescence 72%）；PD6634（0.10）、PD5117（0.12）是慢擴張、長分支（3%、15%）。trunk 比例 vs 爆發指標 ρ = 0.28（n = 11），看不出關係。
2. **CML：** 8 位病人樹形一樣（長 trunk＋爆發），trunk 比例 0.71–0.88。trunk 比例 vs latency ρ = −0.45，可能只是算術：MRCA 到取樣越久，MRCA 之後的突變越多。

## 能說明／不能說明
- 能：在兩種血液腫瘤的 colony 樹裡，trunk 比例不能決定樹形（MPN），樹形相同時比例也會變動（CML）。
- 不能：(1) n 只有 8–12，沒做顯著性推論。(2) MPN 的 trunk 比例是用「MRCA 年齡 ÷ 取樣年齡」換算的近似值，爆發指標是 subagent 自己定的，不是作者的分類。(3) 血液腫瘤，不能推到實體腫瘤。

## 檔案
- `mpn_clades.tsv`、`mpn_trunk.tsv`：每位 MPN 病人的 driver clade、MRCA 年齡、時間 trunk 比例、coalescence 指標。
- `cml_trunk.tsv`：每位 CML 病人的 trunk 突變數、trunk 比例、latency、成長率。
- `scripts/mpn_clades.R`、`scripts/mpn_trunk.R`：讀 `PDD_TELO.RDS` 的 R 腳本（`Rscript scripts/mpn_clades.R <PDD_TELO.RDS>`）。CML 表由 subagent 從 `per_donor_summary` 與 `per_colony_burden_etc` 手算整理，沒有獨立腳本。

`cml_trunk.tsv` 前幾行：
```
donor	age_dx	trunk_frac	latency_y	S_ltt_median
PD51632	55	0.88	4.9	193.6
PD51633	52	0.71	13.1	1.8
```
