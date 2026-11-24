# 來源

全文層：本目錄 `01_clones_and_tree.md`、`02_single_cell.md`、`03_long_read.md`、`04_point_mutation_biology.md`。這四份由 subagent 寫成，主 agent 核對過的項目列在 `summary.md`「新發現與更正」。

## 主 agent 親自核對的原文

- Fang 2021，DOI 10.1038/s41587-021-00993-6；本機 `research/hcc1395_golden_tree_research/hcc1395_golden_tree.pdf` p.7（Fig. 4a）、p.23（Extended Data Fig. 9）。
- ClairS 2026，DOI 10.1038/s41592-026-03152-4（PMC13441973，Europe PMC 全文 XML）：HCC1395 gDNA 購自 ATCC。
- Di Gennaro et al. correction，DOI 10.1038/s41418-018-0249-6（PMC6889402，WebFetch 讀回原句）：CRL-2324 Lot 62235652。
- SEQC2 v1.2.1 VCF：`/big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz`（`PACB_T_DP`）。
- HATCHet WGS：`/big8_disk/boyu114/benchmark_data/SEQC2/CNV/WGS/hatchet/*.hatchet.txt`。

## 其他主要文獻（subagent 讀取，DOI 見各全文檔）

Talsania 2022（10.1186/s13059-022-02816-6）、Genome Biol 2024 CNV（10.1186/s13059-024-03294-8）、Zhao 2021（10.1038/s41597-021-01077-5）、Chen 2021（10.1038/s41587-020-00748-9）、Severus（10.1038/s41587-025-02618-8）、DeepSomatic（10.1101/2024.08.16.608331）、Petljak 2019（10.1016/j.cell.2019.02.012）、Ben-David 2018（10.1038/s41586-018-0409-3）、Bogdanova 2014（10.1186/1471-2407-14-434）、Wakhan（10.64898/2025.12.11.25342098）、SuperFreq（10.1371/journal.pcbi.1007603）。

## 官方資源

SEQC2 FTP https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/ ；ENA／SRA（PRJNA489865、PRJNA986292、PRJNA1086849、PRJNA1216989、PRJNA504037）；CASTLE https://github.com/CASTLE-Panel/castle ；Zenodo 21611881；Cellosaurus CVCL_1249。

## 腳本

`scripts/`：`spectrum.py`（signature 與 foci）、`hpcis.py`（相鄰 SNV 同 HP）、`petljak.py`／`petdays.py`（Petljak 補充表）、`epmc.py`（Europe PMC 查詢）、`brca.sh`、`crawl_a.py`（FTP 索引）、`sum_a.py`（CNV 結果摘要）。腳本的輸入路徑原指 session scratchpad，重跑時要改成本機路徑。
