# HG008 8 株：mutational signature、批次與樹、bulk truncal 比例（2026-11-26）

**結論：**
- truncal SNV 帶有 platinum（cisplatin）signature，private 幾乎沒有。病人在切除前接受過 gemcitabine＋cisplatin，所以 8 株的共同祖先活在化療之後，表示化療後經過一次單細胞瓶頸或 sweep〔實測〕〔推論〕。
- 樹形不照挑株批次（第 14、19 代）分〔實測〕。
- 各株 private 數量和挑株後養的代數無關〔實測〕。

- 問題：補查 `research/hg008_evolution_knowledge_2026-11-26.md` 第 6 節的待查項。
- 真值來源：沒有真值，是細胞株量測。讀長：PacBio Revio（long read）。輸入：11-07 的 `snv_classes_vaf0.25_qual20.tsv`、8 株 DeepSomatic VCF、NIST bulk VCF。
- 生成方法：`tools/hg008_signature_batch.py`、`tools/hg008_signature_fit.R`（MutationalPatterns 3.4.1，COSMIC v3.2）。由 subagent 計算，主 agent 檢查輸出檔。
- 用到的會議：2026-11-25（第 2 項）。

## 1. Mutational signature〔實測〕`tables/spectra.tsv`、`tables/sig.log`

| 指標 | truncal（7,784） | 分支（546） | private（3,593） |
|---|---|---|---|
| C>T 在 CpG（SBS1 類） | 9.5% | 8.1% | 5.6% |
| APOBEC TCW>T/G | 21.5% | 9.2% | 9.8% |
| strict fit：SBS31＋SBS35 | 0.202＋0.146 | 0.059＋0 | 0＋0 |
| strict fit：SBS40 | 0.336 | 0 | 0.375 |

- 分支 = shared_clean＋shared_absent_in_loh。
- 固定 8 個 signature 擬合時，truncal 的 SBS31 = 0.217（200 次 bootstrap 95% 區間 0.187–0.247），cosine 0.989。
- truncal 的相鄰 SNV 對有 156 對，其中 68 對屬於 DBS5（platinum）的主要類型。
- 檢查：程式把 COSMIC 的列名換成 spectra 的列序；印出的 SBS1 前 4 名是 N[C>T]G，順序正確。
- 限制：沒有校正基因組的三核苷酸頻率；7,342 個弱 call 不在表內，沒有分析。

## 2. 批次與樹〔實測〕`tables/private_per_clone.tsv`

- private（VAF ≥ 0.25、QUAL ≥ 20）：
  - 第 14 代挑出：2D6 386、2E6 516、3E4 792
  - 第 19 代挑出：SC14 316、SC24 344、SC28 394、SC6 620、SC9 225
- 和挑株後代數的相關：Spearman ρ = −0.34，p = 0.41（n = 8）。
- private 的 VAF 中位數是 0.44–0.54，接近 truncal 的 0.54–0.56。VAF < 0.25 的 private call 很少（SC14 的 88 個例外）。所以 private 多數在挑株前就已經 clonal〔推論〕。
- 「除了 3E4 的 7 株」這一支同時包含第 14 代的 2D6、2E6 和全部第 19 代的株，3E4（第 14 代）在外群，所以分支不照批次。
- 未查：3E4 有 293 個、2D6 有 96 個 private 的 VAF ≥ 0.9，可能在 LOH 或 hemizygous 區。

## 3. bulk truncal 比例，不限 1+1〔實測〕`tables/run.log`

| bulk 來源 | 對得上 8 株表 | truncal ／對上表 |
|---|---:|---:|
| NIST v0.4 GRCh38 tumorvariants | 8,747 | 87.1%（去掉 low_qual 是 89.6%） |
| PacBio DeepSomatic tumor-only | 7,981 | 83.7% |
| PacBio ClairS-TO | 8,029 | 88.0% |

- NIST benchmark 照設計只收 clonal 變異，所以比例偏高。tumor-only call 混有 germline 和雜訊，不能拿「占全部 bulk SNV」當比例。
- bulk 是 0823p23 這一批，和 8 株不是同一條培養路線。

## 能說明什麼、不能說明什麼

- 能：platinum signature 在 truncal，表示共同祖先在化療之後；「化療後的瓶頸」有直接的突變證據。
- 不能：
  - signature 擬合沒有校正頻率，權重是近似值。
  - 「病人用過 cisplatin」來自 Sci Data 論文（PMC12267650，subagent 擷取），還沒逐字核對。
  - 瓶頸發生在病人體內還是建株初期，分不出來。
