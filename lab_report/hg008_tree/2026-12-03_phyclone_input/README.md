# HG008 p23 bulk → PhyClone 輸入檔（2026-12-03，只準備資料，還沒跑）

**目的：** 準備 PhyClone 的單一 bulk 輸入，ONT、PacBio 各一份。跑哪個工具、用哪份 SNV 清單，要帶到週會決定（M1）。

## PhyClone 輸入欄位〔程式〕haploclone `src/data/pyclone.rs:163-174, 206-230`

| 欄位 | 必填 | 意思 | 本檔填法 |
|---|---|---|---|
| `mutation_id` | 是 | 突變名稱 | `chr:pos:ref>alt` |
| `sample_id` | 是 | 樣本名稱；只有一份 bulk 就只有一種值 | `HG008_p23_PacBio`／`HG008_p23_ONT` |
| `ref_counts`、`alt_counts` | 是 | ref／alt read 數 | caller VCF 的 `FORMAT/AD` |
| `major_cn`、`minor_cn` | 是 | 腫瘤該處兩條 haplotype 的拷貝數（大、小） | NIST CNV v0.6 PASS BED 的 `CN_HAP1`／`CN_HAP2` 取大小 |
| `normal_cn` | 是（預設 2） | 正常細胞拷貝數 | 2（女性，chrX 也是 2） |
| `tumour_content` | 否（預設 1.0） | purity | 1.0（細胞株，nominal，不是實測） |
| `error_rate` | 否（預設 0.001） | 定序錯誤率 | 不填，用預設 |
| `chrom` | 否 | 染色體；給了才能用依染色體的 outlier（loss）處理 | 有填 |

PhyClone 會自動丟掉 `major_cn` = 0 的列〔程式〕`pyclone.rs:200-201`。

## 資料來源

- SNV：共用副本 `PacBio/DeepSomatic_TO_v1_8_0/output.vcf.gz`、`ONT/ClairS_TO_ss_v0_3_0/snv.vcf.gz`（同學跑的 tumor-only 結果，Liss p23）。只留 PASS、單鹼基、chr1–22 與 chrX。
- 為什麼不用 NIST somatic SNV v0.4：它只收 clonal／truncal 突變，subclonal 被刻意排除（README 第 43、51 行）〔repo〕，拿來建樹會看不到 subclone。
- 去 germline：tumor-only caller 會混入 germline。位點在 NIST v0.4 `full_tumornormal.vcf.gz` 且 HG008-N 帶 ALT 的，丟掉。
- 拷貝數：NIST `GRCh38_HG008-T-V0.6_somatic-CNV_PASS.draftbenchmark.calls.bed`（p23 組裝，分 haplotype）。

## 結果〔實測〕

| | 留下 | germline 丟掉 | 沒有拷貝數丟掉 |
|---|---:|---:|---:|
| PacBio DeepSomatic-TO | 11,532 | 20,784 | 3,702 |
| ONT ClairS-TO | 8,795 | 15,763 | 2,117 |

8 株樹的分支 SNV 有多少進到輸入檔（位點同 `../2026-12-03_clone_tree_in_p23_bulk/sites.tsv`）：

| 節點 | PacBio | ONT |
|---|---:|---:|
| main（抽 300） | 214 | 226 |
| A | 86／127 | 89／127 |
| D | 12／14 | 8／14 |
| E | 46／68 | 14／68 |
| C | 7／31 | 5／31 |
| F | 0／17 | 0／17 |

- caller 本身：PacBio DeepSomatic-TO 抓到 E 57／68，ONT ClairS-TO 18／68、PacBio ClairS-TO 8／68。低頻分支 E 只有 DeepSomatic-TO 抓得比較好。
- 分支 SNV 掉的原因全部是「沒有拷貝數」（A 32 個、E 11 個…），不是 germline 過濾。
- 沒有拷貝數的 3,702 個裡，3,528 個在染色體 BED 的第一段之前或最後一段之後（BED 只涵蓋 2.50 Gb）。

## 還沒決定（帶到週會）

1. 用哪份 SNV：PacBio DeepSomatic-TO（E 抓得多）或 ONT ClairS-TO；兩份要不要都跑來比平台。
2. 拷貝數空白區：丟掉（現在的做法），或改用其他 CN 來源補。
3. purity 填 1.0：已用資料核對（2026-12-03，使用者問「確定嗎」）。NIST v0.4 truncal SNV 有組裝推出的期望 VAF（TCN、TAC）；用 caller 的 AD 比對（深度 ≥ 20）〔實測〕：
   - PacBio：TCN=2／TAC=1 中位 VAF 0.495（6,325 個，推得 purity 0.99）；TCN=1 中位 1.000（2,802 個，有正常細胞就會 < 1）；TCN=3／TAC=1 0.331（0.99）。
   - ONT：TCN=2 0.484（0.97）；TCN=1 1.000；TCN=3／TAC=1 0.333（1.00）。
   - NIST 自己用 Illumina DRAGEN 核對同批 p23：TCN 1／2／3 中位 1.000／0.497／0.343〔repo〕smvar README 第 184 行。
   - 結論：purity 約 0.97–1.0，填 1.0 合理。限制：只看 caller 有 call 的位點（低 VAF 較難被 call，會讓估計略偏高）；TCN=3／TAC=2 推得 0.94–0.95，NIST 也提過這一類有組裝歸錯的位點。
5. tumor-only 是沿用共用副本現成的結果，不是必要條件。共用副本有 ONT、PacBio 的 HG008-N-P normal BAM，可以改跑 tumor-normal（DeepSomatic、ClairS），germline 會去得較乾淨；要不要重跑帶到週會。
4. 這份輸入沒有用到 8 株樹的資訊（避免拿答案當輸入）；`../2026-12-03_clone_tree_in_p23_bulk/sites.tsv` 只在比對時用。

## 重跑

```bash
H=/big8_disk/yungjen114/data/HG008; D=lab_report/hg008_tree/2026-12-03_phyclone_input
python3 -I tools/hg008_phyclone_input.py $H/PacBio/DeepSomatic_TO_v1_8_0/output.vcf.gz HG008_p23_PacBio $D/pacbio_deepsomatic_to.tsv $D/pacbio_dropped.tsv
python3 -I tools/hg008_phyclone_input.py $H/ONT/ClairS_TO_ss_v0_3_0/snv.vcf.gz HG008_p23_ONT $D/ont_clairs_to.tsv $D/ont_dropped.tsv
```

## 補充：官方 tumor-normal 結果（2026-12-03）

使用者擔心 tumor-only VCF 是舊資料。查證：PacBio DeepSomatic-TO 1.8.0 跑於 2026-11-18（PacBio 20240125 116x）；ONT ClairS-TO 0.3.0 跑於 2026-10-28（UCSC ONT 20230905，dorado 0.3.4）〔repo〕檔案時間與 VCF 標頭。下載 HKU ClairS v0.4.1 tumor-normal（同一批 BAM，對 N-P）到 `/big8_disk/boyu114/benchmark_data/GIAB/HG008/bulk_somatic_tn/`，看 8 株分支 SNV 抓到多少（PASS）〔實測〕：

| callset | PASS SNV | main（300） | A（127） | D（14） | E（68） | C（31） | F（17） |
|---|---:|---:|---:|---:|---:|---:|---:|
| PacBio ClairS-SS（T/N） | 11,310 | 297 | 126 | 11 | 5 | 3 | 0 |
| PacBio ClairS-SSRS（T/N） | 9,910 | 297 | 125 | 11 | 5 | 2 | 0 |
| ONT ClairS-SS（T/N-P） | 11,575 | 292 | 123 | 8 | 8 | 4 | 0 |
| ONT ClairS-SSRS（T/N-P） | 10,215 | 294 | 123 | 6 | 4 | 3 | 0 |
| PacBio DeepSomatic-TO（tumor-only） | 36,296 | 258 | 118 | 14 | 57 | 9 | 0 |

- tumor-normal 的 main、A 幾乎全抓到，germline 也不用自己濾；但低頻的 E 只抓到 4–8 個。
- 只有 DeepSomatic-TO 抓得到 E（57／68），代價是混入大量 germline，要靠 NIST 組裝過濾。
- 要建出 E 這一層，SNV 來源的選擇比工具更關鍵；帶到週會決定（可考慮 tumor-normal ∪ DeepSomatic-TO 的低 VAF 部分）。
| 本機 ClairS 0.5.1 tumor-normal（11-13 跑，對 N-D）ONT | 15,137 | 293 | 123 | 6 | 3 | 3 | 0 |
| 本機 ClairS 0.5.1 tumor-normal（11-14 跑，對 N-D）PacBio | 11,238 | 297 | 125 | 7 | 3 | 2 | 0 |

- 2026-12-03 補：11-13／11-14 我已在本機跑過 ClairS 0.5.1 tumor-normal（`/bip8_disk/boyu114/hg008_clairs_ont/`、`hg008_clairs_pacbio/`），先前清單漏列。結果和 HKU 0.4.1 相近，E 只抓到 3 個。
- 使用者 2026-12-03 決定：用 DeepSomatic 1.8.0 tumor-normal 重跑，先跑 ONT（`/bip8_disk/boyu114/hg008_deepsomatic_tn_ont/`）。2026-12-04 完成：PASS SNV 11,753；NIST truncal 94.1%；main 297、A 126、D 10、E 17／68、C 7、F 0〔實測〕。
- 由它產生 `ont_deepsomatic_tn.tsv`：留下 8,950（germline 798、沒有拷貝數 2,005 丟掉）；進到輸入檔的 E 13／68、A 95／127（A 掉的仍是拷貝數空白區）。
