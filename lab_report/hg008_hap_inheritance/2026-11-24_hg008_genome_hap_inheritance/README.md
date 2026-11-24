# HG008 全基因組：main clone 的 SNV 在各株 clone 是否留在同一條 HP（2026-11-24）

**結論：在能檢查的 SNV 上，支持。** 全基因組（不限 copy number 1+1 區）的 main clone SNV，在 8 株 clone 落在同一條 HP 的比例是 97.7%（3,158／3,232 個；隨機約 6.6%）。8 株都定出 HP 的 1,849 個中，1,834 個全同。分支 SNV 是 98.6%（210／213）。和 1+1 區（98.0%，`../2026-11-23_hg008_1p1_hap_inheritance/`）差不多。

真值來源：沒有真值，這是細胞株的量測。讀長：8 株 clone 是 PacBio（long read，DeepSomatic＋HiPhase 定相）。輸入：NIST 公開 VCF。生成方法：見「重跑」。

使用者問題（2026-11-24）：投影片第 16 頁「不是 1+1 區的，我要整體的」。用到的會議：2026-11-18（主軸第 2 項）。

## 做法

和 11-23 完全相同（規則寫在 `tools/hg008_snv_hap_inheritance.py` 檔頭），只是 CNV 參數給 `all`，不篩區段。輸出的檔名、欄名沿用 11-23（`*_1p1*` 在這裡指「全部位點」）；`purple_1p1` 列仍是「每一株 PURPLE 都 1+1」的子集。

## 結果〔實測〕`tables/summary.tsv`

| | SNV 數 | ≥ 2 株定出 HP | 各株 HP 全同 | 隨機值 | 8 株（或所有帶它的株）都定出且全同 |
|---|---|---|---|---|---|
| main clone | 7,969 | 3,232 | 3,158（97.7%） | 6.6% | 1,834／1,849 |
| 分支 | 701 | 213 | 210（98.6%） | 19.6% | 148／148 |

- 例子 SNV1＝chr11:29,255,159：8 株都定出 HP，全部 hap1（投影片第 16 頁）。
- 不一致的 74 個 main clone SNV，chr2 14 個、chrX 13 個最多。

## 能證明什麼、不能證明什麼

- 能：全基因組能檢查的 main clone SNV，在 8 株 clone 幾乎都在同一條 HP，支持「後代繼承 SNV，也繼承它所在的那條 HP」。
- 不能：**59% 的 main clone SNV（4,737／7,969）在 < 2 株定出 HP**，沒有證據；比 1+1 區的 37% 多，可能因為 LOH、copy number 改變的區段定相或錨點不足〔推論〕。這些區段正是 ISA 最可能被打破的地方，所以全基因組數字不能說明 LOH 區也成立。HP1 是 GIAB 組裝的編號，不是父源或母源。8 株是細胞株的選殖株，也是建參考樹用的資料。

## 這個結果會改變什麼決定

不會改變模擬器設定（第一階段只模擬 SNV，不放 CNA、LOH）。只換投影片第 16 頁的數字。

## 重跑

```bash
N=/big8_disk/yungjen114/data/HG008/NIST
O=lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance
python3 -I tools/hg008_snv_hap_inheritance.py /big8_disk/boyu114/benchmark_data/GIAB/HG008 \
  lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_patterns.tsv \
  $N/somatic-smvar_v0.4_20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz \
  all lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/sc_calls.tsv.gz lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/cell_sensitivity.tsv $O/tables
```
