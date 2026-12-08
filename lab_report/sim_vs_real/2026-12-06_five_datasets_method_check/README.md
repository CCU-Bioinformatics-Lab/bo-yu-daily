# 其他五組資料：subclone 數怎麼估？換方法、去掉定義效應後，truncal 比例和 subclone 數還負相關嗎？（2026-12-06）

**問題（使用者 2026-12-06）：** Liu 2020 細看完（`../2026-12-06_liu2020_pipeline_effect/`），「其他五組資料也照這樣細看」。對應 12-02 週會第 2 項（R3、R4）。

**真值來源：** 五組都沒有真值。讀長：PCAWG short read WGS 單一樣本；TCGA short read WES 單一樣本；TRACERx421 short read WES 多區域；Miles 2020、Morita 2020 單細胞 panel（Tapestri）。都只當參數來源與方法效應參考，不能當 long read 驗證參考。生成程式：`tools/five_datasets_truncal_method_check.py`。全部是〔再分析〕，論文內容標〔論文〕。

## 結論

1. **三組大型 bulk 資料（PCAWG、TCGA、TRACERx）的負相關，去掉定義效應後仍在。** 這三組判成 0 個 subclone 的樣本只占 1–5%，和 Liu 2020 的 41–81% 不同。只留 ≥ 1 個 subclone：PCAWG ρ −0.47、TCGA −0.52、TRACERx −0.56；只留 ≥ 2 個：−0.23、−0.43、−0.53（都 p = 0.0005）。〔再分析〕
2. **Morita 2020 的負相關幾乎全來自定義。** 60% 的病人是直線樹（只有 1 個葉節點），單細胞 truncal 比例按定義＝1。去掉之後，單細胞 ρ = +0.06（p = 0.67，49 人）。用獨立的 bulk VAF 算 truncal 比例，也從 −0.56 變成 −0.16（p = 0.32，38 人）。〔再分析〕
3. **Miles 2020 去掉定義效應後仍在**（≥ 1 個 subclone ρ −0.42）。但 panel 每樣本只有 2–11 個 driver，每多一個 clone 通常就多一個非共有突變（算術效應，11-28 已記），也可能來自 allele dropout 造成的假 clone。
4. **換方法：PCAWG 的 CliPP 和 consensus 相當一致，比 Liu 2020 的 pipeline 差異小很多。** 同一樣本 68% subclone 數相同、只有 3% 差 ≥ 2 個；truncal 比例 ρ = 0.85，但 CliPP 系統性偏高（中位數 +0.07，14% 差 ≥ 0.2）。注意 CliP 本身就是 consensus 的 11 個方法之一，兩者不獨立〔論文〕。CliPP 內負相關也在（≥ 1 個 subclone ρ −0.47）。
5. **換取樣：TRACERx 只抽 2 區時，subclone 數大幅變少，但相關不變。** 同一腫瘤中位數少 4.1 個 subclone（83% 差 ≥ 2 個），truncal 比例中位數 +0.10。腫瘤之間的排名幾乎不變（subclone ρ 0.86、truncal ρ 0.97），負相關仍是 −0.60。所以**絕對值**取決於取樣與方法，**排名與相關方向**較穩。

## 各組怎麼估 subclone 數和 truncal 比例

| 資料 | 怎麼分群、怎麼數 subclone | truncal（clonal）怎麼定 | 已知的方法效應 |
|---|---|---|---|
| PCAWG（Dentro 2021） | consensus SNV、CN、purity 輸入 11 個方法（BayClone-C、Ccube、CliP、cloneHD、CTPsingle、DPClust、PhylogicNDT、PhyloWGS、PyClone、Sclust、SVclone），再用 consensus 合併（論文報告 WeMe）；SNV 事後統一指派〔論文〕。只取 nrpcc ≥ 10，偵測得到占 > 30% 細胞的 subclone；作者稱為「conservative lower bound」〔論文〕 | clonal 群的 SNV ÷ 全部 | 作者：個別方法彼此相似度低，consensus 最穩〔論文〕；5 個多區域前列腺癌中，26% subclonal 看似 clonal〔論文，見 `dentro2021_check.md`〕 |
| TCGA（Raynaud 2018） | PhyloWGS，取 likelihood 前 50 棵樹加權平均（clone 數含根，非整數） | 根節點的突變 | clone 數和深度 ρ 0.39、和突變數 ρ 0.39；深度、突變數不足時 PhyloWGS 高估 clone 數〔論文〕 |
| TRACERx421（Frankell 2023） | CONIPHER（擴充 PyClone 0.13.1）：先依各區域有無分組，< 5 個突變的組不分群；最多 10 群；移除 SCNA 錯誤造成的群，平均移除 2% 突變〔論文〕。2–11 區、深度中位數 413× | 所有其他群都能巢狀包含在內的群＝truncal；所有區域都 clonal 才算 clonal〔論文〕 | 有 alternative trees；作者沒量化區域數對 subclone 數的影響〔論文〕；本表的 2 區 bootstrapped 是唯一可量的取樣效應 |
| Miles 2020 | 單細胞基因型組合直接數 clone；bootstrap 95% 下界 ≥ 10 顆細胞；het／hom 不同算不同 clone（作者定義，見 11-28 README） | 所有非 WT clone 都帶的突變 | allele dropout、doublet 會造成假 clone |
| Morita 2020 | Tapestri，每樣本中位數 6,102 顆細胞，ADO 中位數 5.8%〔論文〕；SCITE（FPR 1%、FNR＝平台 ADO），4 組參數中 60% 樹形一致〔論文〕；我們用葉節點數當 clone 數 | 從根到第一個分岔前的鏈 | 直線樹 55%、分支 45%〔論文〕；直線樹的 truncal 比例按定義＝1 |

Morita 的節點：論文寫每個節點是一個突變事件〔論文〕；我們的輸入經 TreeMHN 轉存，11-28 README 記為基因層級，兩者是否一致未核對（待查）。

## 能說明什麼、不能說明什麼

- **能：** 在 PCAWG、TCGA、TRACERx 三組，負相關不只是「1 個 clone → 比例＝1」的定義效應；PCAWG 換到 CliPP、TRACERx 改成只抽 2 區，負相關都還在。
- **能：** Morita 的負相關不能當證據，它是直線樹定義造成的。Liu 2020 同樣大半是定義效應加 SNV caller 差異（見前一份 README）。
- **不能：** 證明是生物現象。「每個 subclone 都要有自己的突變群，subclone 越多、subclonal 突變越多」的算術效應，去掉 0 個 subclone 也排除不了（11-28 TRACERx README）。
- **不能：** 跨資料比數值。subclone 數的絕對值隨取樣（TRACERx 2 區 vs 全部差 4 個）、方法（CliPP 的 truncal 偏高 0.07）、定序（WES vs WGS）而變。
- **不能：** 說 CliPP 與 consensus 一致代表方法穩健。CliP 是 consensus 的成分之一；Liu 2020 顯示 SNV caller 的影響最大，而 PCAWG 兩者用的是同一份 consensus SNV。

## 方法

- 規則在看結果前寫在程式檔頭。各組欄位、篩選沿用 11-28 各 README；Miles、Morita 讀 11-28 輸出的 `per_sample.tsv`、`per_patient.tsv`。
- subclone 數一律不含 clonal 群：PCAWG `num_subclones`；CliPP `num_Clusters − 1`；TCGA `round(number of clones) − 1`；TRACERx `num_subclones`；Miles `K − 1`；Morita `K2 − 1`。
- Spearman ρ，permutation 2,000 次（seed 1）。
- PCAWG × CliPP 以 `tumour_aliquot_id` 對應，1,901 個樣本全部對到。TRACERx bootstrapped 只用與原值不同的 256 個（≥ 3 區）腫瘤；「抽 2 區的平均」是 11-28 的〔推論〕，作者沒寫。

```
python3 tools/five_datasets_truncal_method_check.py \
  /big8_disk/boyu114/benchmark_data /bip8_disk/boyu114/main_work \
  lab_report/sim_vs_real/2026-12-06_five_datasets_method_check
```

（不加 `-I`：需要使用者安裝的 numpy、pandas；輸入只有 TSV／CSV。）

## 輸出

- `definition_check.tsv`：每組「全部／≥ 1 個 subclone／≥ 2 個」的 ρ。
- `method_change_paired.tsv`：PCAWG CliPP vs consensus、TRACERx 2 區 vs 全部。
- `pcawg_consensus_vs_clipp.tsv`：逐樣本對照。

`definition_check.tsv`（節錄，ρ）：

```
dataset                         all     >=1 subclone   >=2 subclones   share 0 subclones
PCAWG consensus                 -0.557  -0.472         -0.229          0.049
PCAWG CliPP                     -0.521  -0.472         -0.410          0.027
TCGA Raynaud                    -0.556  -0.515         -0.430          0.030
TRACERx421                      -0.571  -0.558         -0.526          0.010
Miles 2020 sc                   -0.454  -0.419         -0.402          0.018
Morita 2020 sc leaves           -0.931  +0.063 (p .67) -0.450 (p .11)  0.602
Morita 2020 bulk vs sc leaves   -0.562  -0.163 (p .32) -0.052 (p .90)  0.531
```

PCAWG consensus（列）vs CliPP（欄）subclone 數（3＝3 個以上）：

```
      0    1    2   3
0    36   55    2   0
1    15  990  151  29
2     0  261  241  61
3     0    6   24  30
```
