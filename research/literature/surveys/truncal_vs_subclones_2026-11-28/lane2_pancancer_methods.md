# 線 2：泛癌單樣本 cohort 與重建方法偏差（2026-11-28）

**結論**
1. 讀了 13 篇全文。在這 13 篇裡，沒有一篇直接量「clonal（truncal）比例 vs clone 數」的相關；本線的 PCAWG 結果仍是〔再分析〕。
2. 方法偏差可以單獨造成「clone 少 ↔ clonal 比例高」：單一樣本、低 NRPCC 會少算 subclone，高 CCF 的 subclone 也會被當成 clonal（T21、T23、T24、T28）。偏向單一族群的 pipeline 會同時給出少 clone 和高 clonal 比例（T23）。
3. 反方向的偏差也存在：低深度時 neutral tail 被叫成 subclone，clone 數變多、subclonal 突變也變多（T25）；高深度時 tail 也會多出 subclone（T21）。深度／purity 是兩個量的共同因子，所以 cohort 內的相關不能直接解讀成生物關係。
4. 生物成因方面，只有相關證據：轉移／治療 bottleneck 的 clonal 比例較高（T26、T27，但沒有 clone 數）；模擬中 sweep 次數取決於競爭假設（T29）。沒有因果證據。
5. 可再分析的公開表：Raynaud 2018 S1 Table（TCGA 約 6,000 個樣本，每樣本 clone 數＋clonal／subclonal 數）。

## 讀過的論文

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 知識庫路徑 |
|---|---|---|---|---|
| Raynaud 2018 PLoS Genet（TCGA ~6,000，PhyloWGS） | 〔論文全文〕 | 間接 | clone 數和深度（corS 0.39）、突變數（0.39）正相關；clonal 佔 30–60%；沒算比例 vs clone 數。第 18、20、38、58 段 | `research/literature/papers/T20_raynaud_pancancer_ith_2018/` |
| Salcedo/Tarabichi 2025 Nat Biotechnol（SMC-Het benchmark） | 〔論文全文〕 | 是（方法） | 樹越深、subclone 越多越低估；subclonal SNV CP 被高估；tail 在 >64× 增加 subclone 數。第 77、78、86、89 段 | `research/literature/papers/T21_salcedo_smchet_benchmark_2025/` |
| Salcedo 2020 Nat Biotechnol（評分標準） | 〔論文全文〕 | 部分 | 設 CF 指標，因為「clonal 與 subclonal 合併」被專家視為較嚴重的錯誤。第 25 段 | `research/literature/papers/T22_salcedo_scoring_standards_2020/` |
| Liu 2020 Nat Commun（16 條 pipeline，前列腺癌） | 〔論文全文〕 | 是（方法） | SomaticSniper＋Battenberg 偏向單族群、MuTect 偏向多族群且多一個數量級 subclonal SNV；單區域找到不到一半 subclone；單區域 clonal SNV 66.6% 在多區域仍 clonal。第 1、34、48、57 段 | `research/literature/papers/T23_liu_pipeline_variability_2020/` |
| Tarabichi 2021 Nat Methods（實務指南） | 〔論文全文〕 | 是（方法） | 單樣本低估 subclone 數且 subclone 看起來 clonal（illusion of clonality）；CP 相近會被合併。第 16、52、53、186 段 | `research/literature/papers/T24_tarabichi_practical_guide_2021/` |
| Caravagna 2020 Nat Genet（MOBSTER） | 〔論文全文〕 | 是（方法，反方向） | <90–100× 或低 purity 時 neutral tail 被叫成 subclone；PCAWG 中位 45× 解析度不足。第 11、27、31 段 | `research/literature/papers/T25_caravagna_mobster_2020/` |
| Martínez-Jiménez 2023 Nature（primary vs metastatic） | 〔論文全文〕 | 間接（成因） | 轉移 clonal 比例較高，作者以單一 subclone 播種或治療限制解釋；沒有 clone 數。第 14、62 段 | `research/literature/papers/T26_martinezjimenez_primary_vs_met_2023/` |
| Priestley 2019 Nature（Hartwig 轉移） | 〔論文全文〕 | 間接 | 只有 6.6% 點突變為 subclonal；purity >80% 也只 10.6%；作者認為病灶由單一 clone 主導。第 51、52 段 | `research/literature/papers/T27_priestley_hmf_metastatic_2019/` |
| Miller 2014 PLoS Comput Biol（SciClone） | 〔論文全文〕 | 部分（實例） | AML 單樣本「同質」最高頻群，加入復發後拆成三群；突變太少時群數驟降。第 39、41 段 | `research/literature/papers/T28_miller_sciclone_2014/` |
| Coggan/McGranahan 2025 bioRxiv（肺癌 3D ABM） | 〔論文全文，預印本〕 | 間接（成因） | 只有爭奪既有空間的模型會反覆 sweep，truncal 數隨選擇強度上升；無競爭時幾乎沒有轉化後 truncal。第 17、33、39 段 | `research/literature/papers/T29_coggan_lung_abm_competition_2025/` |
| Andor 2016 Nat Med（TCGA 1,165 exome） | 〔論文全文〕 | 否 | clone 數 EXPANDS 中位 5、PyClone 3；分析 clone 數與存活、核異質；沒有 clonal 比例 vs clone 數。第 13、30 段 | — |
| McGranahan 2015 Sci Transl Med | 〔論文全文〕 | 否 | driver 偏 clonal；作者說可能低估低頻 subclonal 突變（深度 70 時 VAF 0.05 偵測率 0.69）。第 15、51 段 | — |
| Morris 2016 Oncotarget（TCGA 9 癌別 PyClone） | 〔論文全文〕 | 否 | 平均 1.96 個 SCP，59% polyclonal；只談 SCP 數與存活。第 15、16 段 | — |
| Dentro 2017 CSH Perspect Med | 拿不到（Europe PMC 逾時，PMC OAI 不提供此格式） | 未判斷 | — | — |

## 對研究問題的整理

**有沒有人直接量過？** 在上表 13 篇全文裡沒有。作者都只分開報告 clone 數或 clonal 比例。

**方法會不會讓兩者同時出現？** 會，而且兩個方向都有：
- 「clone 少＋clonal 高」：低 NRPCC、單一樣本、WGD 時低估 subclone（T21 第 77、78 段）；subclonal SNV CP 被高估（T21 第 86 段）；CP 相近的群被合併（T24 第 52 段）；pipeline 偏向單族群（T23 第 1 段）。monoclonal 解按定義 clonal 比例 = 100%（T23 第 95 段）。
- 「clone 多＋clonal 低」：tail 被叫成 subclone（T25 第 31 段；T21 第 89 段）；MuTect 類 pipeline 多叫 subclonal SNV（T23 第 34 段）。
- 〔推論〕兩個量都從同一次 clustering 得出，clonal 比例＝clonal 群大小／總數。只要方法多切一群或少切一群，兩個量就一起動。所以 cohort 裡的負相關，有一部分可能是結構性的，不需要生物原因。要分開，需要真值已知的模擬（例如用 diplosim 產生已知 clonal 比例與 clone 數，再用同一套重建）。

**生物成因的證據：** 只有相關。bottleneck（轉移播種、治療）伴隨 clonal 比例高（T26、T27，沒有 clone 數）。sweep 能不能在轉化後發生，取決於競爭假設（T29，模擬）。沒有找到因果證據。

## 可再分析的資料

| 資料 | 內容 | URL／檔名 | 大小 | 授權 | 備註 |
|---|---|---|---|---|---|
| Raynaud 2018 S1 Table | 每樣本：癌別、mean RMS、突變數、CNA 段數、clone 數（top 樹加權平均）、Tree score、clonal 突變數、subclonal 突變數、purity（第 114–126 段） | https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1007669.s008（`pgen.1007669.s008.xlsx`） | 未知（自動 HEAD 被 PLOS 回 403） | CC BY 4.0（PLOS） | TCGA exome、PhyloWGS；可直接算 clonal 比例 vs clone 數，並以 RMS、突變數為共變數 |
| Liu 2020 Source Data | 每樣本各 pipeline 的 clonal／subclonal SNV 數（Fig. 5）與 subclone 數 | 論文頁 Source Data（10.1038/s41467-020-20055-w） | 未查 | CC BY 4.0 | 可比「同一樣本、不同 pipeline」的聯動，這最能分開方法效應 |
| SMC-Het 結果 | 51 個模擬腫瘤的真值與各演算法預測 | https://mtarabichi.shinyapps.io/smchet_results/（T21 第 62 段） | 未查 | 未查 | 有真值，可直接看「預測 CF vs 預測 subclone 數」的誤差是否聯動 |

## 找過但沒找到的

- Europe PMC REST（2026-11-28）：`"illusion of clonality" AND (simulation OR benchmark)`；`ABSTRACT:"clonal fraction" AND ABSTRACT:"subclones" AND (correlat OR associated)`（0 筆）；`"fraction of clonal mutations" AND "number of subclones"`（只出 Dentro 2021，已讀）；`"number of subclones" AND "clonal mutations" AND "negatively correlated"`（無相關）。
- WebSearch（standard，2 組）：subclonal reconstruction benchmark underestimate number of subclones overestimate clonal fraction；"number of subclones" "proportion of clonal mutations" inverse relationship。只看到搜尋摘要，沒有新的直接證據。
- 全文關鍵字（13 篇）：clonal fraction、fraction／proportion of (sub)clonal、number of (sub)clones、overestimat、underestimat、merg、detect、NRPCC、sweep。
- 未查：PCAWG 23 篇系列逐篇（本線只讀 Caravagna 對 PCAWG 的再分析）；MSK-IMPACT 系列；Google Scholar 引用追蹤；Dentro 2017 全文。
