# ch_hidden 核對表（2026-12-01）

章節 `hidden`「看到的不等於全部」，10 張圖。每張圖左邊是真實歷程，右邊是一塊 bulk 重建出的樹；樹的形狀、clone 數、星數都是示意。
段落編號：`research/literature/papers/<ID>/fulltext.md` 以空行分段、從 0 起算（和各 summary.md 相同）。E1-xx 的原文在 `../fulltext_cache/E1-xx.txt`（只留本機），位置寫行號。
「怎麼知道的」：模型＝數學或模擬模型；直接比較＝同一批腫瘤用兩種做法比；方法 benchmark＝真值已知的模擬資料；再分析＝作者重新分析公開資料。本章沒有本 repo 的再分析。

## 圖 1　新 clone 大多很快消失（T44）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 新突變家族會死光，機率 ≈ d／b | "qj is probability that a type j mutation dies out. By considering what happens on the first step: (23) qj≈dj+bjqj² and hence qj≈dj/bj≈1−js/1+js≈1−2js, where the last approximation assumes that s is small." | T44 fulltext.md 第 111 行（§1.4，式 22–23） | 模型（分支過程，Bozic 2010 的設定） |
| 「s = 1% 時約 98% 消失」 | 本站把 j = 1、s = 0.01 代入 1 − 2js | — | 本站代入計算，示意；不是作者給的數字 |
| 留下的是「家族不會死光」的細胞 | "if we condition Z0(t) to not die out, and let Y0(t) be the number of individuals at time t whose families do not die out…" | T44 第 25 行 | 模型 |
| 6 個新 clone 消失 4 個 | 沒有原文數字 | — | 示意（圖上標明） |

注意：Durrett 指出 Bozic 的 b、d 符號和他自己的相反（第 107 行）；本站只用「死亡÷出生」的意思。人類腫瘤的這個機率原文沒有量。

## 圖 2　Sweep（T43、T29）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 1% 優勢就讓多樣性下降 | "The genetic diversity is markedly decreased (Fig. 4e), even with relatively small fitness advantages (s = 1%)." | T43 fulltext.md 第 17 行（Fig. 4 圖說旁的 Results 文字） | 模型（3D 空間） |
| 需要 turnover | "an important prerequisite for limiting heterogeneity is cell turnover in the tumour … In the absence of cell turnover, tumours are much more heterogeneous" | T43 同段 | 模型 |
| 只有搶空間的模型反覆 sweep | "can produce repeated clonal sweeps. The average number of truncal mutations … increases almost linearly with selection after s = 0.02" | T29 第 39 段 | 模型（預印本） |
| 無競爭模型沒有 sweep | "no clonal sweeps occur after tumour initiation." | T29 第 33 段 | 模型（預印本） |
| 早出現的適應支系把對手推向滅絕、成為 MRCA | "fit lineages which appear early enough in lesion growth … can drive competing lineages to extinction and become the MRCA of the entire tumour." | T29 fulltext.md 第 75 行（Model 2 段） | 模型（預印本） |
| 樹幹 3＋3 個突變 | 沒有原文數字 | — | 示意 |

狀態標「還在爭論」：sweep 的頻率取決於競爭假設（T29），人類腫瘤沒有直接量。

## 圖 3　測不到的小 clone（E1-10、T24、T21）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| nrpcc ≥ 10 只夠力偵測 CCF ≥ 30% | "focused on 1,705 genomes where our approach is powered to detect subclones encompassing more than 30% of tumor cells"；"including only tumors with nrpcc ≥ 10 … sufficiently powered to detect a subclone at a CCF ≥ 30%" | E1-10.txt 第 27、28 行 | 方法 benchmark＋PCAWG 實測 |
| CCF < 30% 的 subclone 漏 21% SNV | "In subclones with a CCF of less than 30%, an average 21% of SNVs are missed. These values reflect SNVs missed in detected subclones, not in subclones that remain undetected" | E1-10.txt 第 23 行 | PCAWG 實測（short read） |
| 兄弟是親子的 3.11 倍 | "two subclones are 3.11-fold more likely to have sibling than parent-child relationships (bootstrapped 95% confidence interval [1.71; 7.50])" | E1-10.txt 第 54 行 | 直接觀察（read phasing，haploid 區域） |
| 預期 read 數 = NRPCC × CCF，< 3 條叫不到 | "It defines the expected number of mutated reads at given CCF values, and given that (as a rule of thumb) mutation with Nmut < 3 are not being called" | T24 第 238 段（Box 2） | 推導（經驗法則） |
| NRPCC 10 ≈ 40× | "An NRPCC of 10 represents a read depth of ~40x in a diploid 50% purity tumor." | T24 第 21 段 | 推導 |
| 樹越深越低估 | "More algorithms underpredicted the number of subclones as the tree depth and the true subclone number increased" | T21 第 77 段 | 方法 benchmark（模擬真值） |
| 圖上 NRPCC 10、CCF 60%／8%、6 條／1 條 | 教學數字 | — | 示意；公式來自 T24 |

## 圖 4　一塊切片（T23、T46、T24）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 多區域 4.6 ± 2.4 vs 單區域 2.0 ± 0.9 | "4.6 ± 2.4 (mean ± SD) subclones were predicted with multi-region reconstructions while 2.0 ± 0.9 subclones were predicted with single-region reconstructions" | T23 第 48 段 | 直接比較（10 個前列腺癌，PhyloWGS 流程；PyClone 流程沒有差別，同段） |
| 單區域 clonal 只有 66.6% 仍是 clonal | "the majority of single-region clonal SNVs were truly clonal in multi-region reconstruction (66.6 ± 29.8%, mean ± SD)" | T23 第 57 段 | 直接比較（PhyloWGS 流程；PyClone 流程 91.4%） |
| > 70% subclonal SNV 只在一區 | "In each of the modes, over 70% of subclonal SSNVs were region-specific due to spatial constraints" | T46 fulltext.md 第 24 行 | 模型（3D） |
| 局部占優勢的 subclone 被當成 clonal | "Single-region bulk sequencing systematically underestimates the number of subclones and locally dominant subclones can be mistaken as clonal" | T24 第 186 段 | 綜述 |
| illusion of clonality 名稱 | "subclonal populations or mutations can appear clonal (Figure 2). This is called the illusion of clonality" | T24 第 16 段 | 綜述 |
| 腫瘤分區、星數 | 沒有原文 | — | 示意 |

## 圖 5　最大的 subclone 越大，越像樹幹（T48）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 準確度主要由最大 subclone 決定 | "The frequency of the largest sub-clone at diagnosis is the main factor determining the accuracy of truncal mutation estimation in structured tumours." | T48 Abstract Results | 模型＋推導 |
| n = 1 ÷ (1 − f)；f > 0.9 至少 10 塊 | "on average we need to sample n=1/(1−f) samples. This translates to at least 10 samples needed for a correct classification of clonal mutations for tumours with f>0.9." | T48 Results | 推導 |
| f < 0.1 時兩塊 > 98% | "two samples give a correct estimation with probability > 98% for tumours where the proportion of the largest sub-clonal mutation is below f=0.1" | T48 Results | 推導 |
| 中性假設 | "we assume all mutations to be neutral" | T48 Methods | — |
| 10 塊切片只有 1 塊沒有紫色 | 教學數字，對應 f = 0.9 的平均值 | — | 示意 |

## 圖 6　中性尾巴被當成 clone（T25、T21、T45、E1-02）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 低深度、低 purity 時尾巴被當成 subclone；< 90–100× | "low-depth sequencing and low purity data cause neutral tails to be under-sampled and likely to be mistaken for subclones … sequencing depth below 90x/100x and low purity prevents reliable subclonal reconstruction." | T25 第 11 段 | 模型（模擬 WGS） |
| PCAWG 45×、purity 65%，解析度不足 | "The median depth of coverage in this dataset was 45x, with median purity of 65%. According to our power analysis, data at this resolution are not suitable for reliable subclonal reconstruction" | T25 fulltext.md 第 59 行（第 27 段） | 再分析（作者的） |
| 系統性把尾巴叫成 subclone | "Standard analyses of these data therefore risk systematically mistaking neutral tails for subclonal clusters, thus inflating the complexity" | T25 第 31 段 | 作者推論 |
| > 64× 時尾巴讓 subclone 數變多 | "Their impact was observed at higher sequencing depths (>64×) where they tended to increase subclone number estimates" | T21 第 89 段 | 方法 benchmark |
| 中性下 subclonal 突變是 1／f 連續分布 | "mutations arising during a neutral expansion of a cancer accumulate following a 1/f power-law distribution" | T45 fulltext.md 第 50 行 | 模型 |
| 反對意見 | "Failure to reject the null hypothesis is not the same as proving it true"；"call tumors that fail it 'neutral' when they are merely those in which a weak test has failed to detect selection" | E1-02.txt（Tarabichi 2018） | 評論＋模擬 |
| 叫出 2 個假 subclone、排成一條線 | 原文沒有指定假 clone 的數目或排法 | — | 示意 |

## 圖 7　空間的運氣（T47）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 只有邊緣分裂（boundary driven growth） | "only cells close to the borders grow, leaving other cells 'imprisoned' inside the tumour mass … gene surfing" | T47 fulltext.md 第 53 行 | 模型 |
| 取樣偏差產生不對應天擇的突變群 | "In the case of boundary driven growth, sampling bias produces evident clusters that do not correspond to differently selected subclones in the tumour. This makes the reconstruction of the true clonal phylogeny and its evolutionary interpretation problematic." | T47 第 59 行 | 模型 |
| 突變群只由空間造成 | "subclonal clusters (e.g. punch 6 in Fig 2C-iii) are not differentially selected subclones, but the over-representation of alleles is solely induced by the spatial structure" | T47 第 55 行 | 模型（中性、邊緣成長） |
| 突變速率最高高估 10 倍 | "our inferred mutation rates are up to 10 times higher than the ground truth" | T47 第 55 行 | 模型 |
| 扇形大小、切片位置 | 原文 Fig 2C 有類似構圖，本圖重畫、比例是示意 | — | 示意 |

沒有標狀態：只有模型證據，原文沒有量人類腫瘤多常發生。

## 圖 8　分群出錯（T24、T28、T21）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 比例相近的兩支被合併 | "When two subclonal lineages show similar CPs, their VAF distributions may overlap. As a result, clustering algorithms will merge these lineages without further information (e.g. using additional samples)." | T24 第 52 段 | 綜述 |
| 高頻群其實是三群 | "Analysis of the primary tumor sample in isolation … suggests a simple organization consisting of a single subclone and a founding clone … simultaneous analysis of the relapse genome further dissects the apparently homogeneous highest-frequency cluster … into three distinct subpopulations" | T28 第 39 段 | 單一病例（AML 原發＋復發） |
| 合併或拆開節點的傾向 | "Algorithms differed … in their tendency to merge or split individual nodes (Supplementary Fig. 2d)." | T21 第 62 段 | 方法 benchmark |
| 拆開後的位置 | 正文沒有細節（只在 Supplementary Fig. 2d，沒讀） | — | 畫成虛線 |
| CCF 40%／35%、100%／90%、50% | 教學數字 | — | 示意 |

## 圖 9　不同軟體給不同 clone 數（T23）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| 293 個前列腺癌、16 條流程 | "We evaluate sixteen pipelines for reconstructing the evolutionary histories of 293 localized prostate cancers from single samples" | T23 第 1 段 | 直接比較 |
| 4 種突變偵測組合 | "SomaticSniper-Battenberg and MuTect-Battenberg … SomaticSniper-TITAN and MuTect-TITAN" | T23 第 19、21 段（Fig. 2 圖說） | — |
| 4 種演算法 | DPClust、PhyloWGS、PyClone、SciClone | T23 第 34 段 | — |
| 中位 7／16 同意；兩條平均差 1.1 ± 1.3 | "a median of 7/16 pipelines agreed on the number of subclones predicted … two randomly-selected successfully executed pipelines would differ by 1.1 ± 1.3 (mean ± SD)" | T23 第 22 段 | 直接比較 |
| SomaticSniper／Battenberg 偏少群，MuTect 偏多群 | "those incorporating SomaticSniper and Battenberg preferentially predicting homogenous cancer cell populations and those using MuTect tending to predict multiple populations" | T23 第 1 段 | 直接比較 |
| MuTect 多一個數量級 subclonal SNV | "its use was associated with the identification of an order of magnitude more subclonal SNVs, but similar numbers of clonal SNVs as with use of SomaticSniper." | T23 第 34 段 | 直接比較 |
| 16 格裡的數字 | 教學數字，只照「7 格相同」和偏向方向排 | — | 示意 |

注意：Liu 2020 的「subclone 數」把 clonal 節點也算一個（第 95 段：monoclonal 解只有一個 subclone，即 clonal node）。圖上寫「群」，不寫「subclone」。

## 圖 10　一關一關（E1-10、T24、T23）

| 元素 | 原文 | 位置 | 怎麼知道的 |
|---|---|---|---|
| PCAWG 兄弟／親子 3.11 倍 | 同圖 3 | E1-10.txt 第 54 行 | 直接觀察（phasing） |
| TRACERx 2.86 倍 | "where the odds are 2.86 (bootstrapped 95% confidence interval [1.93; 5.07]" | E1-10.txt 第 54 行 | TRACERx 多區域樹（Dentro 2021 的再分析） |
| 單區域系統性低估 | 同圖 4 | T24 第 186 段 | 綜述 |
| 單區域找到不到一半 | "the typical single-sample reconstruction identifies fewer than half of the subclones present in the tumour" | T23 第 48 段 | 直接比較 |
| 5 個階段、各階段 clone 數 | 把圖 1、4、3、8、6 的機制串起來；不是任何論文的資料 | — | 示意 |

## 沒有用的來源

- `research/tumor_evolution_processes_for_sim_2026-11-26.md` 的 §1（HG008）、§5（方案）照指示不用。§3 的 Jamal-Hanjani 2017「76%」沒有本機全文，不用；改用 T23 的直接比較。
- Bozic 2010、Lewinsohn 2023、demon README 在該文件標「subagent 擷取」，沒有核對，不用。
