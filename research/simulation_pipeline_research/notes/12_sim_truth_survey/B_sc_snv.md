# B 組：single-cell DNA（SNV 為主）建樹方法的模擬真值調查

調查日期：2026-11-20。範圍：SCITE、OncoNEM、SiFit、SCIΦ、SiCloneFit、SPhyR、PhISCS、B-SCITE（前 8 個，完整）；CellPhy、ScisTree2、Phertilizer、SIEVE／DelSIEVE（簡查）；BnpC（未查）。

**一句話結論：** 這 8 個方法的模擬器都只產生「cell × mutation 的 0/1（或 0/1/2）矩陣」加上一棵樹；只有 SCIΦ 產生 read count（mpileup），只有 PhISCS／B-SCITE 另產生 bulk read count。指標幾乎全部是「pair 層級」（ancestor-descendant／different-lineage／clustered pair、cell 間距離）或 RF；只有 SCITE 的 parent 錯誤數為 0、SPhyR 三個 recall 同時為 1 時能等於「整棵樹完全正確」，但兩篇都沒有報「完全正確的棵數比例」。和 haplotype 有關的真值：8 個方法都沒有 maternal／paternal 標籤；最接近的是 SCIΦ 的 ADO 落在哪一條 allele（mutant 或 reference）、B-SCITE 的 CNA 落在 variant copy 或 reference copy、SiFit／SiCloneFit 的 LOH／deletion 結果（0 或 2）。CellCoal（CellPhy、ScisTree2 用）是本組唯一能輸出真實 maternal／paternal haplotype（`true_hap`）的模擬器，但用它的論文都只評估 unphased genotype 與樹形。

證據標記：〔論文〕正文；〔補充〕Supplementary；〔程式〕`檔案:行號@commit`；〔推論〕。全文來源：Europe PMC fullTextXML 與 supplementaryFiles（下載在 `dl_sc/`），程式為淺 clone（在 `repos_sc/`，未放進 repo）。

---

## 總表

| 方法 | 模擬器 | 真值項目（模擬器輸出或論文用到） | 觀測 | 指標 | 證據層級 |
|---|---|---|---|---|---|
| SCITE 2016 | 自寫，**未公開**（repo 只有 `-t` 讀真值樹比對） | mutation tree（parent vector）、cell attachment、真 0/1 矩陣 | 0/1 矩陣＋FP／FN＋missing；doublet 實驗另做 | 錯 parent 的 mutation 數；Δd（BitPhylogeny 的 node-based shortest-path）；log-likelihood 差；β 估計 | 論文＋程式（比對函式） |
| OncoNEM 2016 | 自寫，**公開** `simulateData()`（R 套件） | clonal tree（igraph）、θ（mutation→clone）、clone 真 genotype、cell→clone | 0/1 矩陣＋FP／FN＋missing（編 2） | pairwise cell shortest-path distance；V-measure；mutation order accuracy；FPR／FNR 估計 | 論文＋程式 |
| SiFit 2017 | 自寫；只有編譯後 class 在 jar（`SimulateOrthogonalSCData`），無原始碼、無文件 | binary cell lineage tree（Newick）、真 ternary genotype（含 loss、LOH、deletion、recurrent）、doublet | ternary 矩陣＋FP／FN（每 cell β_c）＋missing＋doublet | RF（FP／FN／normalized RF）；β 估計 | 論文＋jar 檔名 |
| SCIΦ 2018 | 自寫，**公開**（`createSingleCellTree` C++＋`createMpileup.py`＋Snakemake） | cell lineage tree（dot）、mutation→node、mutation→cell（含 ADO 後的 allele 狀態碼）、homozygous、CN、loss／recurrence | **read count（mpileup）**，Pólya urn MDA 模型 | mutation calling recall／precision／F1；樹距離（cell 間 genotype 距離的均方根差） | 論文＋補充＋程式 |
| SiCloneFit 2019 | 自寫（沿用 SiFit 的 genotype 演化），**未公開原始碼** | clonal tree（Beta-splitting）、clone prevalence、cell→clone、真 ternary genotype、doublet | ternary 矩陣＋FP／FN＋missing＋doublet | ARI（無 doublet）、B-cubed F（有 doublet）；genotype Hamming error；pairwise cell shortest-path；α、β 估計；群數 | 論文＋補充 |
| SPhyR 2018* | `ms`（Hudson 2002）＋自寫 `simulate`／`perturb`，**公開** | k-Dollo tree（dot）、真矩陣 B*、帶 loss 狀態的 A 矩陣 | 0/1 矩陣＋FP／FN | 輸出矩陣 FPR／FNR；ancestral／incomparable／clustered pair recall；loss recall／precision | 論文＋程式 |
| PhISCS 2019 | 自寫（沿 Malikic 2015／2019），生成程式**未公開**；補充只附範例資料與指標程式 | clonal tree＋各 node frequency、mutation→node、cell→node、真 0/1 矩陣、bulk trueVAF | SC 0/1 矩陣（FP／FN／missing）＋**bulk read count** | MLTD／MLTSM、TPTED、RF | 論文＋補充＋補充程式 |
| B-SCITE 2019 | 自寫（沿 ddClone 策略），生成程式**未公開** | clonal tree、mutation→node、各 bulk sample 的 φ、真 0/1、doublet、CNA（區分 variant／reference copy）、ISA violation 類型 | SC 0/1＋FP／FN／NA＋doublet；**bulk read count** | V-measure、ARI（mutation 分群）；ancestor-descendant、different-lineage、co-clustering accuracy | 論文＋補充 |
| CellPhy 2022 | **CellCoal**（公開） | coalescent cell genealogy、真 genotype（可輸出 maternal／paternal haplotype） | 10 種 unphased genotype、read count、genotype likelihood、doublet | 1 − nRF | 論文；CellCoal 手冊 |
| ScisTree2 2025 | **CellCoal**（diploid ISM） | 同上 | read count → genotype 機率 | genotype accuracy、1 − nRF、AD F-score、DL F-score | 論文 |
| Phertilizer 2023 | 自寫，repo 內沒找到 | clonal tree、cell clustering、clonal genotype | 超低覆蓋 read count | SNV／cell 的 APR／IPR／CPR 與加權 accuracy、genotype similarity | 論文正文（附錄未讀） |
| SIEVE／DelSIEVE | CellCoal 系（NCI GSR 目錄列為 CellCoal 應用；細節在補充，未讀） | cell tree、SNV／deletion genotype（0/-、1/-、-）、ADO／LDO 事件 | read count | F1（variant、deletion、ADO／LDO）；BS distance、nRF | 論文正文 |
| BnpC 2020 | 未查 | — | — | — | — |

\* 任務清單寫 SPhyR 2019；實際是 El-Kebir 2018, Bioinformatics 34(17):i671, doi 10.1093/bioinformatics/bty589（PMC6153375）。方法清單 `fulltext.md` B 節沒有列 DOI。

---

## 模擬器之間的承襲

```
ms (Hudson 2002) ──────────────► SPhyR simulate/perturb（加 k-Dollo loss、FP/FN）

SCITE 模擬（未公開）            OncoNEM simulateData（公開，R）
  隨機 mutation tree + 均勻 attach   隨機 clonal tree + rich-get-richer cell 分配
          │                                 │
          └──── 兩者都被 SiFit、SiCloneFit、B-SCITE、PhISCS 當比較對象，但它們的模擬器沒被直接沿用

SiFit 模擬（jar 內 class，無原始碼）──► SiCloneFit（clone 樹改 Beta-splitting；
  binary 隨機樹 + Poisson 突變 + 遞迴/LOH/deletion        genotype 演化「同 SiFit」，補充 2.1.1.3）

ddClone (Salehi 2017) 的模擬策略 ──► B-SCITE（補充 A.1；Dirichlet 取樣偏差 λ）──► PhISCS（"similar approach as Malikic et al. 2019"）
  Malikic 2015 的樹拓撲列表 ─────────────────────────────────────────────┘

SCIΦ createSingleCellTree + createMpileup（公開）：獨立一支，唯一有 read count 層

CellCoal (Posada 2020) ──► CellPhy、ScisTree2；SIEVE/DelSIEVE（GSR 目錄）
```

- SiCloneFit 補充 2.1.1.3：「The simulation of recurrent mutations, deletions and LOH are performed in the same way as introduced in SiFit」；2.1.1.1：clone 分群「follows the steps introduced in [25]」〔補充〕。
- B-SCITE 正文：「we followed the simulation strategy employed in the original ddClone publication」〔論文：Performance assessment on simulated data〕。
- PhISCS 正文：「We use a similar approach for generating simulated data as in Malikic et al. (2019)」；補充：樹「randomly choosing one of the possible rooted tree topologies of size s (that were made available in (Malikic et al. 2015))」〔論文；補充〕。
- 任務提到的「PhISCS 的 simulator」：在 `sfu-compbio/PhISCS@50317fe` 與 Genome Res Supplemental_Code.zip 內沒找到生成程式；zip 只有範例輸出（`TEST.SC`、`TEST.SC.before_FP_FN_NA`、`TEST.bulk`、`TEST.tree`、`TEST.doublets`）與指標程式（`measures/`）〔程式〕。後續工具（trisicell 等）是否收了這個模擬器：本次沒查。
- 「SCITE 的模擬程式」：在 `cbg-ethz/SCITE@2016b31` 的檔案列表與關鍵字 `simulat` 下沒找到生成器；只有讀真值樹做比對的 `-t` 選項〔程式：README.md:104–109、findBestTrees.cpp:95–97〕。

---

## 1. SCITE（Jahn, Kuipers, Beerenwinkel 2016, Genome Biol 17:86, PMC4858868）

1. **模擬器：** 自寫，未公開。repo `cbg-ethz/SCITE@2016b31c` 沒有生成程式（檔案列表、關鍵字 `simulat`）〔程式〕。
2. **樹與設定：**「simulated random mutation trees with attachments uniformly」；n=20 mutation、最多 100 個 cell；另有 n=40、200 cell〔論文：Accuracy of tree inference〕。α=10⁻⁵；β∈{0.05,0.15,0.25}，每棵樹再乘 lognormal（sd 0.1）造成約 10% 誤設；missing 1%（另一組 1–60%）〔論文：Accuracy／The effect of missing data〕。doublet：最多 20 對 cell 取聯集〔論文：Doublet samples〕。沒有 read count 層；不違反 ISA（論文沒提 loss／recurrence 模擬）〔論文〕。clone 數：mutation tree 每個 node 一個 mutation，沒有 clone 概念〔推論〕。
3. **真值：** mutation tree（parent vector）、cell attachment、無雜訊 0/1 矩陣（「added noise to the perfect data」）、真 β*〔論文〕。程式只讀 GraphViz 真值樹轉 parent vector〔程式：findBestTrees.cpp:97@2016b31〕。
4. **觀測：** 0/1 矩陣（含 missing）。
5. **指標：**
   - 錯 parent 數：「counting how often a node has the wrong parent」，ML 樹的不可識別鏈取最接近真值的排序〔論文〕。程式 `getSimpleDistance`：逐 mutation 比 parent，不同就 +1〔程式：mcmc.cpp:255–263@2016b31〕。用到 mutation tree 真值。值 0 ＝ mutation tree 完全正確，但論文報平均距離，不報完全正確比例〔論文 Fig. 5〕。
   - Δd：BitPhylogeny 的 consensus node-based shortest path distance，cell 間距離 ＝ 差異 mutation 數，取絕對差平均〔論文：Comparison with BitPhylogeny〕。用到 mutation tree＋cell attachment。
   - log-likelihood 差（推論樹 − 真樹）〔論文〕；β 的 MAP 與真值相關〔論文 Fig. 4〕。
6. **真實資料：** JAK2-negative MPN（58 cell）、ccRCC（17 cell）、ER+ 乳癌（47 cell），沒有真值，只和其他方法的樹比〔論文〕。
7. **haplotype／allele：** 模擬沒有。真實資料用 ternary（het／hom），論文把 hom 解釋成 ADO 或 LOH〔論文：JAK2〕，模擬不產生。

## 2. OncoNEM（Ross, Markowetz 2016, Genome Biol 17:69, PMC4832472）

1. **模擬器：** 自寫，公開。`oncoNEM` R 套件 `simulateData()`（bitbucket `edith_ross/onconem@76f7122`）〔程式：R/oncoNEM.R:1005〕。
2. **樹與設定：** clone 1 為 root；其餘 clone 逐一挑「非 root、已在樹上」的 node 當 parent（均勻）。unobserved clone：從有 ≥2 個 child 的 node 中選。每個 observed clone 先給 1 個 cell，其餘 cell 依 clone 大小比例分配（rich-get-richer）〔論文：Simulating clonal lineage trees〕。預設 20 cell、200 site、10 clone、FPR 0.2、FNR 0.1、missing 20%；變動 clone 數、unobserved clone 數等，每組 5 重複〔論文 Fig. 5 圖說〕。每個 site 的 θ 從非 root node 均勻選〔論文〕。無 doublet、無 read count、不違反 ISA〔論文〕。`N.normalContam` 參數可加正常細胞〔程式：R/oncoNEM.R:964–965〕。
3. **真值：**`simulateData` 回傳 `theta`（mutation→clone）、`gtyp`（clone × mutation 真 genotype）、`g`（igraph 樹）、`clones`（clone→cell）、`FPR`、`FNR`、`FPR.effective`、`N.fp`、`N.fn`〔程式：R/oncoNEM.R:984–999〕。
4. **觀測：**`Data`：site × cell 0/1，missing 編為 2〔程式：R/oncoNEM.R:985–986, 1002〕。若某 site 全無 1，補一個 FP〔論文〕。
5. **指標：**
   - pairwise cell shortest-path distance：root 加一個虛擬 cell 0；每對 cell 在兩棵樹中的 clone 間邊數，取絕對差總和〔論文 Eq. 12〕；程式 `treeDistance`〔程式：R/oncoNEM.R:714〕。用到樹＋cell→clone。值 0 ＝ 樹形與 cell 歸屬一致〔推論〕。
   - V-measure（cell 分群）〔論文；程式：R/oncoNEM.R:1607〕。用 cell→clone。
   - mutation order accuracy：ancestor 對、mutually exclusive 對兩個比例的平均（只算不同 cluster 的 mutation）〔論文〕。用 θ＋樹。
   - FPR／FNR 估計 vs 真值〔論文 Fig. 3〕。
6. **真實資料：** 膀胱癌（Li 2012）、ET（Hou 2012）；另移除 LOH 區 SNV 看樹是否穩定〔論文〕。
7. **haplotype／allele：** 沒有。

## 3. SiFit（Zafar et al. 2017, Genome Biol 18:178, PMC5606061）

1. **模擬器：** 自寫。公開 repo（bitbucket `hamimzafar/sifit@9dc3774`）只有 `SiFit.jar`、範例資料與真值樹；jar 內有 `SiFit/SimulateOrthogonalSCData.class`、`SiFit/objects/FormDoublets.class`，但無原始碼與使用說明〔程式：`unzip -l SiFit.jar`〕。Zenodo 10.5281/zenodo.847774 為論文版本〔論文〕。
2. **樹與設定：** 遞迴隨機切分 cell 集合產生 binary 樹；每條 branch 突變 site 數 ~ Poisson(t×n)；root 全 0；0→1 新突變；recurrent 機率 r（0→1 平行或 1→0 back mutation）；LOH 機率 ω（1→0 或 2 各半）；deletion 機率 d（het 變 0 或 2；hom alt 變 1）〔論文：Evolution of single-cell sequences〕。m∈{50,100,200}、n∈{200,400,600}、doublet δ∈{0,0.05,0.1}，每組 10 棵〔論文：Accuracy of phylogeny inference〕。FN：每 cell β_c ~ N(0.2, 0.02)；FP α=0.01（0→1）；missing 10%、25%〔論文〕。違反 ISA：有（loss、recurrence、back mutation）。無 read count。
3. **真值：** 真 binary cell tree（Newick；範例 `exampleFiles/Tree_20cells.newick`）、真 ternary genotype 矩陣〔論文；程式 README:27〕。doublet 身分在評估時用來「removed from both true tree and inferred tree」〔論文〕，所以有 doublet 標籤〔推論〕。
4. **觀測：** ternary 0/1/2 矩陣＋missing＋doublet（⊕ 運算合併，Table 1）。
5. **指標：** RF：FN distance ＝ |C(Tt)\C(Ti)|/|C(Tt)|，FP distance ＝ |C(Ti)\C(Tt)|/|C(Ti)|，RF ＝ 兩者平均（normalized）〔論文：Tree inference error metric〕。用到 cell tree 真值。doublet 資料兩種算法：去掉 doublet 後算、或不分〔論文〕。RF=0 ＝ 拓撲完全正確，論文報平均 ± sd，不報完全正確比例〔論文 Fig. 1〕；正文說 n=600 時「found either the true tree topology or a near-perfect tree topology for most of the data sets」〔論文〕。β 估計相關係數 0.9843〔論文 Fig. 4〕。
6. **真實資料：** 非遺傳性大腸癌 polyp（Wu 2016）、轉移大腸癌（Leung 2017），無真值〔論文〕。
7. **haplotype／allele：** 只有 genotype 層的 0/1/2；LOH／deletion「either of the copies」決定結果是 0 或 2〔論文〕，但不輸出哪條 haplotype。

## 4. SCIΦ／SCIPhI（Singer et al. 2018, Nat Commun 9:5095, PMC6279798）

1. **模擬器：** 自寫，公開。`cbg-ethz/SCIPhI@34975f7`：`src/createSingleCellSeqTree.cpp`（編譯成 `createSingleCellTree`）＋`benchmark/createMpileup.py`＋`benchmark/createSimulationDataSets*.snake`〔程式：benchmark/tools.py:2,6〕。
2. **樹與設定：** 隨機 binary cell lineage tree，100 個 mutation 放在 edge；每個 mutation 至少在 2 個 cell〔論文：Simulation of ground truth datasets〕；程式用 `-nml`（不放在 leaf）〔程式：createSimulationDataSets.snake:60–74〕。ADO：比例 μ 的 mutated entry 一半變 wt、一半變 hom alt〔論文〕；程式把 het 改成碼 2（「1 chrom reference」）或 3（「1 chrom mut」）〔程式：createSingleCellSeqTree.cpp:503–512@34975f7〕。homozygous（`-clbm`）、CN（`-cpn`，多出 wt copy）、recurrent（`-nrm`，不同 lineage）、loss（`-nlm`，同 lineage）〔程式：同檔 95–100, 250–267, 349–379〕。coverage：1 Mb 人工參考、~1000 bp segment，NB(mean 25, var 50)，10% segment coverage 0〔論文〕。MDA：Pólya urn，het 的兩條 allele 初始各 1，copy 錯誤率 5×10⁻⁷，定序錯誤 10⁻³〔論文〕。50 重複〔論文〕。違反 ISA：補充 H 有測〔補充〕。
3. **真值：**`art_tree_mut2sample.tsv`（cell × position，含 ADO 碼）、`art_tree_structure.dot`、`art_tree_simple_structure.dot`、`_mutations.tsv`〔程式：同檔 119–127, 530–541, 600–659〕。宣告了 `_mut2sample_noDropOuts.tsv` 但 main 只寫含 ADO 的版本〔程式：同檔 122–123, 691–702〕〔推論：無 ADO 前的 genotype 檔沒有輸出〕。
4. **觀測：**`combined.mpileup`（每 cell 的鹼基計數）＋參考 fasta〔程式：createSimulationDataSets.snake:98–120〕。無 BAM（mpileup 直接產生）〔程式〕。
5. **指標：**
   - mutation calling：recall、precision、F1（對 `art_tree_mut2sample.tsv`）〔論文 Fig. 2–3；程式：snake 277–295、compare2GroundTruth.py〕。
   - 樹距離（補充 I）：每對 cell 在真值（0/1）與推論（posterior 機率）各算 genotype 距離向量，取平方差平均，再對所有 cell pair 取均方根〔補充 I；程式：computeTreeDistanceGT.py:11–29, 77, 88–92〕。和隨機樹距離比〔補充 Fig. 7〕。用到 mutation→cell 真值；不直接比拓撲〔推論〕。
   - 另有 `computeTreeDistance.py`：clade 標籤集合的對稱差，但 `tools.py:22` 指向的是 `computeTreeDistanceGT.py`〔程式〕。
6. **真實資料：** 乳癌 16 cell、ALL 255 cell、HGSOC 370 cell；isogenic fibroblast 19 cell 用 bulk 定 calling 真值〔論文；補充 J〕。
7. **haplotype／allele：** 有 allele 層：真值檔記 ADO 後剩下的是 reference 還是 mutant allele（碼 2／3），Pólya urn 對兩條同源 allele 分別擴增〔論文；程式〕。沒有 maternal／paternal 標籤〔程式：關鍵字 maternal／paternal 在該檔沒找到〕。

## 5. SiCloneFit（Zafar et al. 2019, Genome Res 29:1847, PMC6836738）

1. **模擬器：** 自寫，原始碼未公開。bitbucket `hamimzafar/siclonefit@7492d9c` 與 Supplemental_Code.zip 只有 `SiCloneFiTComplete.jar` 與 posterior 摘要腳本〔程式〕。
2. **樹與設定：** clone prevalence：Φtrue ~ Beta，Φobs ~ Dir(λ, Φtrue)，cell 數 ~ Mult(Φobs)〔補充 2.1.1.1〕。clonal tree：Beta-splitting（αT=βT≈−1 → linear；10⁷ → branching），branch length 取 prior〔補充 2.1.1.2〕。clone genotype：同 SiFit（Poisson 突變、recurrent r、LOH ω、deletion d）〔補充 2.1.1.3〕。doublet：比例 δ，co-trapped cell 從任意 clone 均勻選〔補充 2.1.1.4.1〕。例：100 cell、K=10、n∈{50,100}，每組 10 份〔論文 Fig. 2〕；另有 neutral evolution（Williams 2016 1/f）〔論文〕。違反 ISA：有。無 read count。
3. **真值：** clonal tree、Φtrue／Φobs、cell→clone、clone genotype → cell 真 genotype、doublet 身分、α、β〔補充〕。
4. **觀測：** ternary 矩陣＋FP／FN（同 SiFit）＋missing＋doublet〔補充 2.1.1.4〕。
5. **指標：** ARI（無 doublet）、B-cubed F（有 doublet）；genotype error ＝ 每 cell 每 site 平均 Hamming；tree error ＝ pairwise cell shortest-path（OncoNEM 定義）〔論文：Benchmarking〕；α、β 估計相關 0.998／0.992；推論群數 vs 真群數〔論文〕。
6. **真實資料：** Leung 2017 CRC1（178 cell）、CRC2（182 cell）；HGSOC 370 cell 比對 SCG 的 doublet 判定（無真值）〔論文〕。
7. **haplotype／allele：** 同 SiFit，只有 0/1/2。

## 6. SPhyR（El-Kebir 2018, Bioinformatics 34:i671, PMC6153375）

1. **模擬器：**`ms`（Hudson 2002，recombination 0）產生 perfect phylogeny；自寫 `simulate`（加 loss）、`perturb`（加 FP／FN）；公開於 `elkebir-group/SPhyR@a3b0ebe`〔論文 4.1；程式：data/README.md、data/*/generate.sh〕。
2. **樹與設定：** m、n∈{25,50,100}（loss 階段到 250）；loss 率 λ∈{0.1,0.2,0.4}，每 character 最多 k∈{1,2,3} 次 loss，pre-order 走訪逐 edge 加 loss〔論文 4.1；程式：data/k_dollo/generate.sh〕。比較實驗：m=n=50、k=1、α*=0.001、β*=0.2，共 60 份〔論文 4.2〕。無 doublet、無 missing（perturb 只加 FP／FN）〔論文；程式：src/perturbmain.cpp:14–44〕。違反 ISA：loss（k-Dollo）；不做 parallel evolution〔論文〕。
3. **真值：** 真 tree T*（`.dot`）、真 0/1 矩陣 B*（`.B`）、含 loss 狀態的矩陣 A（`.A`）〔程式：src/simulatemain.cpp:53–75@a3b0ebe〕。
4. **觀測：** 0/1 矩陣 D。
5. **指標：** 輸出矩陣 B 對 B* 的 FPR、FNR；ancestral pair recall |A(T)∩A(T*)|/|A(T*)|、incomparable pair recall、clustered pair recall（以 character state 對計）〔論文 4.2、Fig. 3e〕。論文明寫：三者都為 1 時 T 與 T*（限 internal node）相同〔論文〕。程式另算 RF、loss recall／precision／F1、taxa／character 分群 RI〔程式：src/analyzemain.cpp:124–158〕。
6. **真實資料：** Leung 2017 CRC1（178 cell × 16 SNV），比 likelihood 與 metastatic clade 的 cell 採樣部位〔論文 4.3〕。
7. **haplotype／allele：** 沒有。

## 7. PhISCS（Malikic et al. 2019, Genome Res 29:1860, PMC6836735；含 bulk 選項）

1. **模擬器：** 自寫，沿 Malikic 2015、2019（B-SCITE）〔論文；補充〕。生成程式未公開：repo `sfu-compbio/PhISCS@50317fe` 與補充 zip 只有範例資料與指標程式〔程式〕。
2. **樹與設定：** 從 Malikic 2015 提供的所有 rooted 拓撲中隨機選 size s∈{4,7,10}；f_i ＝ 0.05 ＋ (1−0.05s)·x_i/Σx（最小 5%）；40 mutation 分到非 root node（每 node ≥1）；只有 diploid het SNV〔補充〕。SC：從 s−1 個 cancer 群依 frequency 抽 100 cell；missing 0.10（正文寫 0.05）、FP 0.0001、FN 0.15／0.25〔補充；論文〕。ISA violation：把 mutation 再放到另一 node，可能是 recurrence 或 loss，1 或 2 個；共 180 份〔補充〕。bulk：Binomial(t, h/2)，t=10,000× 或 5,000×；多 sample 時 frequency 獨立重抽〔補充〕。CNA：3/40 SNV 落在 clonal gain 1 或 2 copy 的區域〔補充〕。doublet：範例有 `TEST.doublets`，正文模擬沒寫 doublet 率〔程式；論文〕。
3. **真值（範例檔）：**`TEST.tree`（node、parent、frequencies、mutIDs）；`TEST.bulk` INFO 欄 `trueNode`、`trueVAF`；`TEST.SC.before_FP_FN_NA`（真 0/1）；`TEST.doublets`（每 cell 一個 node ID，−1 為 root）〔程式：Supplemental_Code/example of simulated data/〕。
4. **觀測：**`TEST.SC`（0/1，missing 編 3）；`TEST.bulk`（MutantCount、ReferenceCount）〔程式〕。
5. **指標：** MLTD 與其對偶 MLTSM（最大共同樹大小，除以較大 mutation 數）；TPTED（multi-label 拆成 path 後的 TED）；RF（轉 cell lineage tree）〔論文；補充〕。計算 MLTD／MLTSM 前，移除推論樹刪掉的 mutation 和真樹中違反 ISA 的 mutation〔補充〕。MLTD=0 ＝ 樹相同（扣掉這些 mutation 後）〔推論〕；論文報平均，不報完全正確比例。
6. **真實資料：** 大腸癌肝轉移（Leung）、兒童 ALL（Gawad）〔論文〕。
7. **haplotype／allele：** 沒有。CNA gain 只「adjust success probability for variant reads」，沒寫 gain 的是哪個 copy〔補充〕。

## 8. B-SCITE（Malikic et al. 2019, Nat Commun 10:2750, PMC6588593）

1. **模擬器：** 自寫，沿 ddClone 策略；生成程式未公開（`smalikic/B-SCITE@ac520e1` 只有推論程式、VAF 分群 R 套件、範例）〔論文；程式〕。
2. **樹與設定：** 每個 s∈{5,9} 隨機產生 100 棵 clonal tree（另有 s∈{19,39}、100 mutation）；50 mutation 分到非 root node（每 node ≥1）；φ 下限 0.02〔補充 A.1〕。bulk：Binomial(t, y/2)，t=10,000〔補充；論文 Fig. 3〕。SC：Ψobs ~ Dir(λΨ) 加取樣偏差，有放回抽 m 個 genotype；doublet 率 δ（聯集）；FP α=10⁻⁵、FN β*=e^z·β（z ~ N(0,0.1)）、NA 0.05〔補充 A.1〕。CNA：機率 p∈{0.1,0.3,0.5}，事件 (e,f) ∈{(0,−1),(0,1),(−1,0),(1,0)}，e、f 分別是 variant copy 與 reference copy 的變化；loss of variant copy 會讓下游 clone 的 SC genotype 改為 0〔補充 CNA〕。ISA violation：deletion（權重 0.7）、LOH（0.2）、parallel（0.1），最多 5 個〔補充〕。多 bulk sample：最多 4 個〔論文〕。
3. **真值：** clonal tree（ancestry matrix A_T）、mutation→node N_T、各 bulk sample φ、Ψobs、真 0/1 SC genotype、doublet、CNA 事件與受影響 copy、ISA violation 類型〔補充〕。
4. **觀測：** SC 0/1（含 NA、doublet）；bulk variant／total read count〔補充〕。
5. **指標：**
   - V-measure、ARI：以 mutation 分群（每個 clone 首次出現的 mutation 為一群）〔論文〕。
   - Ancestor-descendant accuracy：真樹中有祖先關係的 mutation 對，推論樹保留的比例〔補充 A.2〕。
   - Different-lineage accuracy：真樹中不同 lineage 的 mutation 對，推論保留的比例〔補充 A.2〕。
   - Co-clustering accuracy：真樹同 node 的 mutation 對；若推論中不同 lineage 記 0，否則記 q/p（路徑上同源 mutation 比例）〔補充 A.2〕。
   - 違反 ISA 的 mutation 不計〔補充 A.2〕。三者都是 pair 層級，不報完全正確樹比例。
6. **真實資料：** ALL、TNBC、CRC（無真值）〔論文〕。
7. **haplotype／allele：** 有 allele 層真值：CNA 區分 variant copy 與 reference copy〔補充〕。沒有 maternal／paternal 標籤。

---

## 9–13 簡查（只讀正文，補充未讀）

### CellPhy（Kozlov et al. 2022, Genome Biol 23:37, PMC8790911）
- 模擬器：CellCoal〔論文：Simulation of genealogies and genotypes〕。論文沒寫 CellCoal 版本（在全文搜 version 沒找到）；本次讀的 CellCoal 是 `dapogon/cellcoal@9edd973`（v2.x），不是論文當時版本。
- 設定：coalescent，exponential growth 1×10⁻⁴、N=10,000，branch 乘 Gamma 因子；6 個情境，40–1000 cell、1000–50,000 site；ISM／finite-site（GTnR＋Γ）／trinucleotide signature；1–3 直接加 ADO 與 genotype error，4–6 先產生 read count（5x、30x、100x）與 genotype likelihood；情境 5 有 doublet〔論文〕。
- 觀測：unphased 10 種 genotype、read count、GL；給其他工具時轉 ternary〔論文〕。
- 指標：1 − nRF〔論文：Evaluation of phylogenetic accuracy〕。
- haplotype：CellCoal 能輸出 `true_hap`（真 maternal／paternal haplotype，選項 Y）與 `snv_hap`（選項 2）〔CellCoal 手冊 v2.0 第 1177–1233 行〕；diploid ISM 下突變只發生在 maternal 或 paternal 其中之一〔手冊第 543–547 行〕。CellPhy 明寫「We simulated unphased genotypes」，評估不用 haplotype〔論文〕。
- 真實資料：CRC24 等 4 組〔論文〕。

### ScisTree2（2025, Genome Res, PMC12667710）
- 模擬器：CellCoal，diploid ISM；200 cell、5n site、ADO 0.2、seq error 0.01、10x；50 重複；另有 FS 混合比例實驗（補充 S9）〔論文〕。程式與資料：Zenodo 15620911〔論文〕。
- 指標：genotype accuracy、tree accuracy（1 − nRF）、AD F-score、DL F-score〔論文：Simulated data〕。

### Phertilizer（Weber et al. 2023, PLoS CB, PMC10593221）
- 超低覆蓋 scDNA-seq：k∈{5,9} node、1000／2000 cell、5000–15000 SNV、0.01–0.1×，各 10 份〔論文：Simulation study〕。細節在 S1 Appendix B.1（未讀）。`elkebir-group/phertilizer@bd54cb6` 沒找到模擬程式（檔案列表）〔程式〕。
- 指標：SNV 與 cell 的 APR／IPR／CPR（引 SPhyR 定義）、三者加權 accuracy、genotype similarity（1 − normalized Hamming）〔論文〕。

### SIEVE（2022）／DelSIEVE（2025, Genome Biol, PMC12376439）
- SIEVE 全文下載失敗（Europe PMC 回 3 KB）。NCI GSR 目錄把 SIEVE 列為 CellCoal 的應用〔網頁：surveillance.cancer.gov GSR CellCoal〕；本次沒讀 SIEVE 補充，模擬器是否改版：未確認。
- DelSIEVE：模擬設計在 Additional file 1（未讀）。正文顯示真值含 deletion 類型（1/−、0/−、−）、ADO 與 LDO 事件，指標為 F1、BS distance、nRF〔論文：DelSIEVE accurately calls deletions／estimates accurate cell phylogenies〕。0/− 與 1/− 等於記錄「剩下的是哪條 allele」〔推論〕。

### BnpC（2020）
- 全文下載失敗，未查。

---

## 對本研究（haploclone）的對照

〔推論〕以下是從上面整理出的觀察，不是論文主張。

1. **樹完全正確率：** 8 篇都沒報「完全重建正確的樹佔幾成」。可以由指標推出的只有：SCITE parent 錯誤 0、SPhyR 三個 recall 都是 1、SiFit RF 0、PhISCS MLTD 0、OncoNEM shortest-path 0。報告時可以照這些指標，但要另外算「為 0 的比例」。
2. **pair 層級指標普遍：** ancestor-descendant、different-lineage、clustered／co-clustering 是 B-SCITE、SPhyR、Phertilizer、ScisTree2 共用的。這和 bulk 的 MP3 類似，都是 pair 分數，會掩蓋 clone 拆錯（和本研究 11-14 的觀察一致）。
3. **HP 真值：** 本組沒有方法的模擬器輸出「SNV 在 HP1 或 HP2」並用在指標上。CellCoal 能輸出 maternal／paternal 但沒人拿來評估。SCIΦ 的 ADO allele 碼、B-SCITE 的 variant／reference copy、DelSIEVE 的 0/− vs 1/− 是 allele 層，不是 haplotype 層。
4. **read count 層：** 只有 SCIΦ、CellCoal 系、Phertilizer 有；SCIΦ 的 Pólya urn 是每條同源 allele 分開擴增。

## 沒查到或未讀

- SCITE、SiFit、SiCloneFit、PhISCS、B-SCITE 的生成程式原始碼：在上列 repo 與補充 zip 沒找到。
- SCITE Additional file 1、OncoNEM Additional file 1、SiFit Additional file 1、Phertilizer S1 Appendix、DelSIEVE Additional file 1、SIEVE 全文、BnpC 全文：未讀。
- CellPhy 用的 CellCoal 版本：論文沒寫。
- PhISCS 模擬器是否收進後續工具（如 trisicell）：未查。
