# A 組：bulk SNV（＋CN）clone tree 方法的模擬真值與評估指標

調查日：2026-11-20。研究問題：各方法論文用模擬器產生了哪些真值與觀測，每項真值被哪個指標用到。

## 讀法與證據層級

- 〔論文〕＝論文原文（全文來源寫在各節）。〔程式〕＝`檔案:行號@commit`。〔實測〕＝我在本次或先前調查實際列出／讀出的檔案。〔推論〕＝我的分析。〔本機筆記〕＝`research/simulation_pipeline_research/notes/` 已寫的結果（它們本身附了來源；本表沿用，沒重做）。
- 下載與暫存檔都在 `scratchpad/sim_truth_survey/dl_bulk/`（全文抽出的 `.txt`、CALDER／CITUP／PICTograph 的程式片段、Orchard `simulated.zip`）。沒有寫進 repo。
- 全文取得情況：Pairtree、Orchard、PhyloWGS、LICHeE、CALDER、DeCiFer 用 PMC 全文 XML；Canopy、PICTograph 用 PMC HTML；CONIPHER 用 UCL Discovery 的 author accepted manuscript（AAM，含審稿註解，**沒有** Supplementary Methods 4）；PhyClone、SPRUCE、TUSV-ext 用本機 `research/literature/papers/` 的 `fulltext.md`。**CITUP 只讀摘要**（OUP 頁面擋下載，PMC 無全文），其餘靠 GitHub 程式。
- 補充資料（SI）大多沒讀。凡是靠「補充資料」才有的細節，都標「未讀 SI」。

## 總表

縮寫：T＝tree topology（parent／edge list）；A＝突變→clone 指派；P＝每個 clone 在每個 sample 的比例（clonal prevalence η／U）；F＝cellular prevalence／CCF／subclonal frequency（φ）；CN＝copy number；m＝multiplicity；L＝mutation loss 標記；N＝noise／garbage 標記；ph＝SNV 所在 allele（phase）。

| 方法 | 模擬器 | 真值項目 | 觀測 | 指標（用到的真值） | 證據層級 |
|---|---|---|---|---|---|
| PhyClone 2025 | 自寫 FS-CRP＋TSSB（生成程式未公開，只有測試用 `fscrp.py`）；借用 Pairtree（pearsim）、CONIPHER（TRACERx_simulation_tool）資料 | T、A、P、F；per-SNV per-sample major/minor CN、genotype g_n/g_r/g_v、mu、L（loss_dict）、chrom；CONIPHER 組另有 allele-specific CN、MUT_CN、purity、N | ref/alt 計數＋CN＋purity（真值） | V-measure（A）；AD F-score（T＋A）；LPR（F 真值＋計數）；RRE（F 真值→列舉樹→pairwise 關係） | 論文全文＋程式＋本機資料 |
| Pairtree 2022 | 自寫 pearsim（公開，`0b9b249` 是實際用版） | T（parent 向量）、A（clusters）、η、φ、`ssm_phases`、CNA 事件、allele CN（576 份 C=0）、garbage 標記 | var/total reads、var_read_prob=0.5 | VAF reconstruction loss＝LPR（φ 真值）；relationship reconstruction error（φ 真值→列舉樹→Pairs Tensor JSD）；正確 parent 比例（SI，未讀） | 論文全文＋程式 |
| Orchard 2024 | 借用 pearsim（作者自跑 90 份，K=M） | 同 pearsim（mutation tree：每 node 1 個突變） | 同 pearsim | LPR（F 真值）；relationship reconstruction loss（F 真值→列舉 genotype matrix）；B-ALL 上 ARI（專家 cluster） | 論文全文＋資料檔名 |
| CONIPHER 2023/24 | 借用 TRACERx_simulation_tool（公開，Zaccaria lab） | T（edges，含每 edge 的 SNV／CNA／WGD 數）、A、clone 比例（含 normal）、TRUE_CCF、TRUE_DCF、TRUE_VAF、MUT_CN、CN_A/CN_B（fractional）、CN_PREVALENCE、PURITY、PLOIDY、N、每位點事件（`_events.tsv`）、CHR/POS | REF/VAR_COUNT、DEPTH（Poisson，隨 CN）＋真值 CN／purity | ARI（A）；mutation descendant accuracy（T＋A）；presence precision（F 真值→cluster 有無）；truncal sensitivity（T 的 trunk＋A）；noisy cluster sensitivity（N）；run success | AAM 全文＋程式；SI 未讀 |
| PICTograph 2022 | 自寫，「沿用 SCHISM 的做法」；生成程式未在 repo（`R/simulation.R` 是另一套） | T、A、cluster CCF（每 sample）、K、purity；CN 全 diploid | 計數（Beta 擾動 VAF→Binomial） | K 誤差（K）；兩個方向的 CCF divergence（F）；pairwise 祖先關係正確比例（T＋A） | 論文全文；程式只確認 repo 無生成器 |
| CALDER 2019 | 改寫 El-Kebir 2018 agent-based branching sim（公開 `branching-sim/branchsim.py`） | mutation tree（edges）、每 sample 真實 VAF（trueF＝prevalence/2N）、細胞層 genotype 計數（程式內） | ref/var 計數（Poisson 深度 200） | tree error（4 類 pairwise 關係混淆矩陣，T＋A）；presence-absence error（trueF） | 論文全文＋程式 |
| PhyloWGS 2015 | 自寫，手寫固定 φ（Table 3）；生成程式未公開 | 群數、A、φ；CNV 例另有 CN | ref/alt 計數 | 群數差（K）；co-clustering AUPRC（A） | 論文全文 |
| Canopy 2016 | 自寫，手寫固定樹與 P（SI Table S4）；未公開生成程式 | Z（突變×clone 0/1）、P（clone×sample）、CNA 的 major/minor CN、SNA–CNA phase／順序（重疊例） | X（總深度，multinomial）、R（突變讀數）、W_M/W_m（CN 加高斯雜訊） | Z 錯標比例（T＋A 合併）；P 的 RMSE（P）；clustering purity（A） | 論文全文；SI 未讀 |
| LICHeE 2015 | 自寫 cell lineage simulator（**未在 `viq854/lichee@26c2a70` 找到**） | 細胞族群樹、每 SNV 的位置**與 haplotype**、CNV（arm＋haplotype）、各 sample 細胞組成、正常細胞比例 | VAF（Binomial 抽樣後的頻率） | SNV 呈現模式敏感度（A＋presence）；AD／AD-Ord／AD-Corr／AD→Sib／Sib-Corr／Sib→AD（T＋A） | 論文全文 |
| CITUP 2016 | 自寫（公開 `src/generatingInput.cpp`） | 樹 index、clone 頻率 α、cellular freq q、突變位置 | 頻率＋高斯誤差（無 read 數） | 錯放突變數（A）；平均頻率誤差（q）；未保留 edge 數（T）；**correct_tree**（整棵樹完全正確） | **只讀摘要**＋程式 |
| SPRUCE 2016 | 自寫（公開 `raphael-group/spruce` 含 `data/sims/` 輸入檔） | 多狀態完美演化樹（state (x,y,z)：兩條 allele CN＋突變 copy 數）、U、F、CN 比例 μ | VAF 信賴區間（由 Poisson／Binomial 計數算）＋真值 μ | 解空間大小（F）；concordance／recall＝真樹 edge 被找回比例（T） | 本機 arXiv＋SI；正式版主文未讀 |
| TUSV-ext 2022 | 自寫（模擬資料公開於 repo `simulation_data/`，生成程式未在 repo） | T（`T.dot`）、U、C（clone 的 breakpoint／SNV copy 數＋兩 allele segment CN）、B（突變存在矩陣）、F、W | per-sample VCF（read count） | C、U 的 RMSE（C、U）；normalized RF（T）；co-clustering AP（A）；clone 數相對誤差（K） | 本機全文＋repo 檔名 |
| DeCiFer 2021（不出樹） | 自寫（生成程式在 `decifer`、`decifer-data` 都沒找到） | 樹（k+4 節點）、A、每 SNV genotype (x,y,m)、segment CN、clone 比例、DCF／CCF、purity | 計數（Poisson 深度＋Binomial）＋真值 CN 比例 | cell fraction error（DCF／CCF）；ARI（A）；群數（k） | 論文全文 |

## 1. PhyClone（Hurtado et al. 2025, Bioinformatics, doi 10.1093/bioinformatics/btaf344）

來源：本機 `M01_phyclone_2025/fulltext.md`、`supplement.txt`；本機筆記 01／02／03／05。

1. **模擬器**
   - FS-CRP Loss、TSSB-Low／High：作者自寫。repo 只有測試用的 `phyclone/tests/utilities/fscrp.py`、`sim_data_on_tree.py`（`Roth-Lab/PhyClone@2738324`）。loss 步驟、TSSB 生成、寫檔程式都沒公開〔本機筆記 02 §4.7、05「TSSB」〕。
   - Pairtree 資料：直接用 Wintersinger 2022 已發表的 576 份〔論文 §2.4.1.3, L328–340〕。
   - CONIPHER 資料：直接用 Grigoriadis 的 Zenodo 10048165 資料各 150 份〔論文 §2.4.1.4, L342–347〕；轉換程式未公開〔本機筆記 05〕。
   - Copy Number Error：作者擾動 CONIPHER No-noise 的 CN，程式未公開〔本機筆記 05〕。
2. **樹與設定**
   - FS-CRP：CRP 分群，cluster 由小到大接成單 root 樹（root 必為最大群）〔程式 `fscrp.py:104`；本機筆記 02 §3.2、§4.1〕。600 SNV、depth 1000、8 samples、purity 1.0；loss 比例 {0, 0.1, 0.2} × 100 份〔本機筆記 01 §4〕。
   - TSSB：depth 1000、samples {2,4,8,16}（Low 另有 128）、Low 100 SNV、High 10,000 SNV、purity 1.0〔論文 L320–326〕。CN 全 1/1〔本機筆記 03 §3〕。
   - CN：FS-CRP 每個 SNV、每個 sample 獨立抽 total CN 2–6，沒有 segment，也不跨 sample 一致〔本機筆記 02 §4.2〕。
   - 正常細胞：purity 1.0，無〔本機筆記 03 §2.2〕。CONIPHER 組 purity < 1。
3. **真值輸出**（FS-CRP，`ground_truth/`）〔本機筆記 03 §1–2〕
   - `tree.json`：nodes（`snvs`＝突變→clone、`clonal_prev`、`cellular_prev` 每 sample）＋edges（parent→child）。
   - `data.tsv`：每 SNV×sample 的 major_cn、minor_cn、normal_cn、tumour_content、error_rate、g_n、g_r、g_v（genotype：含突變 allele 數＝multiplicity）、ccf、mu（期望 VAF）、cluster、chrom。
   - `loss_dict.json`：loss-node、被丟掉的 SNV、chrom（mutation loss 真值）。
   - TSSB 另有 `mut_cn`、`total_cn`。
4. **觀測**：ref／alt 計數（Binomial，固定深度）；PhyClone 吃的 CN、purity 直接是真值〔本機筆記 02 §3.5、03 §2.1〕。合成資料先用 PyClone-VI 分群，PhyClone 吃的 cluster **不是真值**〔論文 §2.4.2；本機筆記 05〕。
5. **指標**〔論文 §2.4.3, L343–403〕
   - V-measure：用 A（突變→clone）。
   - AD F-score：對每個突變，列出「它→所有後代 node 內突變」的配對，和真值配對集合比 TP／FP／FN，算 F1。用 T＋A。
   - LPR（log perplexity ratio，VAF reconstruction loss）：方法輸出的 clonal cellular prevalence 對真值 prevalence 的 perplexity 比，likelihood 加權平均；所有方法的解都用 PhyClone 的邊際化重算。用 F 真值＋觀測計數。
   - RRE：用真值 CCF 矩陣窮舉所有不違反 ISA 的樹，比 pairwise 關係。用 F 真值（間接 T）。CONIPHER 資料不符 perfect phylogeny，故不報 LPR／RRE〔L400–403〕。
   - **沒有**「整棵樹完全正確」或「clone 數正確」的指標〔推論：§2.4.3 只列這四項〕。
   - 另有程式正確性測試（exact enumeration、marginalisation）〔本機筆記 02 §5〕。
6. **真實資料**：HGSOC 3 病人，參考樹來自單細胞＋bulk＋targeted 推論（McPherson 2016）〔論文 §2.4.1.5, L349–363〕。
7. **HP 真值**：無。FS-CRP 的 g_v 只記突變 allele 數，不記哪條 haplotype〔本機筆記 03〕。

## 2. Pairtree（Wintersinger et al. 2022, Blood Cancer Discov, PMC9780082）

來源：PMC 全文（`dl_bulk/pairtree.txt`）；程式 `upstream/pearsim`、`upstream/pairtree`。

1. **模擬器**：自寫 `morrislab/pearsim`，論文明寫連結〔論文 Data availability, L123〕。576 份由 `pairtree/simulator/make_simulated_data.sh@13e33dd` 產生；作者實際用的 pearsim 是 `0b9b249`（pickle 欄位只符合此版）〔本機筆記 upstream/SOURCE.md〕。記錄的 seed 沒生效，無法逐筆重現〔程式 `pearsim/make_simulated_data.py:79-83@f22db48`；本機筆記 05〕。
2. **樹與設定**
   - parent 向量：每個新 node 以 0.75 機率接在前一個 node 下，否則隨機接到已有 node → 偏線性〔程式 `pearsim/simulator.py:16-27@f22db48`〕。
   - η ~ Dirichlet(α=0.1)，φ = Z·η（Z 為祖先矩陣），η 有最小值 1e-30〔程式 `simulator.py:44-67`〕。
   - 突變→clone：每群至少 1 個，其餘依 Dirichlet 機率分配，不給 root〔程式 `simulator.py:82-91`〕。
   - 網格：K {3,10,30,100} × S {1,3,10,30,100}（K≥30 跳過 S<10）× T {50,200,1000} × 每群 SNV {10,20,100} × 4 份＝576〔論文 L118；本機筆記 05〕。
   - CN：程式有 CNA 機制，但 576 份 C=0；`omega_v` 固定 0.5〔程式 `simulator.py:291`；本機筆記 05〕。
   - 正常細胞：root（node 0）有 η，所以有非腫瘤比例（1−η_root 的角色等同 purity）〔本機筆記 05〕。
   - 深度固定 T，Binomial〔程式 `simulator.py:69-75`〕。
3. **真值輸出**（`.truth.pickle`；`0b9b249` 的 `simdata`）〔程式 `git show 0b9b249:simulator.py` L357–374〕
   - `structure`（parent 向量）、`clusters`（A）、`eta`（P）、`phi`（F）、`segments`、`ssm_pops`、`ssm_segs`、**`ssm_phases`**、`ssm_timing`（相對 CNA 的先後）、`cna_events`、`cna_influence`、`alleles`（每 clone×segment×allele 的 CN）、garbage ID。
   - `.params.json`：`clusters`、`structures`〔程式 `make_simulated_data.py:33-44`〕。
4. **觀測**：`.ssm`：var_reads、total_reads、var_read_prob（=ω=0.5）〔程式 `make_simulated_data.py:10-24`〕。
5. **指標**〔論文 Methods「Benchmarking…Novel Scoring Metrics」L110–114；程式 `pairtree/comparison/`〕
   - VAF reconstruction loss（LPR）：方法輸出各樹的 φ，以樹 likelihood 加權，算 binomial log-likelihood（bits／突變／sample），減去用真值 φ 的同一量；負值＝比真值更貼資料〔論文 L113；程式 `comparison/mutphi.py:14-27`、`make_truth_mutphi.py:21-33`〕。用 F 真值＋觀測計數。
   - Relationship reconstruction error：方法解的 Pairs Tensor（每對突變屬於 A 祖先 B／B 祖先 A／同群／分支的機率）與真值 Pairs Tensor 的平均 JSD。真值 Pairs Tensor 由「用真值 φ 窮舉所有一致的樹」建出〔論文 L114；程式 `comparison/eval_mutrels.py:85-98`、`enum_true_trees.py`；`run_eval.sims.sh:14-56`〕。用 F 真值（不是直接用 parent 向量）＋A。
   - 另有 mutdist（|φ_推論 − φ_真值| 加權平均）〔程式 `comparison/mutdist.py:12-14`〕；論文主文沒報。
   - 「正確找回 subclone parent」：主文只在討論提到 SI Fig. S4C〔論文 L92〕；定義未讀 SI。
   - 成功率（24 小時內產出至少一棵樹）〔論文 Fig. 3 圖說 L56〕。
   - 不直接比「整棵樹完全一致」；作者刻意用允許多解的指標〔論文 L94〕。
6. **真實資料**：14 個 B-ALL，以專家手建樹的 MAP φ 當 LPR 基準；不是單細胞〔論文 L75, L113〕。
7. **HP 真值**：pearsim 輸出 `ssm_phases`（每個 SNV 在 2 條 allele 中的哪一條，機率由 Dirichlet(5,5) 抽）〔程式 `simulator.py:262-279@f22db48`；`0b9b249` 同〕。它只在有 CNA 時影響 `cna_influence`；576 份 C=0，所以對計數沒有作用，評估也沒用到〔推論〕。allele 編號是 0／1，沒有父源／母源意義〔推論〕。

## 3. Orchard（Kulman et al. 2024, PLoS Comput Biol, PMC11723595）

來源：PMC 全文（`dl_bulk/orchard.txt`）；`morrislab/orchard@5d19f32` 的 `data/simulated.zip`、`metrics/`。

1. **模擬器**：借用 pearsim〔論文 §3.2 L204〕。pearsim 版本論文沒寫。
2. **設定**：90 份 mutation tree（每 node 一個突變），突變數 {10,30,50,100,150,200} × sample {10,20,30,50,100} × 深度 {50,200,1000}〔論文 L204〕。資料夾名 `sim_K{K}_S{S}_T{T}_M{M}_G0_run1`，90 份全部 K=M、G=0〔實測：`unzip -l simulated.zip`〕。全部遵守 ISA〔論文 L204〕。CN、purity 同 pearsim 預設〔推論〕。
3. **真值**：每份有 `truth/` 夾、`.pickle`、`.json`（pearsim 格式）〔實測：zip 內副檔名統計 90 pickle／90 json〕。內容未解開（pickle 不可信不反序列化）。
4. **觀測**：`.ssm`（90 份）〔實測〕。
5. **指標**〔論文 §3.1 L201〕
   - Log perplexity ratio：同 Pairtree，基準是真值 F（mutation frequency matrix）。用 F 真值＋計數。
   - Relationship reconstruction loss：方法輸出的 genotype matrix B 與「所有真值 genotype matrix」比 JSD。用 F 真值→列舉。
   - 執行時間、成功率（Fig 3a）。
   - B-ALL 真實資料：phylogeny-aware clustering 的 ARI，對專家定義 subclone〔論文 L285〕。
   - 無整棵樹完全正確、無 clone 數指標（模擬組本來就是 mutation tree）〔推論〕。
6. **真實資料**：14 B-ALL，專家樹；不是單細胞〔論文 L273〕。
7. **HP 真值**：只繼承 pearsim 的 `ssm_phases`（未使用）〔推論〕。

## 4. CONIPHER（Grigoriadis et al. 2024, Nat Protoc, doi 10.1038/s41596-023-00913-9）

來源：UCL Discovery AAM（`dl_bulk/conipher.txt`）；程式 `upstream/TRACERx_simulation_tool@facd2d7`（模擬路徑同 `8c8d173`）；本機筆記 05。Supplementary Methods 4（模擬數學細節）**未讀**。

1. **模擬器**：TRACERx421 研究引入的模擬框架〔論文 L517–521〕，即 `zaccaria-lab/TRACERx_simulation_tool`（BSD-3）〔論文 L2031；本機筆記 05〕。用 `8c8d173`＋`_info.tsv` 的 seed 可逐 byte 重現 300 份〔實測，本機筆記 05〕。
2. **樹與設定**
   - 先建隨機 binary tree，再隨機剪 leaf 到 n_nodes〔程式 `src/topology.py:64-71`〕。
   - SNV 隨機分到 edges（truncal 比例另抽）〔程式 `src/evolution.py:48-61`〕。
   - 三個資料集：Dataset 1（含人工錯誤 cluster）150 份、Dataset 2（無錯誤 cluster）150 份、Dataset 3（36 份，變深度）〔論文 L533–556〕。sample 數分 2–3／4–7／>7 各 50〔論文 L533–539〕；n_nodes 8–29〔本機筆記 05〕。
   - CN：每個位點、每個 clone 的 (cn_a, cn_b, snv_copies) profile，事件有 gain_A/B/both、loss_A/B、cnloh、WGD〔程式 `src/evolution.py:164-182`〕。CN 是 **per position per clone**，不是 segment〔推論：profile 以 position 為 key，`evolution.py:115`〕。
   - mutation loss：選 loss_A／cnloh_A 讓帶突變的 allele 消失〔程式 `evolution.py:249-281`〕。Zenodo 的 No-noise 組 loss 也是 0〔本機筆記 05〕。
   - 每 sample 抽 3–8 個 clone，Dirichlet(1)×purity；normal（root）比例 1−purity〔程式 `src/sequencing.py:28-39, 51-63`〕。purity 每 sample U(min,max)〔`sequencing.py:54`〕。
   - DEPTH ~ Poisson（與 fractional CN 成比例），VAR ~ Binomial〔程式 `sequencing.py:95-104`〕。
3. **真值輸出**〔程式 `src/simulate.py:101-106`、`src/conversion.py:27-31`〕
   - `_treeedges.tsv`：Parent、Child、每 edge 的 CNA gains／losses、SNVs、WGD 數〔`simulate.py:175`〕。
   - `<name>.tsv`：TRUE_VAF、TRUE_CCF、TRUE_DCF、MUT_CN（突變 copy 數，fractional）、CN_A、CN_B、TOTAL_CN、CN_PREVALENCE、PURITY、PLOIDY、CLUSTER（=edge child）、NOISE、CHR、POS、REF、ALT。
   - `_cloneprops.tsv`（含 normal）、`_events.tsv`（每位點每 edge 的事件）、`_info.tsv`（參數＋seed）。
   - CCF 與 DCF 分開算：DCF 把 loss_A／cnloh_A 當沒丟（descendant cell fraction）〔程式 `evolution.py:135-140`、`sequencing.py:107-124`〕。
4. **觀測**：`_TX.tsv`：REF/VAR_COUNT、DEPTH、CLUSTER（真值）、COPY_NUMBER_A/B（真值 fractional）、ACF（purity 真值）、PLOIDY〔程式 `conversion.py:27`；本機筆記 05〕。
5. **指標**〔論文 Fig. 2 圖說 L2297–2319、結果 L640–790〕＋評估程式〔程式 `eval/eval_functions.ipynb@facd2d7`，2024-04-15 才加入，`git log`〕
   - ARI（Fig 2a）：突變的真值 CLUSTER vs 推論 cluster〔notebook cell 3〕。用 A。
   - Mutation descendant accuracy（Fig 2b）：所有突變對的關係（1＝前者為後者後代、2＝反之、3＝同群、0＝其他），推論與真值相同的比例〔notebook cell 5 `calculate_md_accuracy`〕。用 T＋A；排除 NOISE 突變。注意：notebook 的這個函式用了未定義的 `sim_mut`，原樣無法執行〔程式 cell 5〕。
   - Mutation presence precision（Fig 2d）：cluster 平均 TRUE_CCF > 0 視為存在，比 precision〔notebook cell 7〕。用 F 真值＋A。（notebook 中此函式欄名寫錯成 `CLEAN_*`〔程式 cell 7〕。）
   - Truncal sensitivity（Fig 2e、2g）：真值 trunk（normal root 的唯一 child）上的突變被判為 truncal 的比例〔notebook cell 9；論文 L694–719〕。用 T（root 結構）＋A＋L（loss 情境）。
   - Noisy cluster sensitivity（Fig 2h）：人工錯誤 cluster 被移除的份數〔論文 L732–749；notebook cell 11〕。用 N。
   - Run success／時間（Fig 2c、2f）。
   - SCE、edge probability 與 descendant accuracy 的相關（SI Fig 3）〔論文 L766–790〕。
   - 「找到正確 truncal cluster」份數（141/150）是群層級指標〔論文 L711–719〕；**沒有**整棵樹完全一致或 clone 數正確的指標〔推論：Fig. 2 圖說未列〕。
6. **真實資料**：TRACERx421 的 CRUK0063，無真值，只比「合理性」〔論文 L800–806〕。
7. **HP 真值**：無父源／母源 haplotype。突變一律加在 allele A（若 A 還存在）〔程式 `evolution.py:167, 172`：`snv_cn` 只在 x[0]≠0 時 +1〕。所以 CN_A 就是「帶突變那條 allele」，它是 phase 的隱含真值，但不是隨機 50%，也不代表 HP1／HP2〔推論〕。

## 5. PICTograph（Zheng et al. 2022, Bioinformatics, PMC9344857）

來源：PMC HTML 全文（`dl_bulk/pictograph3.txt`）；`KarchinLab/pictograph@3463726`。SI 未讀。

1. **模擬器**：自寫，「沿用 SCHISM 的做法」〔論文 §2.2 L1126〕。repo 的 `R/simulation.R` 是 JAGS 模型檢查用的小函式（`simulation_type1/2/3_jags`、`simulation()`），不是論文的 4050 份生成器〔程式 `R/simulation.R:1,127,227,355@3463726`〕。資料「依要求提供」〔論文 L1085〕。→ 論文生成程式未公開。
2. **設定**：K∈{5,7,10} 群；每群突變數 ~ Poisson(10)；root 下第一群 CCF=1；其他群 CCF 用修改版 TSSB 抽，「每個 sample 獨立」；purity {0.5,0.7,0.9}；depth {100,150,300}；sample {2,4,6}；每組 50 份，共 4050 份；全部 diploid〔論文 L1126–1131〕。正常細胞：有（purity < 1）。
3. **真值**：樹、A、每群每 sample CCF、K、purity〔論文 L1126–1144〕。CN 固定 1/1。
4. **觀測**：v ~ Beta(γ·VAF, γ·(1−VAF))，γ ~ Gamma(10³,1)，計數 ~ Binomial(coverage, v)；VAF = CCF·p/(2p+2(1−p))；CCF=0 時無 read〔論文 L1128–1131〕。
5. **指標**〔論文 L1139–1144, L1159–1167〕
   - 群數 K 的誤差（Fig 3A）：用 K。
   - CCF Metric 1／2：真值群 CCF 與推論群 CCF 的兩方向最小 divergence 加總（懲罰 underfit／overfit）。用 F（群層級）。
   - 祖先關係正確比例：每對突變的 4 種關係（同 node、A 祖先 B、B 祖先 A、不同分支）與真值相同的比例（Satas & Raphael 2017）。用 T＋A。
   - 無整棵樹完全一致指標〔推論〕。
6. **真實資料**：IPMN 多區 WES，無真值〔論文 L1147, L1170〕。
7. **HP 真值**：無。

## 6. CALDER（Myers, Satas, Raphael 2019, Cell Syst, PMC7263382）

來源：PMC 全文（`dl_bulk/calder2.txt`）；`raphael-group/calder@41d6c83` `branching-sim/branchsim.py`。

1. **模擬器**：改寫 El-Kebir, Satas, Raphael 2018 的 agent-based branching 模擬，公開於 `branching-sim/`〔論文 L143, L163, L225〕。
2. **設定**：細胞每代複製或死亡；複製時 p=0.2 得新突變，其中 p=0.001 為 driver；fitness 0.02；達 10⁷ 細胞開始取樣；樣本間隔 40 代〔論文 L143〕。178 份，每份 2–5 個 longitudinal sample、65–234 突變；depth ~ Poisson(200)；VAF > 0.02 才算偵測到〔論文 L68, L144〕。另有 error-free 框架（10 棵 mutation tree、4–13 node）算解數〔論文 L64, L139〕。CN：無（VAF＝prevalence/(2N)，隱含二倍體）〔程式 `branchsim.py:296`〕。正常細胞：無〔推論：N 只算模擬細胞〕。
3. **真值**：`instance['edges']`（mutation tree 的邊）、`trueF`（每 sample 每突變真實頻率）〔程式 `branchsim.py:456, 469`〕；模擬過程有每個 genotype 的細胞數（`N_genotype`）〔程式 `branchsim.py:235`〕。
4. **觀測**：每 sample 每突變 (ref, var)，未偵測者補 Binomial(200, 0.001) 的錯誤讀數〔程式 `branchsim.py:301-303, 449-454`〕。
5. **指標**〔論文 STAR Methods「Metrics」L153–158〕
   - Tree error = 1 − (4×4 混淆矩陣對角線和／總對數)；4 類關係：i 祖先 j、j 祖先 i、同群、不可比。用 T＋A。
   - Presence-absence error：真值 f 與推論群頻率是否 >0 不一致的比例。用 trueF＋A。
   - 只取每法單一最佳解〔論文 L144 後段〕。無整棵樹完全一致指標。
6. **真實資料**：CLL003、Rose-Zerilli 病人 9，無真值〔論文 L76, L157〕。
7. **HP 真值**：無。

## 7. PhyloWGS（Deshwar et al. 2015, Genome Biol, PMC4359439）

來源：PMC 全文（`dl_bulk/phylowgs.txt`）。

1. **模擬器**：論文內自寫公式，φ 值列在 Table 3；論文沒有給生成程式連結〔論文 L170–172〕。在全文以 github／available 搜尋，只找到 PhyloWGS 本身與資料 accession〔論文；搜尋結果〕。
2. **設定**
   - 主模擬：群數 {3,4,5,6}、depth {20,…,300}、每群 SNV {5,…,1000}；分支與線性兩種 φ 設定；d ~ Poisson(r)，a ~ Binomial(d, 1−φ+0.5φ)〔論文 L170–172〕。單一 sample〔推論：公式只有一個 φ_u〕。CN：無。
   - CNV 模擬：20% 正常、40% 無 CNV 子群 500 突變、後代子群 200 突變＋50% 基因組 CNV（amp 或 del），各深度 10 次〔論文 L208〕。
   - Fig. 4 小例：深度 60 的手寫樹〔論文 L141〕。
3. **真值**：群數、突變→群、φ；CNV 組另有 CN〔論文 L170–208〕。樹形（分支／線性）由 Table 3 固定。
4. **觀測**：ref／total 計數〔論文 L172〕。
5. **指標**〔論文 L193–200, L208〕
   - 群數差：找到的群數 − 真值群數（最高 likelihood 樹，去掉空群）。用 K。
   - Co-clustering AUPRC：真值 co-clustering 二元矩陣 vs MCMC 平均 co-clustering 矩陣。用 A。
   - **沒有**比較樹拓樸的指標〔推論：模擬段只報這兩項〕。
6. **真實資料**：TCGA benchmark 4（HCC1143 spike-in 已知比例）、CLL077、PD4120a；不是單細胞〔論文 L216–237〕。
7. **HP 真值**：無。模型裡有 maternal／paternal CN 分解〔論文 L105, L130〕，模擬沒報 phase 真值。

## 8. Canopy（Jiang et al. 2016, PNAS, PMC5027458）

來源：PMC HTML 全文（`dl_bulk/canopy.txt`）。SI 未讀（Table S4、Fig S5–S10）。

1. **模擬器**：自寫，在 Methods 描述；論文沒給生成程式〔論文「Simulation Setup」L1424–1451〕。
2. **設定**
   - 先手寫真樹（Fig. 1；重疊 CNA 版見 SI Fig S1–S2），突變以等機率放在各 branch（最左除外）得 Z〔論文 L1426, L1435〕。
   - P（clone×sample）固定（SI Table S4），每 run 加 N(0, 0.01) 擾動再正規化〔論文 L1432〕。
   - WGS d=30 與 targeted d=500；K=5、S=7 群做 sample 數實驗；3≤K≤10；每組 30 次〔論文 L1432–1449〕。
   - 正常細胞：P 是否含 normal，在全文沒找到明寫〔論文；未讀 SI〕。
3. **真值**：Z（突變×clone 0/1，等價 T＋A）、P、CNA 的整數 major／minor CN（C̃_M、C̃_m）〔論文 L1253–1257, L1430〕。重疊 CNA 時，SNA 與 CNA 的先後與「突變在 major 或 minor」決定 VAF〔論文 L1276–1300〕。
4. **觀測**：X ~ Multinomial(d×S, 1/S…)；R ~ Binomial(X, ½ZP)（無 CNA 時）；CNA 輸入 W_M、W_m ~ Normal(C̃P, ε)〔論文 L1426–1438〕。
5. **指標**〔論文 L1346, L1353, L1449〕
   - Z 錯標元素比例：用 Z 真值（同時反映樹與指派）。
   - P 的 RMSE：用 P 真值。
   - Clustering purity：每群指派給最多的真值類，正確突變數／總數。用 A。
   - 無整棵樹完全一致或群數指標〔推論〕。
6. **真實資料**：MDA-MB-231 移植模型，用單細胞衍生株（SCP）當驗證：2 株肺轉移 SCP 與 clone 2 完全一致、2 株骨轉移與 clone 3 一致〔論文 L1369–1375〕；SA494 xenograft 與 Eirew 2015 單細胞結果一致〔論文 L1390〕。
7. **HP 真值**：模型有「SNA 在 major 或 minor」的 phase〔論文 L1287, L1300〕。模擬是否把 phase 當真值輸出、指標是否評它：全文沒找到；只有 major／minor，不是父源／母源。

## 9. LICHeE（Popic et al. 2015, Genome Biol, PMC4501097）

來源：PMC 全文（`dl_bulk/lichee2.txt`）；`viq854/lichee@26c2a70` 檔案樹。

1. **模擬器**：自寫 cancer cell lineage simulator，作者 VP 實作〔論文 L57, L380〕。`viq854/lichee@26c2a70` 檔案樹只有 `LICHeE/src/lineage/*`、`util/*`，以 `sim` 搜尋沒找到模擬器；作者其他 repo（balaur、bwbble 等）名稱也無模擬器〔實測：`gh api`〕。→ 生成程式未公開（在這兩處沒找到）。
2. **設定**：從正常族群開始迭代 50 次；每族群每次以 P_SSNV=0.15 產生帶新 SSNV 的子族群、P_CNV ∈ {0, 0.1, 0.18} 產生 CNV（染色體臂複製）子族群、P_Death=0.06 死亡；100 棵樹，每棵數百到數千 node〔論文 L57〕。取樣：randomized（每 sample ≤5 subclone）或 localized（相鄰子樹＋0–20% 正常細胞）；5／10／15 samples〔論文 L62, L92〕。coverage 100×、1000×、10000×〔論文 L92〕。
3. **真值**：族群樹（含死亡族群）、每個 SSNV 的**基因組位置與 haplotype**、CNV 的染色體臂與 haplotype、各 sample 抽到的族群與細胞數、正常比例〔論文 L57, L62〕。VAF 由「帶 SSNV 的 haplotype 數 H_v 與 ref haplotype 數 H_r」加權細胞數算出〔論文 L62 公式〕。
4. **觀測**：VAF ~ Binomial(n, p)/n，Q30 錯誤〔論文 L92〕。不是 read count 檔，是抽樣後的頻率〔論文 L92〕。
5. **指標**〔論文 L93–136, Table 2–3, L224〕
   - SSNV 呈現模式敏感度：sample presence pattern 正確的 SSNV 比例（Table 1）。用各 sample 真值存在與否。
   - 樹中保留的 SSNV 比例、AD 對、Sib 對比例。
   - AD-Ord：真值祖先–後代對中被放在不同 node 的比例；AD-Corr：其中順序正確的比例；AD→Sib；Sib-Corr；Sib→AD。用 T（族群樹）＋A。
   - 無整棵樹完全一致或 clone 數指標〔推論〕。
6. **真實資料**：ccRCC（Gerlinger）、HGSC（Bashashati）比對發表樹；乳癌 xenograft SA501／SA494 比對 Eirew 2015 的**單細胞**系統樹〔論文 L48–54〕。
7. **HP 真值**：**有**。每個 SSNV 與 CNV 都隨機配一條 haplotype，VAF 依 haplotype copy 數計算〔論文 L57, L62〕。haplotype 怎麼選（機率）、是否輸出成檔、是否用於評估：論文沒寫；評估指標都沒用到 haplotype〔論文 Table 2–3 欄位〕。

## 10. CITUP（Malikic et al. 2015/2016, Bioinformatics, doi 10.1093/bioinformatics/btv003）

**只讀摘要**（PubMed 25568283）＋程式 `sfu-compbio/citup@deadbdf`（`src/generatingInput.cpp` 最後改 2015-05-08）。論文是否用這支程式產生其模擬：未核對。

1. **模擬器**：自寫，repo 內有 `generatingInput`／`generatingFrequencies`〔程式 `src/generatingInput.cpp:28-75@deadbdf`〕。
2. **設定**（程式預設）：node 數 7、sample 1、突變 100、Dirichlet α=5、誤差 σ=0.10〔程式 `generatingInput.cpp:31-38`〕。樹從預先列舉的拓樸檔（`GammaAdjMatrices`）隨機挑一棵〔程式 `generatingFrequencies.cpp:25`〕。q = Γ·α（後代比例加總）〔程式 `generatingFrequencies.cpp:127`〕；突變均勻放到 node〔`:160`〕；頻率 = q + N(0, σ)，截在 [0,1]〔`:219-250`〕。CN、purity：程式沒有〔推論〕。
3. **真值**：樹 index（拓樸）、α（clone 比例）、q（cellular freq）、突變→node〔程式 `generatingFrequencies.cpp:112-165`〕。
4. **觀測**：每突變每 sample 的頻率，無 read 數〔程式 `generatingFrequencies.cpp:215-250`〕。
5. **指標**〔程式 `src/AnalyzeOutputs.cpp@deadbdf`；論文中用了哪幾項：只讀摘要，未核對〕
   - 先用 Hungarian 演算法配對真值 node 與輸出 node〔`:129`〕。
   - 錯放突變數：輸出 node ≠ 配對後真值 node〔`:623-635`〕。用 A。
   - 平均頻率誤差：配對 node 的 |q 差|，除以較小樹的 node×sample〔`:650-670`〕。用 q。
   - 未保留的 edge 數〔`:688-715`〕。用 T。
   - **correct_tree**：node 數相同且未保留 edge 數 = 0〔`:147-151`〕。這是本組唯一明確的「整棵樹完全正確」指標，同時隱含 clone 數正確〔推論〕。
6. **真實資料**：摘要說用了兩個癌症研究的深定序資料〔論文摘要〕；細節未讀。
7. **HP 真值**：無〔程式〕。

## 11. SPRUCE（El-Kebir et al. 2016, Cell Syst）

來源：本機 `M09_spruce_2016/fulltext.md`（arXiv v1＋正式版 SI）、`summary.md`。正式版主文未讀。

1. **模擬器**：自寫；`raphael-group/spruce@e5ffc88` 的 `data/sims/` 有 300 組輸入檔（`.data`、`.true`、`.edgelist`）〔本機 summary「沒做的事」〕。
2. **設定**：正式版 20 棵多狀態完美演化樹、n=5 個位點、每位點最多 2 種 CN 狀態、x,y≤3；m∈{2,5,10}；深度 50–10,000 與無誤差〔論文 SI B.1, fulltext L2798–2809〕。arXiv v1：60 棵、n∈{4,5,6}、180 組〔論文 L605–607〕。單一 sample 沒測。
3. **真值**：完美演化樹 T*（每個 vertex 是一組 character state）、混合比例 U、F、每位點每 sample 的 VAF 與 CN 比例 μ〔論文 SI B.1〕。state (x,y,z)：x＝maternal copy、y＝paternal copy、z＝突變 copy 數〔論文 L493–494〕；但作者假設「maternal ≥ paternal」，因為沒有 phasing〔論文 L537–538〕。
4. **觀測**：Poisson 總讀數＋Binomial 突變讀數 → VAF 0.99（v1 0.95）信賴區間；CN 比例用真值〔論文 SI B.1；L630–635〕。
5. **指標**
   - 解空間大小（候選樹數）：只用 F（列舉）〔論文 L612–618〕。
   - Concordance：真樹 edge 被解找回的比例〔論文 L619–624〕。用 T。
   - 對 PhyloWGS 的 recall：真樹 edge（有序 state 對）被找回比例〔論文 SI B.2, L2813–2826〕。用 T＋state。
   - 「真樹一定在解裡」是完整列舉的性質，不是完全重建率〔本機 summary〕。
6. **真實資料**：CLL077、A22 前列腺癌，無真值〔論文 L654–658〕。
7. **HP 真值**：state 名義上分 maternal／paternal，實際是「多的排前面」的排序，不是 haplotype 真值〔論文 L537–538〕。

## 12. TUSV-ext（Fu et al. 2022, Bioinformatics）

來源：本機 `M05_tusv_ext_2022/fulltext.md`、`summary.md`；`CMUSchwartzLab/TUSV-ext@69e24de` 檔案樹。

1. **模擬器**：自寫〔論文 §3.1〕。repo 有 `simulation_data/`（模擬結果與參數 README），但檔案樹沒有生成程式（只有 `help/`、`model/`、`tusv-ext.py`）〔實測：`gh api`〕。README 參數含 `read_len:300`、`num_samples:10`、`snv_mut_lambda:500` 等〔實測〕。
2. **設定**：SV 長度 Poisson(5,745,000 bp)；SNV 均勻隨機位置；allele-specific dup（2–6）／del／trans／inv = 2:2:1:1；CNA 由 SV 產生；clone 頻率均勻隨機；1／5／10 samples；depth 100；每實驗 10 份〔論文 §3.1, fulltext L380–410〕。正常細胞：root normal clone 在 U 中〔本機 summary L35〕。
3. **真值**（repo `simulation_data/.../patient1/`）〔實測：檔名與前幾列〕：`T.dot`（樹）、`U.tsv`（sample×clone 比例）、`C.tsv`（clone×[breakpoint, SNV, 兩 allele segment] copy 數）、`B.tsv`／`B_SNV.tsv`／`B_SV.tsv`（突變存在 0/1 矩陣）、`F.tsv`、`W*.tsv`、`edge_list.pickle`。
4. **觀測**：每 sample 一個 VCF，含 SV、CNV、SNV 及 processed copy number〔實測：`sample/sample*.vcf`；本機 summary L154〕；read count 用 Poisson／Binomial〔論文 L410〕。
5. **指標**〔論文 §3.1.1–3.1.2〕
   - C 與 U 的 RMSE（只含 leaf）：用 C、U 真值。
   - Normalized RF distance：用 T。
   - Co-clustering average precision（breakpoint、SNV、兩者混合）：用 A。
   - Clone 數相對誤差 (k_true − k_est)/k_true：用 K。
   - 無整棵樹完全一致指標（RF 為連續值）〔推論〕。
6. **真實資料**：Gundem 2015 A32，無真值〔本機 summary〕。
7. **HP 真值**：模擬是 allele-specific（C 分兩 allele），但推論端「第一個 allele＝CN 較大者」，不是 germline haplotype；phase（D 變數）推得對不對，論文沒評估〔本機 summary L80, L148〕。模擬端的 allele 標籤是否輸出 SNV 在哪條 allele：`C.tsv` 的 SNV 欄是 copy 數，從檔名看不出 phase 欄〔推論，未逐欄解析〕。

## 13. DeCiFer（Satas et al. 2021, Cell Syst, PMC8542635；不出樹）

來源：PMC 全文（`dl_bulk/decifer2.txt`）。

1. **模擬器**：自寫〔論文 STAR Methods「Simulated data analysis details」L411〕。論文說模擬在 `raphael-group/decifer-data`〔論文 L137〕，但該 repo（`5113d5f`）只有 `input/prostate`、`results/prostate`；`raphael-group/decifer` 檔案樹以 `sim` 搜尋也沒找到〔實測：`gh api`〕。
2. **設定**：k+4 個 vertex 的樹（root 只有一個 child，其餘均勻接）；edge 標成 k 群 SNV 之一或 3 組 CN 事件之一；SNV 40% 進 truncal 群；5 條染色體×10 segment，初始 (1,1)；2 個全染色體、5 個臂、20 個 focal 事件，±1 CN；1000 SNV、5 samples、100×、k∈{2,4,8,12} 各 20 份；另掃 SNV 數、sample 數 {1,3,5,7}、深度 {25,…,1000}〔論文 L109, L112, L411–413〕。每 sample 取 min(k, Poisson(3)) 群，Dirichlet(1)，<10% 補到 10%〔論文 L414〕。purity：論文段落沒寫數值（全文以 purity 搜尋只在模型段）。
3. **真值**：樹、A、每 SNV 的 genotype (x, y, m)（兩條 allele CN＋突變 copy 數）、segment CN、clone 比例、真值 DCF／CCF〔論文 L411–414, L110〕。CN 事件影響 m 的機率 = m/(x+y)〔論文 L413〕。
4. **觀測**：d ~ Poisson(c)，a ~ Binomial(d, max(v, 0.001))〔論文 L414〕；CN 比例給真值〔推論：「assume given copy numbers and proportions are exact」L127〕。
5. **指標**〔論文 L110〕
   - Cell fraction error：所有 SNV×sample 的 |推論 DCF（或 PyClone 的 CCF）− 真值| 平均。用 DCF／CCF 真值。
   - ARI：用 A。
   - 推論群數：用 k。
   - 不評樹〔推論：DeCiFer 不輸出樹〕。
6. **真實資料**：Gundem 2015 前列腺癌 10 病人，無真值〔論文 L116〕。
7. **HP 真值**：無明確 phase。m/(x+y) 規則表示突變沒有固定在某條 allele 上〔推論〕。

## 跨方法觀察〔推論〕

1. **共通真值**：每個方法都輸出 T、A、clone 比例（P 或 F）。指標也集中在三類：A 的分群一致性（V-measure、ARI、AUPRC、purity）、T＋A 的 pairwise 祖先關係（AD F-score、descendant accuracy、tree error、AD-Corr、Pairs Tensor JSD）、F 的誤差（LPR、RMSE、CCF divergence）。
2. **整棵樹完全正確**：只有 CITUP 的評估程式有 `correct_tree`（node 數相同且 edge 全保留）。Pairtree 在 SI 有「正確 parent」比例。其他方法只報 pairwise 分數。
3. **clone 數正確**：PhyloWGS、PICTograph、TUSV-ext、DeCiFer 報群數誤差；PhyClone、Pairtree、Orchard、CONIPHER、CALDER、Canopy、LICHeE 沒有。
4. **CN／multiplicity 真值**：PhyClone（FS-CRP、CONIPHER 組）、CONIPHER、SPRUCE、TUSV-ext、DeCiFer、Canopy、LICHeE 有。真正把 CN 真值拿來評估的只有 TUSV-ext（C 的 RMSE）。其他方法把 CN 真值當**輸入**給方法。
5. **少見的真值**
   - mutation loss 標記：PhyClone `loss_dict`、CONIPHER loss_A／cnloh_A 與 DCF；評估只有 CONIPHER 的 truncal sensitivity 間接用到。
   - noise／garbage 標記：CONIPHER NOISE（noisy cluster sensitivity）、pearsim garbage（576 份沒用）。
   - 細胞層級：CALDER（agent-based 細胞數）、LICHeE（族群樹含死亡族群），但評估都只到 mutation 層。
   - 時間：CALDER 的 longitudinal 取樣代數；pearsim 的 `ssm_timing` 是 SNV 相對 CNA 的先後，不是時間。
6. **haplotype／phase 真值**
   - LICHeE：每個 SSNV、CNV 都有 haplotype，VAF 依此計算；最接近 HP 真值，但論文沒說怎麼抽、沒輸出、沒評估，程式也沒公開。
   - pearsim：`ssm_phases`（0／1），輸出在 truth pickle，576 份 C=0 所以無作用。
   - CONIPHER 生成器：突變固定在 allele A，CN_A 即帶突變 allele；是決定性規則，不是 50% 隨機。
   - SPRUCE、TUSV-ext、Canopy：maternal／paternal 或 major／minor 只是排序。
   - 沒有任何方法在評估中使用 phase／HP 真值。
7. **單一 sample**：只有 PhyloWGS（主模擬）、Pairtree（S=1）、TUSV-ext（1 sample）、DeCiFer（掃 1 sample）、CITUP（程式預設 1）測過單 sample。

## 證據最弱的地方

- **CITUP**：只讀摘要；指標定義來自 repo 的 `AnalyzeOutputs.cpp`，論文實際報了哪幾項未核對。
- **CONIPHER**：模擬細節在 Supplementary Methods 4，未讀；評估 notebook 2024-04 才加入且含 bug，不能確定就是論文 Fig. 2 用的程式。
- **Canopy、PICTograph、Pairtree**：SI 未讀（Canopy 的 P 矩陣與是否含正常細胞、PICTograph 的修改版 TSSB、Pairtree 的 parent 正確率定義）。
- **LICHeE、PhyloWGS、PICTograph、DeCiFer、TUSV-ext**：生成程式在檢查過的 repo 找不到，只能依論文文字。
- **Orchard**：pearsim 版本未寫；truth pickle 沒解開。
- **PhyClone FS-CRP／TSSB**：生成程式未公開；真值欄位是從本機 benchmark 檔反推（本機筆記 03）。
