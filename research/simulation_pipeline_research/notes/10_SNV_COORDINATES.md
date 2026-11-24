# 10 哪些模擬器給 SNV 基因組座標，怎麼給（2026-11-07）

問題（使用者 2026-11-07）：有沒有模擬器有模擬到 SNV 座標？用途：決定 `diplosim` 要不要、怎麼加作用中的座標（見 `research/literature/surveys/parental_snv_2026-11-07/summary.md` 方案 B）。本檔只描述現有工具，不決定 diplosim 怎麼改。

做法：三個子代理分頭查（腫瘤 bulk 模擬器、read／序列模擬器、突變放置工具），讀程式（`gh api`，commit 記在下表）與論文。主 agent 抽查了 diplosim `output.rs:20-31`、MosaicSim `sim.py`、SISTEM `genome.py:68-82` 與 `mutation.py:141-169`、HeteroGenesis `heterogenesis_vargen.py:281-285, 371`，都和回報一致。其餘行號是子代理回報，未逐一重抓。原始碼暫存在 session scratchpad，沒有放進 repo。

標記：〔程式〕附 `檔案:行號`＠commit；〔論文〕附 DOI；〔推論〕。

## 1. 結論

1. **有，但「有作用的座標」很少。** 很多工具的 CHR/POS 只是模擬結束後才貼上的標籤，沒有步驟會讀它：CONIPHER（`conversion.py:35-44`）、ClonalSim、CloneSig（全部 chr1、等間距）。**`diplosim` 也是這樣**：`output.rs:20-31` 的 `assign_loci` 照抄 CONIPHER，註解寫 "Only a label: no step reads it back"。〔程式〕
2. **座標會影響 CN 或 haplotype 的，在腫瘤 clone-tree 模擬器裡只有：** SISTEM、HeteroGenesis、SMC-Het（BAMSurgeon 流程，只有論文描述）、TNSim；另有 cancerSimCraft、SimSCSnTree、soMaCX、tHapMix 這幾個輸出序列或 read 的工具。〔程式＋論文〕
3. **位置怎麼抽，只有四種做法：**
   - 依染色體長度（或長度×份數）加權，再在染色體內均勻抽：HeteroGenesis、SISTEM、cancerSimCraft、CONIPHER（標籤）。
   - 使用者給清單（BED、VCF）：BAMSurgeon、SomatoSim、SimuSCoP、SCSsim。
   - 依區域權重，或再加 trinucleotide context：NEAT、soMaCX、SigProfilerSimulator；SMC-Het 論文寫依 signature＋replication timing。
   - 使用者指定的高密度區（類似 kataegis）：TNSim。
4. **落在哪條 HP：幾乎都是隨機選一份（約 50%）。** HeteroGenesis、cancerSimCraft、tHapMix、soMaCX、SISTEM（依長度抽一條 copy）都是如此。沒找到能讀 phased germline、逐點指定 HP1／HP2 的工具。這和 `diplosim` 的獨立 50% 一致。〔程式〕
5. **「1 kb 內成簇、在同一條」：只有 MosaicSim 會產生**（kataegis 在一份 copy 的一段區間內改 C），但沒有參數控制距離，而且每個 C 以 0.8 機率突變，密度遠高於真實資料，只能參考機制。〔程式〕真實資料的 cis 證據來自 Nik-Zainal 2012（kataegis 在同一條親代染色體上）與 Aitken 2020（lesion segregation 造成染色體尺度的 strand phasing）。〔論文〕
6. **long read：** 只有 soMaCX 附 PBSIM3 腳本；ClairS／ClairS-TO 用兩個 GIAB 樣本混合做 synthetic tumor（真實 haplotype，但沒有樹）。在查過的 14 個 read 層工具內，沒找到同時有「context 放置＋逐點指定 HP＋clone tree＋帶 HP tag 的 long read BAM」的工具。〔程式＋論文〕

## 2. 總表

範圍測試（使用者規則）：輸出能直接餵給 PhyClone 類 bulk 建樹工具，且真值直接是 clone tree。

| 工具 | 座標 | 位置怎麼抽 | 落在哪條 | 有座標的 CN segment | 真值／輸出 | 範圍測試 | 證據 |
|---|---|---|---|---|---|---|---|
| PhyClone 測試生成器 | 否（整數 id） | — | 否 | 否（每 SNV×sample 各抽 CN） | 樹；Binomial 計數 | 通過 | `sim_data_on_tree.py:32,37`＠2738324 |
| Pairtree pearsim | 否（id）；抽象 segment | segment 大小 Dirichlet | phase 0／1 抽樣 | 抽象 segment；不影響計數（ω 固定 0.5） | parent 向量；`.ssm` | 通過 | `simulator.py:125-127,262-279,290-291`＠f22db48 |
| CONIPHER | 標籤 | 依長度抽染色體，位置均勻；模擬後才抽 | 一律 A | 否（每 position 自己的 CN） | 樹；`_TX.tsv` | 通過 | `conversion.py:11,35-44`＠facd2d7 |
| **diplosim** | 標籤 | 照抄 CONIPHER | 獨立 50%（A／B） | 否 | 樹；計數＋HP | 通過 | `output.rs:20-31`、`hp.rs:27-31` |
| SISTEM | 是 | 依長度抽一條 copy → region → region 內均勻 | 就是被抽到的那條 | 是（5 Mb region、focal、arm） | 樹；計數（alt 沒抽樣） | 通過，有保留 | `genome.py:68-82`、`mutation.py:141-169`＠627f888 |
| MACHINA | 否（character index） | — | 否 | 無 CN | 樹；計數 | 通過 | `simulation.cpp:266-284`＠16509b1 |
| HeteroGenesis | 是（真實 reference） | 長度×份數加權選染色體，均勻選 copy，位置均勻；或給清單 | 均勻選 copy | 是 | 使用者給樹；FASTA → exome BAM | 通過（樹要自己給） | `heterogenesis_vargen.py:281-285,371`＠4c9a142 |
| SMC-Het（BAMSurgeon 流程） | 是（hs37d5） | signature＋replication timing（論文） | 依 phase 的 read pool（約 85 kb 內一致） | 整條染色體 CN | 設計樹；Illumina BAM | 通過（樹是設計的） | doi:10.1038/s41587-024-02250-y Methods |
| TNSim | 是 | 均勻；可指定高密度區（程式用 `-H` 檔，README 寫的 `-p/-n/-l` 不存在） | het 時 50%；預設 1/3 兩條同時突變（`BB_RATE`，`:27,217-219`；2026-11-10 補，見 [11](11_SIMULATOR_EVOLUTION_ASSUMPTIONS.md)） | 否（有 LOH） | 樹靠使用者串；FASTQ | 不通過 | `TumSim(v3.0).cpp:215-221,282,303`＠5d20fae |
| tumorevo | index | 每條 copy Poisson 個，均勻 | p／m copy | 抽象 segment | 譜系；計數 | 未判定 | `cell.py:59-64,720-741`＠003132f |
| tHapMix | 輸入 VCF | — | 每點 50% | 分 haplotype CN | 樹；short read（每條 read 逐點獨立抽，共現被打散） | 有樹，read 層不一致 | `simulate_copy_number_changes.py:412-415,441-443`＠e665040 |
| cancerSimCraft | 是 | 依 haplotype 長度，位置均勻 | 均勻 | 分 maternal／paternal | 樹；FASTA → ART short | 先前已判不通過（只有 short read FASTQ） | `dynamics_relevant_functions.R:415-417`＠dd11441 |
| SimSCSnTree | 是 | 每 allele Poisson＋均勻 | 每 allele 各自 | 分 allele | 樹；單細胞 read | 偏單細胞 | `gen_tree_overlappingCNA.py:217-249`＠08747dc |
| soMaCX | 是 | BED／基因類別權重 | 隨機 `1|0`／`0|1` | SV 型 gain／loss | 樹；FASTA → ART 或 PBSIM3 | 偏 SV | `variant_utils.py:1522,1530`＠0d3407b；doi:10.1186/s12864-025-12023-9 |
| MosaicSim | 是（reference 上） | 隨機選一份 copy，找相符 trinucleotide | 隨機一份 copy；kataegis 整段在同一份 | — | msprime 樹 | 未判定 | `sim.py:103-140,327-362,1172-1173`＠ea031c6 |
| BAMSurgeon addsnv | 使用者 BED | — | 不能指定（隨機挑 read） | 只用 CN 調 VAF | 改寫既有 BAM | 否（沒有樹） | `snvindel.py:263,274-286`＠d9448a5 |
| SomatoSim、SCSsim、SimuSCoP、varsim、Xome-Blender | 清單或抽樣 | — | 不能指定或隨機 | 部分有 | 無樹或弱 | 否 | 子代理回報 |
| NEAT | 是 | Poisson＋BED rate＋trinucleotide | 隨機 ploid | 無 | 無 clone | 否 | `generate_variants.py:123,205-235,257`＠692d592 |
| CHESS、MASCoTE、OncoSimulR、CNAsim、CloneSig、ClonalSim | 否、無 SNV 或假座標 | — | 否 | 部分有 | — | 不通過 | 見 `09` §7 |

突變放置工具（不是 clone-tree 模擬器，但位置模型可借用）：

| 工具 | 位置由什麼決定 | 成簇 | HP | 證據 |
|---|---|---|---|---|
| SigProfilerSimulator | 均勻抽後比對 context（rejection sampling），可加 region mask、strand；保留每個 sample×context 的數量 | 不產生；`spacing` 排除相鄰 | 無 | `mutational_simulator.py:59-77,2311-2366`＠44cc7e0；doi:10.1186/s12859-020-03772-3 |
| SigProfilerClusters | 只偵測；IMD 門檻依 sample 計算（上限 10 kb），VAF 差 < 0.1 當同一事件 | 偵測（DBS、omikli、kataegis） | 無（用 VAF 代替） | `hotspot.py:514-588`、`classifyFunctions.py:761-764,1190-1205`＠81bfe5b |
| MutSpot、DriverPower、MutSigCV | 位點或區域的背景突變率模型 | 只偵測 hotspot | 無 | 子代理回報 |
| OncodriveFML／CLUSTL | 在 element 內或 ±15 bp 窗內依 signature 重抽 | 偵測 | 無 | 子代理回報 |

已排除、只作對照：clonesim（read 層只有單細胞）；VISOR（每條 haplotype 各給一個 BED，有 long read 但沒有樹）、PSiTE。

## 3. 對 `diplosim` 的含意〔推論〕

- **座標只有在下游有人讀時才有用。** 可能讀它的步驟：CN segment（同一段的 SNV 一起改份數）、phase block、同一條 read 上的共現。第一階段只做 SNV、共現不是需求，所以作用中的座標目前沒有讀者。
- **若之後要加，現成做法可借：**
  - 位置與 HP：SISTEM／HeteroGenesis 的「依長度選一條 copy，在 copy 上均勻抽位置」，等於把 HP 和座標一起決定，和現在的 50% 一致。
  - context：SigProfilerSimulator 的 rejection sampling 加 region mask。
  - cis 成簇：MosaicSim 的「一段區間全在同一份 copy」機制，但距離和密度要改用實測值（1 kb 內，約 2.5–4.5% SNV）；可用 SigProfilerClusters 的 IMD 規則驗證。
- **這不改變 `parental_snv_2026-11-07` 的方案比較：** 現有工具幾乎都用 50% 隨機選 copy，支持方案 A 的 null；方案 B 的座標層，最自然的時機是進入 CNA 階段時。

## 4. 缺口與沒查的

- 沒找到能調「cis 成簇距離與比例」的模擬器（GitHub 搜 kataegis／omikli／lesion segregation simulation 0 筆；PubMed 只找到觀測研究）。
- 沒讀程式：SMC-Het 的 Perl 框架、MutSigCV（MATLAB）、Srivatsa 2023（doi:10.1089/cmb.2023.0086）、Xome-Blender 程式、Severus（全文抓取失敗）、nanomonsv。
- tumorevo 的真值是不是 clone tree，沒讀完。
