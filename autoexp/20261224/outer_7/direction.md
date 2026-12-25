# 決定下一個研究方向

你沒有看過這個專案先前的紀錄，這是刻意的。不要讀 `autoexp/` 底下的 LOG、REVIEW、PROTOCOL，也不要讀 `research/findings.md`。程式一律用 Rust。不要寫報告檔，把答案當最後回覆的文字交回。
也不要上網。

## 目標
- 單一 bulk long read 樣本，把 SNV 分成 clone 群：**群數分對的樹要到 95%**；沒分對的樹，**群數最多差一群**。重點是 CCF 相近（差 < 0.10）的 clone 常被併成一群。
- 起點是目前最新的「HP＋read pair 聯合分群」與「聯合排樹」；可以改它們、組合別的特徵，或從原始資料取出還沒用過的資訊。
- 達不到 95% 時，要說清楚差在哪裡：是方法沒用到證據，還是資料裡沒有證據；以及要多少、哪一種資料才到得了。
- 使用者選的兩段目標：先在 40× 做到最好並量出上限；再找哪種資料組合（加深、更長 read、甲基化等）能到 95%；兩段都要求最多差一群。
- 評估單位：一棵模擬樹的一次 read 抽樣（混合 3、4、5 個 clone 與不同參數）。整棵樹的樹形完全一致是觀察指標，SNV 混群不計。

## 硬限制
- 方法的輸入只用單一 bulk 樣本的 read；單細胞與選殖株只能當驗證，不能當輸入
- 只讀 `/bip8_disk/boyu114/`、`/big8_disk/boyu114/`，以及使用者另外同意的 `/big8_disk/yungjen114/data/HG008/`（ONT／HiFi read）；原始資料唯讀，不下載大型公開資料
- 模擬不開假 SNV、讀錯、HP 錯標（使用者 2026-12-22），結果當上限報
- 評估只看群數與樹形，和真值完全相同才算對；真值檔只能用來評分
- `validation_20261223` 是凍結的驗證資料，不拿來調方法；看過的樹不當保留組
- 不 push、不發布、不合併回主線、不刪檔

## 資料摘要
- **模擬（有真值）**：diplosim（Rust，`/bip8_disk/boyu114/main_work/diplosim/`，`--help` 看參數）。一棵樹有 clone 樹、每個 clone 的 CCF、每個 SNV 屬於哪個 clone。轉檔後每棵樹一個 `in/` 資料夾：
  - `data_hp.tsv`：每個 SNV 的 `ref_counts alt_counts major_cn minor_cn tumour_content snv_hp cn_hp1 cn_hp2 ref_hp1 alt_hp1 ref_hp2 alt_hp2 ref_unphased alt_unphased segment_id`
  - `pairs.tsv`：同一條 read 蓋到的兩個 SNV：`mutation_i mutation_j hap n11 n10 n01 n00`（11＝兩個都有突變）
  - `segments.tsv`：片段的拷貝數狀態與比例；`truth.tsv`、`truth_tree.tsv`：真值，只能用來評分
  - 看格式可開 `/bip8_disk/boyu114/autoexp_runs/data/clone5_diag_20261224/` 裡任一棵（5 個 clone，已看過的樹）
  - 常用條件：1000 個 SNV、每 Mb 5 個、40×、read 20 kb、purity 1 或 0.6、拷貝數 1+1、主幹佔一半 SNV；沒有讀錯、沒有假 SNV
- **真實原始 read（唯讀）**：HCC1395 ONT 5 kHz tumor BAM，有 HP 標記與 5mC／5hmC 甲基化（MM／ML）標籤：`/bip8_disk/boyu114/longphase-s-origin/output/hcc1395_old_tagging_rerun/hcc1395_old_tagging.bam`（283 GB，HP 值 1、2、1-1、2-1、3）；HCC1395 ONT 另一批，純度 5 種，沒有甲基化標籤：`/big8_disk/boyu114/hcc1395_hp_split/tagged_t{10_n40,20_n30,30_n20,40_n10,50_n00}.cram`（參考序列 `/big8_disk/ref/GRCh38_no_alt_analysis_set.fasta`）。HCC1395 拷貝數很複雜，1+1 區很少
- **真實資料的結果表（唯讀）**：HG008 的 bulk 體細胞 VCF（ONT、HiFi）、8 株選殖株 VCF、119 顆單細胞 VCF：`/big8_disk/boyu114/benchmark_data/GIAB/HG008/`（單細胞和選殖株只能當驗證）；HG008 的 haploclone 輸入表：`/bip8_disk/boyu114/hg008_haploclone/input`、`/bip8_disk/boyu114/hg008_haploclone_pacbio/input`；8 株癌細胞株逐突變單倍型 `/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/`；CASTLE 拷貝數 `/big8_disk/boyu114/benchmark_data/CASTLE/`；ASCAT 結果 `/big8_disk/boyu114/hcc1395_ascat_5khz/`
- 工具：haploclone（Rust，`/bip8_disk/boyu114/haploclone/`，worktree 在 `/bip8_disk/boyu114/autoexp_runs/src/`）

## 手邊有的資料、論文、舊實驗
- [data] /big8_disk/Google_somatic_data/bams/H1437：H1437_Normal_ONT.GRCh38.sorted.cram、H1437_Normal_ONT.GRCh38.sorted.cram.crai、H1437_Tumor_ONT.GRCh38.sorted.cra
- [data] /big8_disk/Google_somatic_data/bams/H2009：H2009_Normal_ONT.GRCh38.sorted.cram、H2009_Normal_ONT.GRCh38.sorted.cram.crai、H2009_Tumor_ONT.GRCh38.sorted.cra
- [data] /big8_disk/Google_somatic_data/bams/HCC1395：HCC1395_Normal_ONT.GRCh38.sorted.cram、HCC1395_Normal_ONT.GRCh38.sorted.cram.crai、HCC1395_Tumor_ONT.50x.GRCh38.
- [data] /big8_disk/Google_somatic_data/bams/HCC1937：HCC1937_Normal_ONT.GRCh38.sorted.cram、HCC1937_Normal_ONT.GRCh38.sorted.cram.crai、HCC1937_Tumor_ONT.GRCh38.sort
- [data] /big8_disk/Google_somatic_data/bams/HCC1954：HCC1954_Normal_ONT.GRCh38.sorted.cram、HCC1954_Normal_ONT.GRCh38.sorted.cram.crai、HCC1954_Tumor_ONT.GRCh38.sort
- [data] /big8_disk/boyu114/benchmark_data/CASTLE：castle_benchmarks、castle_benchmarks.tar.gz、wakhan_zenodo_21611881
- [data] /big8_disk/boyu114/benchmark_data/CASTLE/castle_benchmarks：profiles_H1395、profiles_H1437、profiles_H2009、profiles_HCC1937、profiles_HCC1954、wakhan
- [data] /big8_disk/boyu114/benchmark_data/CASTLE/wakhan_zenodo_21611881：benchmarking.tar.gz、cna_profiles_visualization_castle.tar.gz、timing_scripts.tar.gz、tools_cmd.tar.gz
- [data] /big8_disk/boyu114/benchmark_data/COLO829：zenodo_3988185
- [data] /big8_disk/boyu114/benchmark_data/GIAB：HG002、HG008、stratifications_v3.6
- [data] /big8_disk/boyu114/benchmark_data/GIAB/HG008/bulk_somatic_tn：HKU_HiFi_ClairS-v0.4.1-SNV-INDEL_20241201、HKU_ONT_ClairS-v0.4.1-SNV-INDEL_20241201
- [data] /big8_disk/boyu114/benchmark_data/GIAB/HG008/clones：20240718p14、20240805p19
- [data] /big8_disk/boyu114/benchmark_data/GIAB/HG008/single_cell_vcf：NIST_Bioskryb_QC_measures.csv、README_Bioskryb-Ultima.md、giab-aws_HG008-bioskryb-ultima_data_manifest.tsv、vcf
- [data] /big8_disk/boyu114/benchmark_data/Kamizela2025_CML_colonies：Kamizela 2025 CML colonies（2026-11-30 下載）
- [data] /big8_disk/boyu114/benchmark_data/Liu2020_pipeline_variability：Liu 2020 Nat Commun 補充資料（2026-11-28 下載）
- [data] /big8_disk/boyu114/benchmark_data/Miles2020_scDNA_myeloid：Miles 2020 Nature scDNA（Tapestri）myeloid cohort：clone 組成
- [data] /big8_disk/boyu114/benchmark_data/Morita2020_AML_scDNA：Morita 2020 Nat Commun AML scDNA（Tapestri）：SCITE 樹＋bulk VAF
- [data] /big8_disk/boyu114/benchmark_data/PCAWG：PCAWG open-access 資料（2026-10-25 下載）
- [data] /big8_disk/boyu114/benchmark_data/PCAWG/CliPP_mdacc：raw、result
- [data] /big8_disk/boyu114/benchmark_data/PCAWG/icgc25k_open：clinical_and_histology、consensus_cnv、consensus_snv_indel、evolution_and_heterogeneity、quality_control_info、subc
- [data] /big8_disk/boyu114/benchmark_data/SEQC2：CNV、release_v1.0、release_v1.2.1
- [data] /big8_disk/boyu114/benchmark_data/SEQC2/CNV：SEQC_CNV_raw_data.zip、SPP、WGS、affy_array
- [data] /big8_disk/boyu114/benchmark_data/SEQC2/release_v1.0：HCC1395BL_highConfident_germline_variants.txt.gz
- [data] /big8_disk/boyu114/benchmark_data/SEQC2/release_v1.2.1：Difference between v1.2 and v1.2.1 VCF files
- [data] /big8_disk/boyu114/benchmark_data/T2T_Q100：GIAB_v5.0q、ONT_giab_2025.01
- [data] /big8_disk/boyu114/benchmark_data/TCGA_Raynaud2018：TCGA Raynaud 2018 補充表（2026-11-28 下載）
- [data] /big8_disk/boyu114/benchmark_data/TRACERx：TRACERx 公開處理後資料（2026-10-25 下載）
- [data] /big8_disk/boyu114/benchmark_data/TRACERx/AlBakir2023_zenodo7649257：extracted、metsFigures.zip
- [data] /big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002：derived_tsv、extracted、figurecode.zip
- [data] /big8_disk/boyu114/benchmark_data/TRACERx_Renal_Turajlic2018：TRACERx Renal（Turajlic 2018 Cell）補充表（2026-11-28 下載）
- [data] /big8_disk/boyu114/benchmark_data/Williams2022_MPN_phylogenies：Williams 2022 Nature MPN phylogenies（2026-11-30 下載）
- [data] /big8_disk/boyu114/benchmark_data/colo829_t2t_sohn2026：derived、somatic_snvs.vcf.gz、somatic_snvs.vcf.gz.tbi
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026：PRCGAP paper results
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/COLO829：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/H1437：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/H2009：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/H209：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/H2126：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/HCC1937：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/HCC1954：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/HG008：copynumber、genomic_overview、misassembly、point_mutation、ref_table
- [data] /big8_disk/boyu114/diplosim_sweep：b001_m010_k1、b001_m015_k1、b002_m010_k1、b002_m010_k10、b002_m020_k1、b003_m005
- [data] /big8_disk/boyu114/hcc1395_ascat_5khz：ASCAT_objects.Rdata、After_correction_HCC1395_5khz.germline.png、After_correction_HCC1395_5khz.tumour.png、Before
- [data] /big8_disk/boyu114/hcc1395_hp_split：hcc1395_hp_split（2026-10-25）
- [data] /big8_disk/boyu114/hg008_sc_tree_work：calls、cand、compare、extract.log、grouptree、grouptree_check
- [data] /big8_disk/boyu114/phyclone_dataset：PhyClone Benchmarking Datasets
- [data] /big8_disk/yungjen114/data/HG008/NIST：somatic-smvar_v0.4_20261006、somatic-stvar-CNV_v0.6_20261006
- [data] /big8_disk/yungjen114/data/HG008/ONT：ClairS_TO_ss_v0_3_0、HG008-N-D.bam、HG008-N-D.bam.bai、HG008-N-D_GRCh38-GIABv3_ONT-R1041-dorado_0.5.3_5mC_5hmC_94
- [data] /big8_disk/yungjen114/data/HG008/ONT_UL：ClairS_TO_ss_v0_3_0、HG008-T_GRCh38_GIABv3_ONT-UL-R10.4.1-dorado0.4.3_sup4.2.0_5mCG_5hmCG_54x_UCSC_20231031.bam
- [data] /big8_disk/yungjen114/data/HG008/PacBio：.done_ds、ClairS_TO_ssrs_v0_4_4、DeepSomatic_TO_v1_8_0、HG008-N-D.bam、HG008-N-D.bam.bai、HG008-N-D_PacBio-HiFi-Rev
- [experiment] autoexp/20261208/REVIEW.md：autoexp 20261208 總結
- [experiment] autoexp/20261208b/REVIEW.md：autoexp 20261208b 總結
- [experiment] autoexp/20261209/REVIEW.md：autoexp 20261209 總結
- [experiment] autoexp/20261210/REVIEW.md：autoexp 20261210 總結
- [experiment] autoexp/20261210b/REVIEW.md：autoexp 20261210b 總結
- [experiment] autoexp/20261211/REVIEW.md：autoexp 20261211 總結
- [experiment] autoexp/20261211b/REVIEW.md：autoexp 20261211b 總結
- [experiment] autoexp/20261211c/REVIEW.md：autoexp 20261211c 總結
- [experiment] autoexp/20261212/REVIEW.md：autoexp 20261212 總結
- [experiment] autoexp/20261212b/REVIEW.md：autoexp 20261212b 總結
- [experiment] autoexp/20261213/REVIEW.md：autoexp 20261213 總結
- [experiment] autoexp/20261213b/REVIEW.md：autoexp 20261213b 總結
- [experiment] autoexp/20261214/REVIEW.md：autoexp 20261214 總結
- [experiment] autoexp/20261215/REVIEW.md：autoexp 20261215 總結
- [experiment] autoexp/20261218/REVIEW.md：autoexp 20261218 總結
- [experiment] autoexp/20261221/REVIEW.md：autoexp 20261221 總結
- [experiment] lab_report/cooccurrence/2026-11-15_cooccurrence_sim_design：模擬 read 共現：設計建議（2026-11-15，只有設計，還沒實作）
- [experiment] lab_report/cooccurrence/2026-11-15_diplosim_c4_center：模擬：加入同一條 read 的共現，中心點有沒有改善（2026-11-15）
- [experiment] lab_report/cooccurrence/2026-11-15_diplosim_c4_density：模擬：SNV 密度要多高，共現才夠用（2026-11-15）
- [experiment] lab_report/cooccurrence/2026-11-15_hg008_c4_rebuild：HG008：加上同一條 read 的共現（C4），L111 能不能和 truncal 分開（2026-11-15）
- [experiment] lab_report/cooccurrence/2026-11-15_hg008_snv_pairs：HG008：ONT read 能跨過多少對 somatic SNV（2026-11-15）
- [experiment] lab_report/cooccurrence/2026-11-16_cooccurrence_oracle：加了共現以後的天花板：已知真值時最多能找回幾群（2026-11-16）
- [experiment] lab_report/cooccurrence/2026-11-17_clone3_group_level：3 群模擬：用群層級標準看，CCF 相近的群能不能分開、樹拓樸能不能全對（2026-11-17）
- [experiment] lab_report/cooccurrence/2026-11-17_cooccur_igv：read 共現：真實 HG008 read 和 diplosim 模擬並排看（2026-11-17）
- [experiment] lab_report/cooccurrence/2026-11-18_trunk_adjacent_cooccur：貼近主幹的群：已知真值時，共現能不能把它和主幹分開（2026-11-18）
- [experiment] lab_report/cooccurrence/2026-11-18_trunk_anchor_em：不給分群：用共現當錨點，貼近主幹的群找不找得回（2026-11-18）
- [experiment] lab_report/cooccurrence/2026-11-18_trunk_cooccur_ccf：用共現直接估貼近主幹那群的 CCF（2026-11-18）
- [experiment] lab_report/cooccurrence/2026-12-12_real_ont_pair_coverage：真實 ONT 細胞株：多少 SNV 有 long read 跨過的配對、而且合法（2026-12-12）
- [experiment] lab_report/haploclone_reconstruction/2026-10-25_hp_a1a2_vs_base：HP emission A1／A2 與 PhyClone 基線比較（2026-10-25）
- [experiment] lab_report/haploclone_reconstruction/2026-10-27_v4_evaluator：V4 評估程式：重現 PhyClone 論文的 V-measure 與 AD F-score（2026-10-27）
- [experiment] lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_first_run：diplosim SNV-only → haploclone 重建：第一次試跑（2026-11-12）
- [experiment] lab_report/haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base：diplosim SNV-only：haploclone 加 HP（A1）和不加 HP（base）有沒有差別（2026-11-12）
- [experiment] lab_report/haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat：diplosim SNV-only：一次改一個參數，看 HP（A1）在哪些條件下改善重建（2026-11-14；11 組全部完成，11-15 整理）
- [experiment] lab_report/haploclone_reconstruction/2026-11-15_close_ccf_oracle：CCF 相近的群：只看 read 計數，最多能找回幾群（天花板）（2026-11-15）
- [experiment] lab_report/haploclone_reconstruction/2026-11-16_haploclone_truth_score：haploclone 自己的評分：真值樹和它找到的 MAP 樹，哪個分數高（2026-11-16）
- [experiment] lab_report/haploclone_reconstruction/2026-11-16_hp_gain_by_ccf：加 HP 的好處是不是集中在高 CCF 的群（2026-11-16）
- [experiment] lab_report/haploclone_reconstruction/2026-11-17_c08_search_vs_score：3 群模擬（c08）：重建失敗是資料、評分還是搜尋的問題（2026-11-17）
- [experiment] lab_report/haploclone_reconstruction/2026-11-18_group_level_by_gap：群層級評分：依 CCF 差重看 CCF 相近的群有沒有分開（2026-11-18）
- [experiment] lab_report/haploclone_reconstruction/2026-11-20_pure_tumor_baseline：單純條件基準：純腫瘤、固定深度，haploclone 找不找得回 clone 數與樹形（2026-11-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-06_jobs_timing：haploclone 批次的 `--jobs` 計時（2026-12-06）
- [experiment] lab_report/haploclone_reconstruction/2026-12-07_float_variants：haploclone 三種加速改法的浮點數差異（2026-12-07，進行中）
- [experiment] lab_report/haploclone_reconstruction/2026-12-11_cn_purity_longread：拷貝數 × 純度下，long read 特徵能不能讓 haploclone 建得更好（autoexp 20261211）
- [experiment] lab_report/haploclone_reconstruction/2026-12-11b_subclonal_cn_design_cooc：subclone 拷貝數、設計樹、深度與共現：long read 特徵在哪裡有用（autoexp 20261211b）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12_longread_features_vs_depth：long read 的哪些特徵比加深更有用（autoexp 20261211c）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12b_clustering_information：單一 bulk 樣本的分群還能改善多少（autoexp 20261212）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp：特徵檢查 1：HP 分相對重建演化樹有沒有用（2026-12-12，計畫先寫定）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12d_feature_eval_pairs：特徵檢查 2：讀數配對對 haploclone 重建有沒有用（2026-12-12，計畫先寫定）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12e_pair_split：用讀數配對拆預先分群（原型，2026-12-12）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12f_feature_eval_cn：特徵檢查 3：拷貝數區域裡重測 HP 和讀數配對（2026-12-12，計畫先寫定）
- [experiment] lab_report/haploclone_reconstruction/2026-12-12g_1plus1_failures：1+1 固定參數下 22 棵重建失敗的樹：誰的錯、能救回幾棵（autoexp 20261212b，2026-12-12～13）
- [experiment] lab_report/haploclone_reconstruction/2026-12-15_ccf_gap_limit：HP 預先分群的資訊上限：兩個 clone 的 CCF 差多少會被合併（2026-12-15）
- [experiment] lab_report/haploclone_reconstruction/2026-12-15_pairs_only：第 9 頁補充：HP 預先分群後，樹形只靠讀數配對（2026-12-15）
- [experiment] lab_report/haploclone_reconstruction/2026-12-17_bayes_k：群數怎麼選：固定 α vs 動態門檻（貝氏決策）vs 上限（2026-12-17）
- [experiment] lab_report/haploclone_reconstruction/2026-12-19_genome_scale：剩下的 11 棵：把模擬範圍從 200 Mb 放大到真實的 1+1 區（1 Gb）（2026-12-19～20，1 Gb 已跑完；200 Mb 對照已跑完；3 Gb 聯合分群跑完 6 棵）
- [experiment] lab_report/haploclone_reconstruction/2026-12-19_joint_same_reads：HP＋read pair 聯合分群：固定 50 棵、無讀錯、條數與配對來自同一批 read（2026-12-19）
- [experiment] lab_report/haploclone_reconstruction/2026-12-20_close_ccf：CCF 太接近（差 < 0.10）：為什麼有的解得開、有的不行（2026-12-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-20_joint_fresh50：新的 50 棵樹驗證聯合分群與聯合排樹（2026-12-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-20_joint_rule：聯合分群加上硬規則「出現 10 或 01 就不能同群」，兩批 50 棵重跑（2026-12-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-20_joint_rust：聯合分群移進 haploclone（Rust）：和 Python 版比對（2026-12-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-20_purity：purity 0.3–1.0 對重建的影響：聯合分群＋聯合排樹，原 50＋新 50 棵（2026-12-20）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_autoexp_retro：autoexp 20261221 覆盤：read pair 證據有沒有被用到（2026-12-22，看過資料才做的分析）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_cn_fix：修正拷貝數轉檔＋整段拷貝數，10 棵不挑難度的新樹（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_l30_wrong_trees：主幹以下的相近父子：為什麼 30 棵有 17 棵答錯（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_loh_length_clean：子群 LOH 長度 30 Mb 和 95 Mb，沒有雜訊（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_loss_evidence：把「子群丟掉一段染色體」放進聯合分群（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_loss_model_fix：丟失證據：修正「量錯」的假設，並用新模擬樹驗證（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_no_pair_features：父子之間沒有 read pair 時，還有什麼特徵能證明是兩群（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_parent_child_compare：兩棵父子樹 CCF 差相近，為什麼一棵分得開、一棵不行（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-22_proof_split：用 read 證明（10＋01、沒有 11）拆開 CCF 相近的兄弟 clone：固定參數，10 棵樹（2026-12-22）
- [experiment] lab_report/haploclone_reconstruction/2026-12-23_cnloh_clean：子群的 copy-neutral LOH（1+1 → 0+2），沒有雜訊（2026-12-23）
- [experiment] lab_report/haploclone_reconstruction/2026-12-23_kept_hp_model：1+1 → 0+2 時，留下的 HP 有 2 份的模型；和低 CCF 兄弟為什麼分不開（2026-12-23）
- [experiment] lab_report/haploclone_reconstruction/2026-12-23_sibling_loh_clean：兄弟 clone 中有一個帶 LOH，沒有雜訊（2026-12-23）
- [experiment] lab_report/haploclone_reconstruction/2026-12-23_validation_sets：獨立驗證集：五組模擬參數、每組 50 棵新樹，舊版／新版／PhyClone 跑同一批資料（2026-12-23）
- [experiment] lab_report/haploclone_reconstruction/2026-12-24_clone5_undersplit：5 個 clone 為什麼在分群時少分（2026-12-24）
- [experiment] lab_report/hcc1395/2026-10-25_seqc2_hcc1395_measured_purity：HCC1395 ONT subsample 的實測 purity（SEQC2 真值，2026-10-25）
- [experiment] lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz：HCC1395 ONT 5kHz 的 ASCAT（long read，重跑 2026-08 分析，2026-10-30）
- [experiment] lab_report/hcc1395/2026-10-31_hcc1395_ppc_tuning：2026-10-31_cn_state_ascat_vs_diplosim、2026-10-31_ppc_distance_score
- [experiment] lab_report/hcc1395/2026-10-31_hcc1395_purity_holdout：2026-11-01_clairs_detection_curve、2026-11-01_diplosim_purity_summary、2026-11-03_diplosim_mask_ig_loci、2026-11-
- [experiment] lab_report/hcc1395/real_tables：HCC1395 t50 真實資料表
- [experiment] lab_report/hg008_data/2026-12-03_ont_vs_ul_read_length：HG008 ONT vs ONT ultra-long：同一段 400 kb 的真實 reads（2026-12-03）
- [experiment] lab_report/hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance：HG008：祖先的 SNV 在後代 clone 裡，是否還在同一條同源染色體上（2026-11-20）
- [experiment] lab_report/hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance：HG008 copy number 1+1 區：main clone 的 SNV 有沒有被每個 subclone 繼承、而且留在同一條 HP（2026-11-23）
- [experiment] lab_report/hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance：HG008 全基因組：main clone 的 SNV 在各株 clone 是否留在同一條 HP（2026-11-24）
- [experiment] lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin：HG008 八株的 97.7% HP 一致率是怎麼來的（2026-11-25）
- [experiment] lab_report/hg008_tree/2026-10-25_hg008_truth_tree_plausibility：HG008 真實腫瘤統計：檢查 HP-aware 真值樹的事件是否真實（2026-10-25）
- [experiment] lab_report/hg008_tree/2026-11-07_hg008_sc_check：HG008：用 119 顆單細胞檢查重建的 clone 樹（2026-11-07）
- [experiment] lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild：HG008：從 8 株 clone 重建演化樹，並和 diplosim 對照（2026-11-07）
- [experiment] lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild：HG008 bulk 重建 vs 參考樹：規劃（2026-11-13）
- [experiment] lab_report/hg008_tree/2026-11-22_hg008_sc_independent_tree：HG008：只用 119 顆單細胞獨立建樹，和 8 株參考樹比（2026-11-22，第一輪）
- [experiment] lab_report/hg008_tree/2026-11-26_hg008_full_tree_composition：HG008 完整 8 株樹的 SNV 組成，不限 1+1（2026-11-26）
- [experiment] lab_report/hg008_tree/2026-11-26_hg008_signature_batch：HG008 8 株：mutational signature、批次與樹、bulk truncal 比例（2026-11-26）
- [experiment] lab_report/hg008_tree/2026-12-03_clone_tree_in_p23_bulk：8 株樹的分支在 Liss p23 bulk 裡看得到嗎？（2026-12-03）
- [experiment] lab_report/hg008_tree/2026-12-03_phyclone_input：HG008 p23 bulk → PhyClone 輸入檔（2026-12-03，只準備資料，還沒跑）
- [experiment] lab_report/hg008_tree/2026-12-22_hg008_bulk_loss_run：HG008 bulk 小規模：haploclone 加上丟失證據，能不能分開主幹和 A 支系（2026-12-22）
- [experiment] lab_report/hg008_tree/2026-12-22_hg008_loss_signal：HG008 真實資料：丟失的 HP 上，看得到祖先突變嗎（2026-12-22）
- [experiment] lab_report/hp_snv_ratio/2026-10-25_hcc1395_hp_split：HCC1395 ONT：真實 somatic SNV 的 HP 拆分訊號（2026-10-25）
- [experiment] lab_report/hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio：COLO829：體細胞 SNV 在兩條單倍型上的比例（2026-11-06）
- [experiment] lab_report/hp_snv_ratio/2026-11-06_colo829_loss_events：COLO829：突變比例不平衡背後發生了什麼事件（2026-11-06）
- [experiment] lab_report/hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio：HG008：體細胞 SNV 在兩條單倍型上的比例（2026-11-06）
- [experiment] lab_report/hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio：PRCGAP 8 株細胞株：體細胞 SNV 在兩條單倍型上的比例（2026-11-06）
- [experiment] lab_report/hp_snv_ratio/2026-11-07_hg008_giab_hap_concordance：HG008：PRCGAP 和 GIAB benchmark 的單倍型對照（2026-11-07）
- [experiment] lab_report/hp_snv_ratio/2026-11-07_snv_hp_independence：相鄰體細胞 SNV 在兩條單倍型上是否獨立（2026-11-07）
- [experiment] lab_report/hp_snv_ratio/2026-11-10_colo829_hp_depth_snv：COLO829 T2T：HP 深度越高，SNV 是否越多（2026-11-10）
- [experiment] lab_report/hp_snv_ratio/2026-11-10_prcgap_snv_vs_hap_depth：PRCGAP 8 株：haplotype 的 depth 越高，SNV 越多嗎？（2026-11-10）
- [experiment] lab_report/sim_vs_real/2026-11-19_hg008_tree_count_check：把 HG008 的樹給 diplosim 的計數模型（2026-11-19）
- [experiment] lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic：1+1 區 SNV：真實 HG008 對 diplosim 的 HP 分配與計數特徵（2026-11-19）
- [experiment] lab_report/sim_vs_real/2026-11-19_pure_tumor_vaf：純腫瘤 VAF 分布：HG008 long read 對 diplosim（2026-11-19）
- [experiment] lab_report/sim_vs_real/2026-11-21_hcc1395_vs_diplosim_1p1：HCC1395 1+1 區的真實 HP 計數 vs diplosim 固定參數模擬（2026-11-21）
- [experiment] lab_report/sim_vs_real/2026-11-23_hg008_params_diplosim：HG008 參數輸入 diplosim：模擬 bulk 和真實 1+1 bulk 接不接近（2026-11-23，計劃）
- [experiment] lab_report/sim_vs_real/2026-11-24_diplosim_hg008_like：diplosim 照 HG008 設定：模擬樹哪裡像 HG008、哪裡不像（2026-11-24，已被 11-23 方案 C 取代）
- [experiment] lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology：PCAWG 各癌別的 truncal（clonal）SNV 比例範圍（2026-11-27）
- [experiment] lab_report/sim_vs_real/2026-11-27_truncal_sweep_topology：只調 truncal 比例（0.37–0.90），看 diplosim 真值樹的拓樸（2026-11-27）
- [experiment] lab_report/sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones：Liu 2020：同一個腫瘤換 pipeline，clone 數和 clonal 比例會一起變嗎？（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones：Miles 2020 單細胞 panel：truncal 比例 vs clone 數（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-28_morita2020_sc_truncal_vs_clones：Morita 2020 單細胞 panel：truncal 比例 vs clone 數，加 bulk 對照（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones：PCAWG：truncal（clonal）SNV 比例和偵測到的 subclone 數，控制偵測力、突變量、癌別後還相關嗎？（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones：TCGA（Raynaud 2018）：clonal 突變比例和 clone 數，控制深度、突變量、purity 後還相關嗎？（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones：TRACERx421：truncal 突變比例和 subclone 數，控制取樣區域數、purity、TMB 後還相關嗎？（2026-11-28）
- [experiment] lab_report/sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape：Morita 2020 單細胞樹：樹形類別 vs bulk truncal 比例（第 9 頁的同一套統計，2026-11-30）
- [experiment] lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml：單細胞 colony 樹：trunk 比例相近時樹形是否不同（MPN 12 位、CML 8 位）（2026-11-30）
- [experiment] lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape：同癌別、truncal 比例相近時，樹形類別有沒有不同？TRACERx421 + TCGA（2026-11-30）
- [experiment] lab_report/sim_vs_real/2026-12-06_five_datasets_method_check：其他五組資料：subclone 數怎麼估？換方法、去掉定義效應後，truncal 比例和 subclone 數還負相關嗎？（2026-12-06）
- [experiment] lab_report/sim_vs_real/2026-12-06_liu2020_pipeline_effect：Liu 2020：同一個腫瘤換 pipeline，subclone 數和 truncal 比例變多少？哪一步影響最大？（2026-12-06）
- [experiment] lab_report/sim_vs_real/2026-12-07_a1_cn_hp_layer：A1：開拷貝數後，新舊模擬器在 HP 層和總 VAF 上和三株細胞比（2026-12-07）
- [experiment] lab_report/sim_vs_real/2026-12-07_vaf_reachability：diplosim 用各細胞株自己的參數，總 VAF 直方圖能不能像真實？（2026-12-07）
- [experiment] lab_report/sim_vs_real/2026-12-10_autoexp_multi_cancer_realism：diplosim 跨癌種逼真度：演化樹與 long read bulk（autoexp 20261210）
- [experiment] lab_report/sim_vs_real/2026-12-10b_noise_ablation：diplosim 雜訊特徵對建樹的影響、`--noise-profile ont`、bulk 逼真度續（autoexp 20261210b）
- [experiment] lab_report/sim_vs_real/2026-12-12_conipher_vs_diplosim_longread：新舊模擬器 vs 真實 long read：CONIPHER＋事後補 long read 層 vs diplosim（2026-12-12，計畫）
- [experiment] lab_report/sim_vs_real/2026-12-22_subclonal_loss_frequency：真實腫瘤的子群，有多常自己丟掉一大段染色體（2026-12-22）
- [experiment] lab_report/simulator_choice/2026-10-22_pairtree_conipher_sim_rerun：重跑 Pairtree 與 CONIPHER 的模擬資料生成程式
- [paper] research/literature/papers/A01_ovarian_cfDNA_2025：A01 — 病人 single-cell DNA 參考樹與 cfDNA 演化追蹤
- [paper] research/literature/papers/A02_sprinter_2025：A02 — SPRINTER：病人單細胞樹、細胞週期與轉移
- [paper] research/literature/papers/A03_pancreatic_snDNA_2023：A03 — 胰臟癌病人 single-nucleus SNV＋CNV 演化樹
- [paper] research/literature/papers/A04_aml_strandseq_2024：A04 — CK-AML 的 chromosome-length haplotype 與單細胞 SV 樹
- [paper] research/literature/papers/A05_mpal_multiome_2024：A05 — MPAL 的 single-cell DNA mutation tree 與 phenotype
- [paper] research/literature/papers/B01_melanoma_longread_2026：B01｜23 個單細胞衍生小鼠 melanoma sublines 的 ONT 演化樹
- [paper] research/literature/papers/B03_singlecell_mutational_processes_2022：B03｜SIGNALS：真實／PDX scDNA 的 haplotype-specific CN 演化，ONT 為正交驗證
- [paper] research/literature/papers/B04_lung_longread_phasing_2022：B04｜真實肺癌病人：long-read mutation partial order、候選 topology 篩選與 scDNA 驗證
- [paper] research/literature/papers/B05_medicc2_2022：B05 — MEDICC2：把 haplotype-specific CN、LOH 與 WGD 直接用於樹重建
- [paper] research/literature/papers/B07_numbat_2022：B07 — Numbat：把 haplotype／allele-specific CN 與 LOH 用於 single-cell 樹
- [paper] research/literature/papers/B10_lung_stepwise_longread_2023：fulltext.md、paper.xml
- [paper] research/literature/papers/L01_baker_rocit_hifi_2026：L01 Baker 2026 bioRxiv：6 個人類腫瘤（2 prostate、4 ovarian）的 PacBio HiFi bulk，用 DPClust 對 long-read SNV 分群
- [paper] research/literature/papers/L02_diaz_hgsoc_recurrence_ont_2026：L02 Diaz 2026 J Transl Med：32 位 HGSOC 病人的原發＋復發腫瘤 WGS，5 個腫瘤加做 ultra-long ONT
- [paper] research/literature/papers/M01_phyclone_2025：M01 PhyClone（Hurtado, Bouchard-Côté, Roth；Bioinformatics 2025）
- [paper] research/literature/papers/M04_pharming_2026：M04 Pharming（Weber et al., J Comput Biol 2026）閱讀筆記
- [paper] research/literature/papers/M05_tusv_ext_2022：M05 TUSV-ext（Fu et al., Bioinformatics 2022, ISMB）閱讀筆記
- [paper] research/literature/papers/M06_phylex_2023：M06 PhylEx（Jun et al., Nat Commun 2023）閱讀筆記
- [paper] research/literature/papers/M07_smchet_benchmark_2024：M07 SMC-Het DREAM Challenge（Salcedo, Tarabichi et al., Nat Biotechnol 2024/2025）閱讀筆記
- [paper] research/literature/papers/M08_bitphylogeny_2015：M08 BitPhylogeny（Yuan, Sakoparnig, Markowetz, Beerenwinkel；Genome Biology 2015）
- [paper] research/literature/papers/M09_spruce_2016：M09 SPRUCE（El-Kebir, Satas, Oesper, Raphael；Cell Systems 2016）
- [paper] research/literature/papers/M10_sapling_2024：M10 Sapling（Qi, Schmidt, El-Kebir；Algorithms for Molecular Biology 2026，前身 WABI 2024）
- [paper] research/literature/papers/M11_myclone_2025：M11 MyClone（Guo, Lv, Lan, Qian, Ma, Chen；BMC Bioinformatics 2025）
- [paper] research/literature/papers/M12_orchard_2024：M12 Orchard（Kulman, Kuang, Morris；PLoS Comput Biol 2024）
- [paper] research/literature/papers/M13_pairtree_2022：M13 Pairtree（Wintersinger … Morris；Blood Cancer Discov 2022＋STAR Protocols 2022）
- [paper] research/literature/papers/M14_calder_2019：M14 CALDER（Myers, Satas, Raphael；Cell Systems 2019）
- [paper] research/literature/papers/M15_fastbe_2024：M15 fastBE（Schmidt, Raphael；PLoS Comput Biol 2024）
- [paper] research/literature/papers/M16_fastppm_2025：M16 fastppm（Schmidt, Qi, Raphael, El-Kebir；Bioinformatics 2025，ISMB）
- [paper] research/literature/papers/M17_submarine_2021：M17 SubMARine（Sundermann, Wintersinger, Rätsch, Stoye, Morris；PLoS Comput Biol 2021）
- [paper] research/literature/papers/M19_decifer_2021：M19 DeCiFer（Satas, Zaccaria, El-Kebir, Raphael；Cell Systems 2021）
- [paper] research/literature/papers/M20_detopt_2024：M20 DETOPT（Wu, Joshi, Robinson, Robbins, Schwartz, Sahinalp, Malikić；bioRxiv 2024）
- [paper] research/literature/papers/M21_retcher_2024：M21 RETCHER（Wang, Fang, Wang, Kong, Liang, Tao；Briefings in Bioinformatics 2024）
- [paper] research/literature/papers/M22_sclust_2018：M22 Sclust（Cun, Yang, Achter, Lang, Peifer；Nature Protocols 2018）
- [paper] research/literature/papers/M23_cnaqc_2024：M23 CNAqc（Antonello …, Caravagna；Genome Biology 2024；bioRxiv 2021）
- [paper] research/literature/papers/M24_hatchet_2020：M24 HATCHet（Zaccaria & Raphael；Nat Commun 2020）
- [paper] research/literature/papers/M25_chisel_2021：M25 CHISEL（Zaccaria & Raphael；Nat Biotechnol 2021）
- [paper] research/literature/papers/M26_refphase_2023：M26 Refphase（Watkins et al.；PLoS Comput Biol 2023）
- [paper] research/literature/papers/M27_alpaca_2025：M27 ALPACA（Pawlik et al.；Nature 2025）
- [paper] research/literature/papers/M29_pyclone_vi_2020：M29 PyClone-VI（Gillis & Roth；BMC Bioinformatics 2020）
- [paper] research/literature/papers/M30_bamse_2019：M30 BAMSE（Toosi, Moeini, Hajirasouliha；BMC Bioinformatics 2019）
- [paper] research/literature/papers/M31_pastri_2017：M31 PASTRI（Satas & Raphael；Bioinformatics／ISMB 2017）
- [paper] research/literature/papers/M32_pictograph_2022：M32 PICTograph（Zheng, Niknafs, Wood, Karchin, Scharpf；Bioinformatics 2022）
- [paper] research/literature/papers/M33_sigtracer_2021：M33 SigTracer（Matsutani & Hamada；NAR Genom Bioinform 2021）
- [paper] research/literature/papers/M34_arborist_2026：M34 Arborist（Weber … Van Loo；bioRxiv 2026）
- [paper] research/literature/papers/M35_bscite_2019：M35 B-SCITE（Malikić, Jahn, Kuipers, Sahinalp, Beerenwinkel；Nat Commun 2019）
- [paper] research/literature/papers/M36_scarlet_2020：M36 SCARLET（Satas, Zaccaria, Mon, Raphael；Cell Systems 2020）
- [paper] research/literature/papers/M37_conet_2022：M37 CONET（Markowska … Szczurek；Genome Biology 2022）
- [paper] research/literature/papers/M38_paction_2022：M38 PACTION（Sashittal, Zaccaria, El-Kebir；Algorithms Mol Biol 2022；會議版 WABI 2021）
- [paper] research/literature/papers/M39_conipher_2024：M39 CONIPHER（Grigoriadis et al.；Nature Protocols 2024）
- [paper] research/literature/papers/M40_tracerx421_2023：M40 TRACERx421 肺癌演化（Frankell et al.；Nature 2023）
- [paper] research/literature/papers/M41_themis_2017：M41 THEMIS（Liu et al.；Scientific Reports 2017）
- [paper] research/literature/papers/M42_sundermann_thesis_2019：M42 Lineage-Based Subclonal Reconstruction of Cancer Samples（Sundermann；Bielefeld 博士論文 2019）
- [paper] research/literature/papers/M43_sarc032_ctdna_2026：M43 SU2C-SARC032 個人化 ctDNA（Subramanian et al.；J Clin Oncol 2026）
- [paper] research/literature/papers/P01_postzygotic_pedigree_2019：P01｜早期胚胎的 postzygotic SNV 大致各半落在父源與母源 haplotype；germline DNM 約 80% 來自父親
- [paper] research/literature/papers/P02_mz_twins_2021：P02｜同卵雙胞胎的早期發育突變：摘要沒報親代 haplotype 分布，父母各半的數字未核對
- [paper] research/literature/papers/P03_ceph1463_pedigree_2025：P03｜long read 四代家族：postzygotic SNV 沒有顯著父源偏向（1.38:1，P = 0.09）；germline DNM 81.4% 父源
- [paper] research/literature/papers/P04_biallelic_mutations_2022：P04｜biallelic 突變證明兩條親代同源染色體會在同一位點各自突變；本文沒有比較兩條親代的突變量
- [paper] research/literature/papers/P05_lcl_inactive_x_2023：P05｜LCL 中 Xi 的突變率是 Xa 的 1.78 倍；Xa 和體染色體沒有顯著差異；文字沒有報告體染色體父母差異
- [paper] research/literature/papers/P06_pancancer_chrX_2020：P06｜女性腫瘤的 X 突變負荷較高，作者歸因於 Xi；沒有定相，Xi 偏向是間接推論
- [paper] research/literature/papers/P07_hg008_complete_genome_2026：P07｜HG008 的 chrX_hap2（大致是 Xi）SNV 與 indel 較多；體染色體 hap1／hap2 只有密度圖，沒有比例檢定
- [paper] research/literature/papers/P08_jak2_46_1_kilpivaara_2009：P08｜JAK2 V617F 多半發生在帶 rs10974944 G allele 的那條 haplotype 上（45 例中 38 例）
- [paper] research/literature/papers/P09_jak2_46_1_olcaydu_2009：P09｜somatic JAK2 V617F 在兩條親代 allele 之間分布不隨機；作者推測某個 haplotype 較易受 somatic mutagenesis（只讀摘要）
- [paper] research/literature/papers/P10_apc_i1307k_laken_1997：P10｜APC I1307K（germline T>A）造成一小段 hypermutable 區，是 germline allele 局部提高 somatic 突變率的經典例子（只讀摘要）
- [paper] research/literature/papers/P11_cis_mutators_2026：P11｜1,662 個 LCL 中找到 35 個 mutQTL；其中 2 個被稱為 cis-mutator，但摘要沒說是否證明多出的突變在同一條 haplotype（只讀摘要）
- [paper] research/literature/papers/P12_prcgap_8lines_2026：P12｜PRCGAP：8 株癌細胞株在正常細胞自身組裝上做 haplotype 解析的體細胞變異；作者沒有比較兩條 haplotype 的 SNV 數量
- [paper] research/literature/papers/P13_colo829_t2t_2026：P13｜COLO829 近 T2T：用配對正常 COLO829BL 的 diploid 組裝看黑色素瘤的體細胞變異；作者沒有比較兩條 haplotype 的 SNV 數量，也沒有親源
- [paper] research/literature/papers/R01_mcpherson_hgsoc_2016：R01 — McPherson 2016 HGSOC：PhyClone 真實資料真值樹的來源
- [paper] research/literature/papers/S01_wang_nucseq_breast_2014：S01 Wang 2014 Nature：Nuc-Seq 單核定序（ER+ 與 TNBC 乳癌各 1 位）
- [paper] research/literature/papers/S02_liu_longread_melanoma_sublines_2026：S02 Liu、Goretsky 2026 Nat Commun：23 株單細胞衍生小鼠黑色素瘤 sublines 的 Nanopore long read
- [paper] research/literature/papers/S03_hughes_saml_singlecell_2014：S03 Hughes 2014 PLoS Genet：3 位 secondary AML，用單細胞檢查 bulk 推的克隆結構
- [paper] research/literature/papers/S04_adhikari_wes_vs_scdna_aml_2025：S04 Adhikari 2025 CSBJ：6 位 AML，同一樣本比 WES（bulk）與 Tapestri scDNA 的 clone 數
- [paper] research/literature/papers/S05_miles_myeloid_scdna_2020：S05 Miles 2020 Nature：146 個樣本／123 位病人（CH、MPN、AML）的 Tapestri 單細胞突變
- [paper] research/literature/papers/S06_zhang_pdac_sndna_2026：S06 Zhang、Sashittal 2026 Nat Genet：24 個胰臟腫瘤、137,491 顆 single nucleus 的 targeted snDNA-seq
- [paper] research/literature/papers/S20_vanegeren_et_hsc_lineage_2021：S20 Van Egeren 等 2021：JAK2 ET 病人 HSC／MPP 單細胞衍生 colony 譜系樹（Cell Stem Cell）
- [paper] research/literature/papers/S21_williams_mpn_phylogenies_2022：S21 Williams 等 2022：MPN 病人造血 colony 譜系樹（Nature）
- [paper] research/literature/papers/S22_kamizela_cml_colonies_2025：S22 Kamizela 等 2025：慢性骨髓性白血病（CML）造血 colony 譜系樹（Nature）
- [paper] research/literature/papers/S23_steemers_burkitt_scwgs_2026：S23 Steemers 等 2026：Burkitt lymphoma 單細胞 WGS（Nat Commun）
- [paper] research/literature/papers/S24_bertrums_tmn_platinum_2024：S24 Bertrums 等 2024：兒童治療相關骨髓腫瘤（t-MN）單細胞 WGS 譜系樹（Nat Commun）
- [paper] research/literature/papers/S25_vanegeren_fap_polyclonal_2026：S25 Van Egeren 等 2026：FAP 癌前息肉的多克隆起源，含單一 crypt WGS（Nature）
- [paper] research/literature/papers/S41_nishimura_breast_lcm_2023：S41 — Nishimura T, Kakiuchi N, Yoshida K, et al. Evolutionary histories of breast cancer and related clones. N
- [paper] research/literature/papers/S42_gao_tnbc_punctuated_2016：S42 — Gao R, Davis A, McDonald TO, et al. Punctuated copy number evolution and clonal stasis in triple-negativ
- [paper] research/literature/papers/S43_minussi_tnbc_act_2021：S43 — Minussi DC, Nicholson MD, Ye H, et al. Breast tumours maintain a reservoir of subclonal diversity during
- [paper] research/literature/papers/T01_hessey_tracerx_met_2026：T01 — Hessey S, Bunkum A, Huebner A, et al. Evolutionary characterization of lung cancer metastasis. Nature 20
- [paper] research/literature/papers/T02_turajlic_tracerx_renal_met_2018：T02 — Turajlic S, Xu H, Litchfield K, et al. Tracking Cancer Evolution Reveals Constrained Routes to Metastase
- [paper] research/literature/papers/T03_hu_curtis_pm_clonality_2020：T03 — Hu Z, Li Z, Ma Z, Curtis C. Multi-cancer analysis of clonality and the timing of systemic spread in pair
- [paper] research/literature/papers/T04_spain_melanoma_postmortem_2023：T04 — Spain L, Coulton A, Lobon I, et al. Late-Stage Metastatic Melanoma Emerges through a Diversity of Evolut
- [paper] research/literature/papers/T05_sun_between_region_divergence_2017：T05 — Sun R, Hu Z, Sottoriva A, et al. Between-region genetic divergence reflects the mode and tempo of tumor 
- [paper] research/literature/papers/T06_sottoriva_big_bang_2015：T06 — Sottoriva A, Kang H, Ma Z, et al. A Big Bang model of human colorectal tumor growth. Nat Genet 2015;47:2
- [paper] research/literature/papers/T07_yates_breast_multiregion_2015：T07 — Yates LR, Gerstung M, Knappskog S, et al. Subclonal diversification of primary breast cancer revealed by
- [paper] research/literature/papers/T08_murugaesu_eac_multiregion_2015：T08 — Murugaesu N, Wilson GA, Birkbak NJ, et al. Tracking the genomic evolution of esophageal adenocarcinoma t
- [paper] research/literature/papers/T09_mitchell_tracerx_renal_timing_2018：T09 — Mitchell TJ, Turajlic S, Rowan A, et al. Timing the Landmark Events in the Evolution of Clear Cell Renal
- [paper] research/literature/papers/T10_mullen_pdac_forest_2025：T10 — Mullen KM, Hong J, Attiyeh MA, et al. The Evolutionary Forest of Pancreatic Cancer. Cancer Discov 2025;1
- [paper] research/literature/papers/T11_mcgranahan_clonal_status_2015：T11 — McGranahan N, Favero F, de Bruin EC, et al. Clonal status of actionable driver events and the timing of 
- [paper] research/literature/papers/T20_raynaud_pancancer_ith_2018：T20 Raynaud et al. 2018 PLoS Genet：泛癌 ~6,000 個 TCGA 腫瘤的 clone 數與 clonal／subclonal 突變數
- [paper] research/literature/papers/T21_salcedo_smchet_benchmark_2025：T21 Salcedo, Tarabichi et al. 2025 Nat Biotechnol：SMC-Het 單樣本 subclonal reconstruction 群眾 benchmark
- [paper] research/literature/papers/T22_salcedo_scoring_standards_2020：T22 Salcedo et al. 2020 Nat Biotechnol：subclonal reconstruction 評分標準
- [paper] research/literature/papers/T23_liu_pipeline_variability_2020：T23 Liu et al. 2020 Nat Commun：突變偵測工具對 subclonal reconstruction 的影響
- [paper] research/literature/papers/T24_tarabichi_practical_guide_2021：T24 Tarabichi et al. 2021 Nat Methods：subclonal reconstruction 實務指南
- [paper] research/literature/papers/T25_caravagna_mobster_2020：T25 Caravagna et al. 2020 Nat Genet：MOBSTER，neutral tail 與 subclonal reconstruction
- [paper] research/literature/papers/T26_martinezjimenez_primary_vs_met_2023：T26 Martínez-Jiménez et al. 2023 Nature：泛癌 primary vs metastatic WGS 比較
- [paper] research/literature/papers/T27_priestley_hmf_metastatic_2019：T27 Priestley et al. 2019 Nature：Hartwig 2,520 個轉移腫瘤 WGS
- [paper] research/literature/papers/T28_miller_sciclone_2014：T28 Miller et al. 2014 PLoS Comput Biol：SciClone
- [paper] research/literature/papers/T29_coggan_lung_abm_competition_2025：T29 Coggan, McGranahan et al. 2025 bioRxiv 預印本：肺癌 3D agent-based 模擬與細胞競爭
- [paper] research/literature/papers/T40_niida_unified_sim_2020：T40 Niida 2020：統一模擬模型（PeerJ）
- [paper] research/literature/papers/T41_wilms_hypomutated_2025：T41 Lee-Six、Treger 等 2025：低突變 Wilms 腫瘤的高解析克隆結構（Nat Commun）
- [paper] research/literature/papers/T42_mcrc_tumoroids_2026：T42 Lee 等 2026：轉移性大腸癌單細胞衍生 tumoroid（Nat Commun）
- [paper] research/literature/papers/T43_waclaw_spatial_2015：T43 Waclaw 等 2015：空間模型，擴散與細胞更替限制腫瘤內異質性（Nature）
- [paper] research/literature/papers/T44_durrett_neutral_sfs_2013：T44 Durrett 2013：指數成長癌細胞族群中中性突變的族群遺傳（Ann Appl Probab）
- [paper] research/literature/papers/T45_williams_neutral_2016：T45 Williams 等 2016：跨癌種的中性腫瘤演化（Nat Genet）
- [paper] research/literature/papers/T46_sun_divergence_2017：T46 Sun 等 2017：區域間遺傳分歧反映演化模式（Nat Genet）
- [paper] research/literature/papers/T47_chkhaidze_spatial_2019：T47 Chkhaidze 等 2019：空間受限成長影響基因體資料中的選擇與中性漂變模式（PLoS Comput Biol）
- [paper] research/literature/papers/T48_opasic_truly_clonal_2019：T48 Opasic 等 2019：需要幾個樣本才能找出真正的 clonal 突變（BMC Cancer）
- [paper] research/literature/papers/T49_laks_dlp_2019：T49 Laks 等 2019：DLP+ 大規模單細胞全基因體定序（Cell）
- [paper] research/literature/papers/T50_minussi_tnbc_reservoir_2021：T50 Minussi 等 2021：乳癌在擴張中保有亞株多樣性庫（Nature）
- [paper] research/literature/papers/T51_williams_subclonal_selection_2018：T51 Williams 等 2018：從 bulk 資料量化亞株選擇（Nat Genet）
- [paper] research/literature/papers/T52_sottoriva_big_bang_2015：T52 Sottoriva 等 2015：大腸癌的 Big Bang 模型（Nat Genet）
- [paper] research/literature/papers/T60_cross_crc_adenoma_carcinoma_2018：T60 — Cross W, Kovac M, Mustonen V, et al. The evolutionary landscape of colorectal tumorigenesis. Nat Ecol Ev
- [paper] research/literature/papers/T61_liao_nsclc_evolutionary_subtypes_2020：T61 — Liao G, Liang X, Ping Y, et al. Revealing the subtyping of non-small cell lung cancer based on genomic e
- [paper] research/literature/papers/T62_matsui_phyc_tree_clustering_2017：T62 — Matsui Y, Niida A, Uchi R, et al. phyC: Clustering cancer evolutionary trees. PLoS Comput Biol 2017;13:e
- [paper] research/literature/papers/T63_zhai_hcc_multiregion_2017：T63 — Zhai W, Lim TK, Zhang T, et al. The spatial organization of intra-tumour heterogeneity and evolutionary 
- [paper] research/literature/papers/T64_saito_crc_darwin_to_neutral_2018：T64 — Saito T, Niida A, Uchi R, et al. A temporal shift of the evolutionary principle shaping intratumor heter
- [paper] research/literature/papers/T65_davis_navin_evolution_models_review_2017：T65 — Davis A, Gao R, Navin N. Tumor evolution: Linear, branching, neutral or punctuated? Biochim Biophys Acta
- [paper] research/literature/papers/T66_banerjee_crc_sidedness_multiregion_2021：T66 — Banerjee S, Zhang X, Kuang S, et al. Comparative analysis of clonal evolution among patients with right-
- [paper] research/literature/papers/T67_liu_hcc_phylogeography_2024：T67 — Liu X, Zhang K, Kaya NA, et al. Tumor phylogeography reveals block-shaped spatial heterogeneity and the 
- [paper] research/literature/papers/T80_bozic_clonal_passengers_2016：T80 — Bozic I, Gerold JM, Nowak MA. Quantifying Clonal and Subclonal Passenger Mutations in Cancer Evolution. 
- [paper] research/literature/papers/T81_qi_ppm_nonuniqueness_2019：T81 — Qi Y, Pradhan D, El-Kebir M. Implications of non-uniqueness in phylogenetic deconvolution of bulk DNA sa
- [paper] research/literature/papers/T82_west_tissue_architecture_2021：T82 — West J, Schenck RO, Gatenbee C, Robertson-Tessi M, Anderson ARA. Normal tissue architecture determines t
- [paper] research/literature/papers/T83_fu_spatial_growth_tracerx_renal_2022：T83 — Fu X, Zhao Y, Lopez JI, et al. Spatial patterns of tumour growth impact clonal diversification in a comp
- [paper] research/literature/papers/T85_mcdonald_neutral_critique_2018：T85 — McDonald TO, Chakrabarti S, Michor F. Currently available bulk sequencing data do not necessarily suppor
- [paper] research/literature/papers/autonomous_research_science_2026：fulltext.md、paper.pdf、source.md
- [survey] research/findings.md：研究問題現況（論文 ↔ 實驗）
- [survey] research/haploclone_improvements_2026-12-11.md：haploclone 重建改進清單（2026-12-11）
- [survey] research/hg008_evolution_knowledge_2026-11-26.md：HG008 演化樹背後的腫瘤演化知識（2026-11-26）
- [survey] research/hg008_reference_tree_materials_2026-12-02.md：HG008 參考樹可用材料（2026-12-02）
- [survey] research/hp_block_orientation_review_2026-11-26.md：用 somatic 錨點把各株 phase block 對到 GIAB hp1／hp2：合理嗎？（2026-11-26）
- [survey] research/literature/surveys/bulk_tree_comparators_2026-12-02：bulk 建樹方法論文最常拿來比較的工具（2026-12-02）
- [survey] research/literature/surveys/cancer_type_evolution_2026-11-07：各癌種怎麼演化：從正常細胞到診斷（2026-11-07）
- [survey] research/literature/surveys/hp_tree_evidence_2026-11-20：加了 HP 的模擬真值樹有沒有文獻根據（2026-11-20）
- [survey] research/literature/surveys/independent_evidence_2026-11-06：HG008 與 HCC1395／SEQC2 的獨立證據盤點（2026-11-06）
- [survey] research/literature/surveys/longread_tree_search_2026-10-19：long-read 特徵建樹文獻補搜：摘要
- [survey] research/literature/surveys/methods_survey：腫瘤演化樹重建方法調查：摘要
- [survey] research/literature/surveys/multi_cancer_longread_data_2026-12-10：多癌種資料與類 HG008 long read 資料盤點（2026-12-10）
- [survey] research/literature/surveys/mutation_rate_detection_2026-11-10：前人怎麼量突變速率；速率會不會影響 SNV 落在 HP1 或 HP2（2026-11-10）
- [survey] research/literature/surveys/parental_snv_2026-11-07：體細胞 SNV 落在爸爸或媽媽那條：假說、證據與模擬器方案（2026-11-07）
- [survey] research/literature/surveys/patient_sc_longread_2026：腫瘤演化樹文獻調查：single cell × long read × haplotype
- [survey] research/literature/surveys/phyclone_connected_2026-12-09：PhyClone 相關論文（Connected Papers）與 autoexp 候選方向
- [survey] research/literature/surveys/sc_longread_datasets_2026-10-26：bulk long read＋single-cell 公開資料調查：摘要
- [survey] research/literature/surveys/seqc2_hcc1395_evolution_2026-11-07：SEQC2／HCC1395 腫瘤演化資料調查（2026-11-07）
- [survey] research/literature/surveys/sim_standards_2026-11-19：diplosim 每個假設有沒有文獻根據（2026-11-19）
- [survey] research/literature/surveys/sim_tree_bulk_validation_2026-12-07：CONIPHER 這類模擬器怎麼驗證演化樹與 bulk 資料（2026-12-07）
- [survey] research/literature/surveys/sim_validation_methods_2026-11-18：模擬器怎麼驗證：和真實資料、真實演化比（2026-11-18）
- [survey] research/literature/surveys/slide_figure_refs_2026-11-22：投影片示意圖參考：腫瘤演化論文怎麼畫（2026-11-22）
- [survey] research/literature/surveys/truncal_fraction_2026-11-21：CONIPHER 的 truncal 比例 0.5 從哪來、還算不算合理（2026-11-21）
- [survey] research/literature/surveys/truncal_fraction_sc_longread_2026-11-27：用 long read 與單細胞資料驗證 truncal 比例範圍（2026-11-27）
- [survey] research/literature/surveys/truncal_rate_timing_2026-11-26：突變速率與 timing 會不會改變 truncal 比例（2026-11-26）
- [survey] research/literature/surveys/truncal_vs_subclones_2026-11-28：truncal 比例 vs subclone 數：文獻＋公開資料調查總結（2026-11-28）
- [survey] research/literature/surveys/truncal_vs_subclones_longread_2026-11-30：laneD_longread.md
- [survey] research/literature/surveys/truncal_vs_subclones_sc_2026-11-28：truncal 比例 vs clone 數：單細胞方向調查總結（2026-11-28）
- [survey] research/literature/surveys/truncal_vs_treeshape_2026-11-30：truncal 比例 vs 樹形類別：同癌別、比例相近時，樹形會不會不同？（2026-11-30 總結）
- [survey] research/literature/surveys/tumor_evolution_history_2026-11-05：腫瘤演化歷史文獻調查：摘要
- [survey] research/methods_tree_reconstruction_pipeline_2026-11-07.md：Bulk 建樹軟體：從定序資料到 clone tree
- [survey] research/tumor_evolution_processes_for_sim_2026-11-26.md：讓模擬更真實：腫瘤演化過程與觀測過程（2026-11-26）

## 現有做法（一句話）
把樹、CCF、群大小、purity 誤差與 SNV 歸屬全部加總，用每個群數的後驗機率決定群數，取代逐步加群的檢定

## 意外：預期落空、或現有做法解釋不了的現象
# 意外清單

預期落空、或現有做法解釋不了的現象。外圈的方向 subagent 只讀這份，所以每條要能獨立讀懂（不引用 LOG 的內容）。
編號寫 S1、S2…（`gate` 用它計數，也用它連回嘗試與外圈候選）。

| # | 時間 | 原本以為 | 實際看到 | 來源檔案 | 狀態（未處理／處理中／已處理：證據） |
|---|---|---|---|---|---|
| S1 | 12-24 22:05 | SNV 數加倍，同一條 read 蓋到兩個 SNV 的配對也加倍，群數應該更容易分對 | 100 棵 5 clone 的樹從 18 棵對變 21 棵，幾乎沒變好；同樣的樹加深到 160× 卻到 51 棵 | `lab_report/haploclone_reconstruction/2026-12-24_clone5_undersplit/` | 已處理：40×、20 kb 時幾乎沒幫助（S24）；100 kb 兩段 300× 時 260／300 → 269／298（`score/F1b.tsv`） |
| S2 | 12-24 22:18 | 看讀數的現有做法應該遠比亂猜好 | 300 棵（3、4、5 群各 100）裡，現有做法群數對 130 棵；完全不看讀數、每棵都答 4 群對 128 棵，而且「最多差一群」是 300／300。這個目標範圍很窄，「最多差一群」單獨看沒有意義 | `autoexp/20261224/jobs/pre-m-floor-3684c-A01.log` | 已處理：每張成績表都附「都答 4 群」（`truths`） |
| S3 | 12-24 22:23 | 群數的把握度算不準，才會常少分 | 把樹、CCF、群大小全部積分後，把握度和實際答對率大致相符（說 60–80% 的 103 棵對了 62 棵，預期 72）。若事先知道群數是 3–5，預期最多對約 198／300：40× 的資料本身就只夠六成多，不是演算法的問題 | `autoexp/20261224/jobs/diag-calib-b1-A01.log` | 已處理：40× 的上限低是資料造成的；但獨立驗證指出後驗仍太有自信（加總 178.8，實際 151；`verify_2/REPORT.md`） |
| S4 | 12-24 22:24 | 有把握（≥ 0.8）卻答錯的樹，應該有些是程式的錯 | 列出的 18 棵全部是少分，合併的真 clone CCF 差很小（例如 0.479 對 0.421、0.9945 貼著主幹、0.027 對 0.025） | `autoexp/20261224/jobs/diag-wrong-b1-A02.log` | 已處理：18 棵都是真 clone 太近；似然另外有錯（S39），修正後分數沒變 |
| S5 | 12-24 22:25（探勘） | 同一個樣本的 BAM 裡每條 read 只出現一次 | HCC1395 ONT BAM 有一個流通槽被放進兩次：chr6:30.0–30.2 Mb 的 2792 條主要紀錄裡，416 個 read 名稱出現兩次；深度被高估約 1.2 倍 | `autoexp/20261224/scout_1/recheck.tsv` | 沒處理：這次沒有用這個 BAM，寫進 REVIEW |
| S6 | 12-24 22:25（探勘） | 單拷貝的 HP 上，VAF 不是 1 就是子群 | H209 單拷貝區 VAF 0.6–0.9 的 SNV，在另一條 HP 還在時占 7.8%，另一條已丟失時只有 0.6%：read 分錯單倍型會造出假的 CCF 群 | `autoexp/20261224/scout_1/h209_vaf.txt` | 沒處理：這次沒有用 H209，寫進 REVIEW |
| S7 | 12-24 22:26（探勘） | 細胞株的拷貝數大多是整數 | H1437 有 27.3% 的片段是子群拷貝數，chr6 0–42 Mb 與 chr21 13–45 Mb 的同一條 HP 都是約 0.39 份：兩個獨立區域指向同一群細胞 | `autoexp/20261224/scout_1/h1437_cn.txt` | 沒處理：這次沒做拷貝數方向 |
| S8 | 12-24 22:26（探勘） | 真實腫瘤的 clone 樹，各群 SNV 數差不多 | HG008 8 株的樹：每株自己的 SNV 225–792 個，內部節點卻常只有 19、22、31 個。模擬的內部群都有幾十到幾百個，比真實容易 | `autoexp/20261224/scout_1/hg008_tree.txt` | 沒處理：模擬的小群偏多 SNV，寫進 REVIEW「限制」（298 棵有 12 棵含 < 5 個 SNV 的 clone，`jobs/diag-lost-A02.log`） |
| S9 | 12-24 22:27（開場提案） | 甲基化舊測試沒幫助，不值得再試 | 三個獨立提案都選「同一條 read 上的甲基化」；其中一個在 HCC1395 量到單拷貝區 221 個 SNV 有 77 個（35%）旁邊 10 kb 內有甲基化差 ≥ 0.8 的 CpG，打亂標籤約 0.01 個／SNV。但另一個量到不看 SNV 標籤的雙峰位點只有約 0.6／Mb | `autoexp_runs/data/autoexp_20261224/scratch_p1/methpilot/b1.tsv`、`jobs/diag-scout-meth3.log` | 已處理：分群連結 E1（機制錯）、理想標記上限 E2、read 來源分數 S1–S3，都沒採用 |
| S10 | 12-24 22:55 | 加深到 320× 應該接近全對 | 100 棵只對 78 棵；剩下的錯多半是兩個 clone 的 CCF 只差約 0.01，或 clone 只有 7–15 個 SNV。同樣的樹改成 240× 加 100 kb read，先跑完的 16 棵對 15 棵：長 read 補的是「同一條 read 上看到兩個突變」的證據，深度補不了 | `autoexp/20261224/jobs/diag-d320-c2-A01.log`、`diag-b2-calib300-A01.log` | 已處理：長 read＋深度＋SNV 數一起加，90%（F1b）；剩下的錯看 `jobs/diag-gapbins-A01.log` |
| S11 | 12-24 22:55 | HG008 子群 SNV 旁的甲基化差異代表 clone 不同 | 233 個子群 SNV 中 57 個的另一條 HP 幾乎沒有 read（< 5 條），平均每個有 24.7 個甲基化標記；另一條 HP 還在的 176 個平均只有 2.0 個。兩條 HP 的 read 混在一起也會造出標記，所以標記要先排除 HP 分錯 | `autoexp/20261224/jobs/diag-hgmeth-ont-A02.log` | 已處理：標記要先排除 HP 分錯；E1 結案 |
| S12 | 12-24 22:58 | 每條 read 蓋到的標記變多（甲基化、indel、SV 都算這一類），相近的 clone 就分得開 | 標記密度從每 Mb 5 個提高到 25 個（40×、20 kb），42 棵只從 27 棵變 28 棵（都已知群數是 3–5）；把 read 加長到 100 kb 是 30 棵。只加標記或只加長度都不夠，要和深度一起加：240× 加 100 kb 的前 24 棵對 20 棵 | `autoexp/20261224/jobs/diag-calib-check-A01.log`、`diag-mb25-A02.log` | 已處理：三樣一起加才有用（F1、F1b、D5） |
| S13 | 12-24 23:01 | HG008 1+1 區的體細胞 SNV 大致平均散在基因組上 | 5816 個裡有 1138 個（20%）擠在每 100 kb 有 10 個以上的區塊，最多的 chr16 55.8 Mb 有 222 個，一條 read 就蓋到 100–221 個。它們不是各自獨立的突變，放進分群會主導結果 | `autoexp_runs/data/autoexp_20261224/hg008/ont/in/pos.tsv`、`reads.tsv` | 沒處理：整塊不用；是真的群聚突變還是重複區假 SNV 沒查 |
| S14 | 12-24 23:01 | 深度夠深，同一條 read 的證據就夠多 | 1000 個 SNV、每 Mb 5 個、100 kb read 時，能放在同一條 read 上的 SNV 組合只有 257 組（s51017）。加深只讓每組看得更清楚，不會增加組數；多數 SNV 旁邊沒有別的 SNV，還是只能靠自己的 CCF | `autoexp_runs/data/autoexp_20261224/dev.d240.l100/s51017/in/pairs.tsv` | 已處理：2000 個 SNV 的 F1b 269／298 |
| S15 | 12-24 23:12 | 群中心或 SNV 歸屬不準，才會讓群數錯 | 把群中心與歸屬換成真值，現有做法還是 129／300（原本 130）；換成真群數才跳到 225。任兩群 CCF 差 ≥ 0.10 的樹，不改方法就對 206，上限也只有 212 | `autoexp/20261224/measures/`（stage、factor 各表） | 已處理：主線改打群數決定，T1 採用 |
| S16 | 12-24 23:12 | 要到 95% 得加很多深度 | 同樣 60 棵：40×＋20 kb 對 35，160×＋100 kb 對 50，240×＋100 kb 對 52，而且後兩組 60 棵全部最多差一群。從 160× 再加到 240× 只多 2 棵，剩下的 8 棵都是少分一群，真 clone 的 CCF 差 < 0.05 或 SNV 只有十幾個 | `autoexp/20261224/jobs/diag-d240l100-60-A01.log` | 已處理：剩下的錯集中在 CCF 差 < 0.005（`jobs/diag-gapbins-A01.log`） |
| S17 | 12-24 23:29 | 先驗把所有群一視同仁，會在主幹佔大半時偷偷懲罰較多的群；改成主幹比例獨立，5 群的樹應該變好 | 反而變差：285 棵從 144 棵對變 126 棵（多對 23、少對 41，p 0.033），3 群的樹多切了 12 棵，5 群沒有增加 | `autoexp_runs/data/autoexp_20261224/dev.pe4/*/t2/` | 已處理：不用這個先驗；先驗不是瓶頸 |
| S18 | 12-24 23:34 | 40× 的上限可以靠更準的先驗再往上推 | 把模擬器設定全部告訴方法（群數 3–5、主幹 SNV 數、clone 比例的抽法），300 棵只對 187 棵（62%），自估 182，兩者相符。這是 40×、20 kb、每 Mb 5 個 SNV 的真正上限 | `autoexp_runs/data/autoexp_20261224/dev.pe4/*/bound/` | 已處理：主線不再靠先驗，改靠更多證據 |
| S19 | 12-24 23:34 | 同一條 HP 上，甲基化的差異大多是隨機的，不看 SNV 分不出兩群 read | HG008 腫瘤單一 HP 內 22.2% 的 CpG 有兩種狀態（正常組織 2.2%），相隔 ≥ 2 kb 的 CpG 對有 3.0% 把 read 分成一樣的兩群（打亂 0.16%）；300 個 20 kb 窗裡 241 個至少有一對、61 個有 20 對以上（正常 38、2）。還不知道是 clone 還是細胞狀態造成 | `autoexp/20261224/jobs/diag-hglink-A01.log` | 已處理：見 S20、S21、S31 |
| S20 | 12-24 23:36 | 甲基化把 read 分成兩群，可能只是細胞狀態，不跟著 clone | HG008 另一條 HP 還在的 225 個子群 SNV，162 個旁邊只用甲基化就分得出兩群 read；46 個的分法和 SNV 合得來（2×2 表有一格是 0、p < 0.01），打亂只有 0.2 個。多數是「有突變的 read 全在同一邊、沒突變的兩邊都有」＝標記在 SNV 的祖先那一枝。其中 52 個的一邊像另一條 HP（可能 HP 分錯），另外 110 個裡仍有 31 個合得來（打亂 0.2） | `autoexp_runs/data/autoexp_20261224/hg008/split_ont.tsv`、`autoexp/20261224/jobs/diag-hgsplit-A01.log` | 已處理：分法多半跟著細胞親緣（S31），但大群不是兩個大支系造成的（E1） |
| S21 | 12-25 00:00 | 甲基化分法和 SNV 矛盾的比例應接近隨機 | 同一批 SNV，四格都 ≥ 2（＝不可能同在一棵樹上）的：ONT 34／162，打亂 107；UL 21／146，打亂 77.5。去掉像另一條 HP 的之後 ONT 9／30（打亂 23）、UL 3／21（打亂 14）。所以多數甲基化分法跟著細胞親緣，約兩成不跟 | `autoexp/20261224/jobs/diag-hgsplit-ont-A02.log`、`diag-hgsplit-ul-A01.log` | 已處理：只用 HP 可靠的 read 後，矛盾降到 ONT 9／102、UL 7／128（S31） |
| S22 | 12-25 00:00 | 資料越多，群數越接近 95% | purity 帶誤差時 160×＋100 kb 82／100、240×＋100 kb 85／100，幾乎停住；剩下的錯：父子只差 0.1–2% 的細胞、或 clone 只有 6–15 個 SNV | `autoexp_runs/data/autoexp_20261224/dev.d240.l100.pe4/*/t1` | 已處理：SNV 加倍 90%、第二段 1000× 94.3%（F1b、D5） |
| S23 | 12-25 00:04 | 積分後驗在 HG008 上應給 3–5 群 | 答 7 群（上限就是 7），主幹被拆成 CCF 1.00／0.97／0.93，兩次重算的 lnZ 差 10.8。真實的 read 數波動比二項分布大，而且 4400 個 SNV 時抽樣也不穩 | `autoexp_runs/data/autoexp_20261224/hg008/ontc/u1e0.01/post.tsv` | 已處理：漏讀率放進似然後主幹合成一群（E5）；重複分子不是原因（G1）；群數仍 6–7，沒有真值 |
| S24 | 12-25 00:04 | SNV 加倍會明顯進步（舊結論：基因體變大能解決） | 40×、2000 個 SNV（400 Mb）162／300，1000／500 個時 153／300；而且變得過度自信（自估 180／284，實際 153） | `dev.snv2000.pe4/*/t1` | 已處理：40× 沒用，要配長 read 與加深（S1） |
| S25 | 12-25 00:13 | 甲基化分群的大小應該散開（如果只是細胞狀態） | HG008 隨機 800 個單倍型窗（20 kb），ONT 536 個、UL 491 個有分群（約每 Mb 每條 HP 30 個，比 SNV 密約 10 倍）。衍生那邊的比例集中在約 0.22 和 0.5–0.7，0.35–0.45 很少；兩批資料逐窗相關 0.73（341 窗） | `autoexp_runs/data/autoexp_20261224/hg008/share_{ONT,ONT_UL}.tsv`、`jobs/diag-hgshare-*-A01.log` | 已處理：E1 機制錯，大小集中不是大支系造成的；原因沒查出來 |
| S26 | 12-25 00:13 | 積分後驗換亂數答案應幾乎不變 | dev.pe4 300 棵只換抽樣亂數，37 棵的對錯改變（19 變好、18 變壞），總數 153 → 154 | `jobs/ctl-neg-T1rand-A01.log` | 已處理：重複 8 次取平均沒有更好（T3，155 對 153）；單棵答案會變、總數穩定 |
| S27 | 12-25 00:17 | 群數只由 clone 決定，模擬和真實一樣 | 探勘：真實腫瘤每個 clone 裡還有中性突變尾巴（1/f²），不處理就會多報群；diplosim 的 SNV 全部放在 clone 樹的邊上，沒有尾巴。HG008 答 7 群可能部分來自這個 | `autoexp/20261224/scout_2/T25_mobster.txt`、`diplosim/src/evolution.rs:273` | 已處理：模擬加入尾巴並做了模型（N1–N5、S64、S65），沒採用 |
| S28 | 12-25 00:22 | 模擬的 read 都知道 HP，真實也差不多 | 探勘：用 HCC1395BL 的真實 het 位置算，20 kb 的 read 有 11.5% 沒蓋到任何 het、分不出 HP（15 kb 15.3%、100 kb 1.0%）；均勻分布的假設會算成 0。35% 的基因體在 > 15 kb 的無 het 區（主代理重算 34%） | `autoexp/20261224/scout_2/seqc2_germline.txt` | 已處理：拿掉 12.3% 的 read 後，40× 群數對 151 → 140，最多差一群 272 → 273（`diag-untag-A01`） |
| S29 | 12-25 00:22 | HG008 的 1+1 區每個細胞都是 1+1 | 探勘：chr10 的 hap1、chr2 後半的 hap2 拷貝數 0.52–0.56，約一半細胞丟失；一群 151 個 SNV（VAF 平均 0.525）幾乎只在丟失的細胞裡（單細胞 0.88 對 0.10，單細胞只當驗證）。所以真實有一個 CCF 約 0.5 的大支系，和甲基化分法 0.5–0.7 的峰相近 | `autoexp/20261224/scout_2/prcgap_hg008.txt` | 已處理：當成 E1 的天然對照 |
| S30 | 12-25 00:28 | 甲基化的大群（較小那邊 ≥ 0.3）是 HG008 那兩個大支系；丟失一條 HP 後應變少 | 沒有變少：丟失 HP 162、留下的 HP 123（各 613 窗），對照區 96 對 106（595 窗）；只用 HP 證據很強的 read 也一樣（127 對 104／446；81 對 89／507） | `jobs/E1-A01.log`、`jobs/diag-hgloss-strict-A01.log` | 已處理：大群不是那兩個支系；支系內部還有更細的大群 |
| S31 | 12-25 00:28 | S21 可能是 HP 分錯造成的 | 只用 ≥ 10 個 het、≥ 95% 一致的 read，矛盾的更少：ONT 9／102（打亂 58.9）、UL 7／128（打亂 52.4）。所以約 85% 的甲基化分法跟著細胞親緣，而且比 SNV clone 更細；直接拿來數 clone 會數太多 | `jobs/diag-hgsplit-strict-ont-A01.log`、`-ul-A01.log` | 已處理：直接拿來數 clone 會數太多；理想標記的上限（E2）因計算太慢沒量完 |
| S32 | 12-25 00:28 | 真實 read pair 的不一致率接近 0，可以當分支證據 | 探勘：HG008 主幹×主幹同 HP 的 SNV 對仍有 3.0% 單邊不一致 | `autoexp/20261224/scout_2/hg008_snv_pairs.txt` | 沒處理：真實資料的似然還沒有這個背景，寫進 REVIEW |
| S33 | 12-25 00:28 | 模擬的 CCF 差和真實差不多 | 探勘：TRACERx 單區 3–5 群，最小 CCF 差 < 0.05 的 27%；dev 是 41%（124／300）。模擬比真實難（真實的群已被工具併過，會低估） | `autoexp/20261224/scout_2/tracerx_truncal_vs_subclones.txt` | 已處理，見 S40：27% 只在「CCF ≥ 0.95 的 clone 併進主幹」時成立，「模擬比真實難」不成立 |
| S34 | 12-25 00:29 | 資料很多時還有把握地答錯，應該是抽樣卡住 | 把真值參數代進同一個似然，和方法選的（通常少一群的）答案比：真值明顯較好（＝抽樣漏掉）的，40× 5／151 棵（對數似然差 185、40、31、12、12）、2000 個 SNV 0／139、160×＋100 kb 1／20、240×＋100 kb 1／17、密集標記 0／3。所以剩下的錯絕大多數是資料對「有沒有這一群」沒有差別；加強抽樣最多救 5 棵左右 | `jobs/diag-truthfit-*-A01.log`、`exp/src/bin/truthfit.rs` | 已處理：資訊上限；方向改成換資料或改答法 |
| S35 | 12-25 00:35 | T1 的增益來自積分 | 獨立驗證：現有做法只把檢定門檻由 1% 放寬到 5%，就由 125 變 140／300；T1 對它只多 13（p 0.15），明顯較好的只有 5 群的樹（20 → 35，p 0.006） | `autoexp/20261224/verify_1/REPORT.md` | 已處理：REVIEW 同時列 5% 門檻版 140／300 |
| S36 | 12-25 00:35 | 後驗把握高就該對 | 把握 ≥ 0.9 的 19 棵只對 7 棵，錯的都是少報群；盲測打亂輸入後 57 棵的群數改變 | 同上 | 已處理一部分：修了似然的錯（S39、M2）；仍太有自信，寫進 REVIEW「限制」 |
| S37 | 12-25 00:35 | 全基因體均勻加深才能進步 | 40× long read 加上「每個 SNV 1000× 的同樣本 short read」：前 100 棵群數對 55 → 77，最多差一群 92 → 99；CCF 差 ≥ 0.05 的 58／61 | `jobs/diag-sr-A01.log` | 已處理：D1 228／300 |
| S38 | 12-25 00:46 | 95% 要 240× 全基因體以上 | 只對 40× 找到的 SNV 加深（前 100 棵，基準 55）：long read 300× 77、1000× 85；short read 1000× 77、3000× 82；40× 的 100 kb long read＋3000× short read **87**（全部最多差一群，樹形 81），CCF 差 ≥ 0.02 的 75／76 | `jobs/diag-target-A01.log`、`jobs/diag-sr-A01.log` | 已處理：D2 259／300、F1 260／300、F1b 269／298 |
| S39 | 12-25 00:54 | T1 的似然是對的，錯的只剩資料沒證據（S34） | 似然有錯：「每個 SNV 都被看到」逐個相乘，但相連的 SNV 由同一條 read 一起看到。窮舉所有讀數，總機率 > 1.5（應為 1）；極小的群被多加分。密集標記 11 棵有 3 棵因此多報，把握 100%，答案比真值「更像」370 | `exp/src/mix.rs` 的 `joint_tests`、`jobs/diag-truthfit-mb55-A02.log` | 已處理：M2 修正；分數沒變（153 → 151） |
| S40 | 12-25 01:15 | S33：真實腫瘤的 CCF 差比模擬寬 | 引用的是「CCF ≥ 0.95 併進主幹」的版本。TRACERx 單區 3–5 群，最小 CCF 差 < 0.02 占 37%（全部分開算）／28%（≥ 0.995 併進主幹）／10%（≥ 0.95 併）；dev 是 24%。前兩種算法下真實比模擬難 | `jobs/diag-realgap-A02.log` | 已處理：加權改列三種；先前的單一加權值作廢 |
| S41 | 12-25 01:25 | T1 已接近 40× 的上限（187／300） | 不看我做法的 subagent 從頭寫出 R1：群數對 166（T1 153；33 好 20 壞，p 0.098）、最多差一群 283（T1 271；14 好 2 壞，p 0.004）；給它模擬器設定時 201。先驗還有空間 | `restart_1/REPORT.md` | 已處理，見 S48 |
| S42 | 12-25 01:30 | S32：HG008 的讀數本來就比模擬亂 | 探勘：深度離散 4.66 是沒被選殖株確認的 1,646 個 SNV（11.67）撐大的，確認過的 4,170 個只有 1.59 | `scout_3/sim_validation.txt` | 已處理：可疑 SNV 不是主幹被拆開的原因（E3），見 S47 |
| S43 | 12-25 01:30 | R1 比 T1 好是因為先驗更合理（S41） | 把 R1 的兩項合理做法放進 T1：兩項都開 144、只開 SNV 比例先驗 144、只開挑答案規則 154（T1 153）。R1 對「兩項都開」31 好 9 壞（p 7e-4），進步來自別的項 | `jobs/diag-prior-A01.log` | 已處理，見 S48 |
| S44 | 12-25 01:30 | 真實腫瘤約三成的子群會自己丟一大段染色體 | 探勘：反方向（父群丟、子群留）幾乎一樣多（49% 對 48%），沒有方向性證據 | `scout_3/loss_frequency.txt` | 未處理：舊報告要改寫，寫進 REVIEW 請使用者決定 |
| S45 | 12-25 01:34 | 真實腫瘤的 clone 之間 CCF 差多少，可以從已發表的分群結果估 | 探勘：DPClust、sciClone 幾乎不回報 CCF 差 < 0.10 的相鄰群（0–0.3%、0%），PyClone 有 41–44%。估出來的分布主要反映工具，不是腫瘤 | `scout_3/liu2020.txt` | 已處理：真實加權只當參考，三種算法並列（S40） |
| S46 | 12-25 01:34 | 拷貝數 1+1 的區段是乾淨的 | 探勘：HCC1395 ASCAT 標 1+1 的一段像約 40% 細胞多一份拷貝；HG008 也有兩段只有部分細胞丟失（S29） | `scout_3/hcc1395_hp_split.txt` | 沒處理：候選沒做 |
| S47 | 12-25 01:48 | HG008 的 0.97／0.93 群可能是真的近主幹 clone | 同一批 4,678 個 SNV、同一支程式，只換成 HiFi read：〔12-25 02:19 更正：K ≥ 3 計算失敗，「2 群、把握 1.00」作廢，重跑中〕主幹合成一群，總共 2 群；ONT 是 7 群。主幹被拆開是 ONT 在特定位點漏讀突變 | `jobs/diag-hifi-A01.log`、`jobs/diag-o2c-tech-A01.log` | 已處理：E4、E5：主幹拆開主要是特定位點漏讀；另見 S50、S69 |
| S48 | 12-25 01:48 | R1 的進步是更好的先驗（S41、S43） | 逐項拿掉：purity 剛好 1 → 160；α 各半 → 173；兩種群數定義都押 → 165；三項都拿掉 159／277／116，和 T1 的 153／271／119 分不出來（21 好 15 壞，p 0.4）。同樣合理的先驗之間差 153–173 | `jobs/diag-r1off-*-A01.log` | 已處理：不換方法；40× 的成績對先驗敏感，照實報範圍 |
| S49 | 12-25 02:01 | 漏讀只發生在體細胞 SNV 或是分群造成的 | 生殖系 het（每個細胞都有）帶 ALT 的那條 HP 也讀成 REF：ONT 2.17%、HiFi 0.29%；帶 REF 的那條讀成 ALT 只有 0.70%、0.05%。所以是定序與比對偏向參考鹼基，和 clone 無關 | `jobs/diag-hgdrop-A01.log`、`A02.log` | 已處理：E5 用生殖系 het 量到的漏讀率放進似然 |
| S50 | 12-25 02:03 | HG008 主幹拆開全是漏讀，HiFi 的 2 群就是答案 | 用選殖株標籤核對：缺 3E4 的 105 個 SNV，突變比例 HiFi 0.971（8 株都有的 0.997）、ONT 0.948（0.973），兩種定序換算都是 CCF 約 0.974 → 是真的近主幹 clone，〔更正見 S52〕。但 ONT 分出來的 0.94 群不是它：8 株都有的 SNV 在那群占 87%，和主幹群一樣 | `jobs/diag-hglabel-A01.log`、`A02.log` | 已處理：每分子一次也一樣（G1）；0.974 的 clone 是真的，但現在的模型分不出來 |
| S51 | 12-25 02:19 | `--joint-seen` 只是數學修正，不會出錯 | HG008 的 HiFi 在 K ≥ 3 得到 NaN，等於只比了 1 群和 2 群，卻報「把握 1.00」。原因：兩個 SNV 只有 1 條 read 同時蓋到、又分到兄弟 clone 時，「都被看到」的機率是 0，除下去變無限大 | `exp/src/mix.rs` 測試 `one_read_tests`；`hg008/hifi/{e6,e2,g2}/post.tsv` | 已修：機率下限改成讀錯能產生的量；模擬的答案檔都沒有這種失敗，正在重跑 340 棵確認 |
| S52 | 12-25 02:42 | HG008 的 HiFi 會把 CCF 0.974 的近主幹 clone 併進主幹 | 修好計算後，HiFi（不含漏讀率）答 6 群，其中一群 CCF 0.9748、273 個 SNV，缺 3E4 的 SNV 占 21%（主幹群 1.7%）。和標籤算出的 0.974 相符 | `jobs/diag-hifi-A03.log` | 〔12-25 03:03 更正：E5-A04 加入漏讀率後，這群併回主幹（缺 3E4 的 117 個全在主幹群），對數證據多 349。0.975 那群 273 個 SNV 有 183 個是 8 株都有的，多半是漏讀位點；和 0.974 相符部分是巧合〕沒有定論：含漏讀率時 0.974 那群併進主幹（E5、G1），列進 REVIEW |
| S53 | 12-25 02:45 | 資料夠好時剩下的錯會隨深度一直減少 | 最小 CCF 差 < 0.002 的樹（300 棵有 15 棵）在四種資料都只對 3–4 棵；差 0.002–0.02 從 16／58 進步到 43／58。所以嚴格算法下，95% 等於其他 285 棵只能錯 4 棵左右 | `jobs/diag-gapbins-A01.log` | 已處理：D5 281／298；差 < 0.002 的仍是 5／12，加深也沒用 |
| S54 | 12-25 02:45 | purity 給了誤差範圍後，purity 0.6 和 1 差不多 | D4：purity 1 的樹 180／189（95%），purity 0.6 只有 84／109（77%）；兩者都有 300× 的加深 | `jobs/D4-A02.log` | 已處理：完美分辨 read 來源在 300× 只有 89 → 91／109（S1），40× 有 43 → 57（S59） |
| S55 | 12-25 02:48 | 兩段定序時，「被看到」的機率要用第一段的深度 | D4 有 11＋2 棵沒雜訊卻多報；s51016 多出 CCF 0.0012 的假群，裡面 49 個 SNV 在第二段都只有 1 條突變 read。原因：模擬的第二段是獨立抽的，不含第一段的 read，再除以第一段看得到的機率，會讓 CCF 接近 0 的群得到約 7 倍加分（機率總和 > 6，不是 1） | `exp/src/mix.rs` 測試 `two_pass_tests`；`jobs/diag-d4wrong-A01.log` | 已處理：F1。259 → 260／300、264 → 269／298，多報減半 |
| S56 | 12-25 02:49 | 模擬裡 clone 的親緣關係和真實差不多 | 探勘（二手摘要）：PCAWG 兩個 subclone 是兄弟的機會是親子的 3.11 倍（95% CI 1.71–7.50），CONIPHER 式樹形 3 個 clone 時只有 0.50。兩邊算法不同，不能直接比；但分數可能和「最接近的兩群是兄弟還是親子」有關 | `scout_4/sim_standards.txt` | 已處理（`jobs/diag-relation-A01.log`）：最接近的那對是親子／兄弟／不同分支時，40× 對 114／228、25／42、12／30；300×＋2000 個 SNV 對 200／223、43／45、26／30。難點是親子且 CCF 差 < 0.02（32／48），兄弟與不同分支同樣差距是 15／17。（更正：TRACERx 直接算的結果相反，見 S62）模擬的樹形要不要改由使用者決定 |
| S57 | 12-25 02:55 | HCC1395 舊報告：1+1 區有一個 CCF 0.5 的子群 | 探勘重算：1,094 個 SNV 有 503 個在 chr2:193.7–225.1 Mb，深度 47（其他 30–34）、minor HP 0.349，應是 2+1；VAF 0.3–0.7 的 103 個 SNV 有 74 個在這段、67 個在多拷貝那條 → 那個子群多半是拷貝數標錯造成 | `scout_4/hcc1395_1p1.txt` | 已處理：寫進 REVIEW，由使用者決定怎麼改舊報告；HG008 做同樣檢查，0.53 群散在全基因體，不是單一區段 |
| S58 | 12-25 02:55 | 已發表的分群可以看出真實 clone 的 CCF 差 | PCAWG CliPP 2,985 對相鄰群沒有一對 < 0.10（最小 0.104，和純度、深度無關），像方法內建門檻；和 S45 的 DPClust、sciClone 一樣 | `scout_4/clipp.txt`、`jobs/diag-scout4-clipp-A02.log` | 已處理：真實資料的 CCF 差分布不能從這些結果估 |
| S59 | 12-25 03:24 | read 來源（腫瘤／正常）的資訊在越好的資料越有用，或到處都沒用 | 完美分辨時：40× 20 kb 的 purity 0.6 樹 43 → 57／109；100 kb 兩段 300× 只有 89 → 91。深度夠時 read pair 已經給了同樣的資訊 | `jobs/diag-pure-A01.log`、`diag-pure-A03.log` | 已處理：S2，第一批 43 → 54（p 0.061），沒看過的 191 棵 78 → 84（p 0.46）→ 未確認 |
| S60 | 12-25 03:35 | read 來源的資訊在深的資料沒用（S59 的說法） | 完美分辨時，2000 個 SNV 的 300× 資料 88 → 96／109（10 好 2 壞，p 0.039），1000／500 個 SNV 的 300× 資料 89 → 91（5 好 3 壞） | `score/pure_snv2000.tsv`、`jobs/diag-pair-A01.log` | 已處理：S3 用真實可達的分辨力，沒有顯著進步 |
| S61 | 12-25 04:28 | 資料夠深時，答錯都是因為兩個 clone 太近 | dev.snv2000.t300.l100 的 29 棵錯樹有 11 棵最小 CCF 差 ≥ 0.02，其中 5 棵是多報一群；298 棵裡有 57 棵，第一名和第二名群數的對數證據差小於兩次重複之間的差（8 棵錯、49 棵對），重複差最大到 5 | `score/F1b.tsv`、各樹 `F1/post.tsv` | 已處理：M3 重算接近的群數，沒有進步 |
| S62 | 12-25 04:45 | 真實腫瘤的相近 clone 多半是兄弟，所以模擬偏保守（S56 的註） | TRACERx 直接算：差 < 0.10 的相鄰群有 86–91% 是祖先–後代，模擬只有 70%；用「差 < 0.10 就併」會少兩群以上的樣本，真實 20–22%、模擬 9%。親子正是最難的那型 → 模擬成績偏樂觀，「最多差一群」也是 | `scout_5/TRACERx.txt` | 已處理：依最小 CCF 差重新加權（`jobs/diag-weigh-F1-A02.log`），最好的組合 90.3% → 85.4／87.7／93.4%（近主幹 clone 三種算法），300×＋1000／500 SNV 86.7% → 81.9／84.8／91.1%，40× 50.3% → 43.2／46.2／55.3%。只調整接近程度；依關係再調整（CCF 差 < 0.05 的樹，親子 69／90、其他 25／29，親子比例 76% → 88%）只再降約 1 個百分點 |
| S63 | 12-25 04:45 | HG008 含漏讀率後多出來的群（0.52 等）是假的，因為 8 株選殖株都不支持 | 單細胞有 42／119 顆細胞的子群，同時丟了 chr2q、chr10、chrX 三段，在 bulk 占 0.526，8 株裡完全沒有 → 我們的 0.52 群很可能是真的，選殖株標籤不完整 | `scout_5/HG008_sc.txt` | 已處理（`jobs/diag-hgcells-A01.log`）：是真的。HiFi 的 0.54 群 63 個查得到的 SNV 有 46 個只在那 42–45 顆細胞的群；0.15 群 23 個有 15 個只在另一群 32 顆細胞 |
| S64 | 12-25 05:36 | 模擬上 87–90% 的群數正確率，換到真實腫瘤只會因為 clone 更近而降低一些（S62） | 每棵多 8.8 個中性尾巴 SNV（共 675 個，θ = 2，≥ 3 條突變 read），300×＋100 kb 的群數對 88 → 49／100（6 好 45 壞，p < 1e-7），多報 3 → 46，最多差一群 100 → 91。少報沒有增加（9 → 5） | `score/N1_on.tsv`、`jobs/N1-A04.log` | 已處理：N2–N5；沒看過的 96 棵 N4 51 → 70、N5 51 → 69，但沒有尾巴時會少對，沒採用 |
| S65 | 12-25 06:48 | 尾巴模型用上相連 read 之後，沒有尾巴的樹最多多錯 1 棵 | 沒尾巴的樹淨輸 5（88 → 83），模型平均後仍淨輸 3（85）。沒有任何尾巴 SNV 時，也有 107 個 SNV 被判成尾巴，多半是 5–9 個 SNV、CCF < 0.2 的小 clone 整群被吃掉；100 棵沒尾巴的樹有 7 棵的證據偏向「有尾巴」 | `jobs/N4-A04.log`、`jobs/N5-A01.log` | 已處理：沒看過的 96 棵也一樣（78 → 71／76）；由使用者決定要不要當預設 |
| S66 | 12-25 07:15 | 突變變少只會把相近的 clone 併掉（少報） | 探勘（S04 Adhikari 2025 L150）：把 WES 突變縮到 panel 基因、同樣用 PhyloWGS 重跑 3 位病人，2 位反而多出一個分支前的 subclone。和我們「少少幾個尾巴 SNV 就多報」（S64）方向一致 | `scout_6/S04.txt` | 已處理：和「少數不屬於任何 clone 的突變會造成多報」一致（S64） |
| S67 | 12-25 07:24 | 同一條 HP 內，突變 read 的比例照二項分布，所以加深到 1000× 可以一直變準 | 探勘：HG002 ONT 的 het VAF 變異是二項的 1.21 倍。主代理用 HG008 量同一條 HP 內：同一群 SNV 在 ONT（28×）是 1.59 ± 0.25 倍（rho 約 0.02），HiFi（50×）是 1.20，去掉 1 個離群點 0.96。ONT 加深的好處會提早封頂；1000× 的 94.3% 只適用照二項分布的資料 | `scout_6/T2T_Q100.txt`、`jobs/diag-disp-A02.log` | 已處理：一半以上是重複計算（S69）；剩下的 rho 約 0.002，D5 的結論仍要附前提 |
| S68 | 12-25 07:30 | 兩段 300× 的 90.3% 可以說成「90% 的樹 clone 群數對」 | 獨立驗證：這是對「第一段至少 1 條 read 看得到的 clone」。對模擬的全部 clone 是 245／298（82%）；第一段門檻改 3 條、1000 個 SNV 時，對看得到的 88／100，對全部只有 60／100。缺口在 40× 第一段找不到的小 clone，不在第二段的深度 | `verify_2/REPORT.md`、`jobs/diag-truths-A01.log` | 已處理：PROTOCOL 追加報告項目；第一段漏掉的 clone 多半占不到 1–3% 的細胞（`jobs/diag-lost-A01.log`） |
| S69 | 12-25 07:44 | BAM 裡每條 read 是一個獨立的 DNA 分子 | HG008 ONT 有 24% 的 read 是同一分子的兩股各讀一次（異股配對 29,954、同股 157；突變狀態 417／427 一致）。S67 的 1.59 倍有一半以上來自這裡（每分子一次 1.25 ± 0.20）；UL 與 HiFi 幾乎沒有。舊的 HG008 ONT 計數都算了兩次 | `outer_5/prop_a.md`、`prop_c.md`、`jobs/diag-o5c-A03.log` | 已處理：每分子只算一次後，HG008 主幹仍拆成 1.0／0.971／0.931，和隨機丟同樣多條一樣（G1）；不是原因，只當資料清理 |
| S70 | 12-25 08:02 | SNV 加倍一定讓群數更準（F1 → F1b 有幫助） | 有中性尾巴時相反：θ = 2、SNV 加倍（每棵 16.7 個尾巴）原方法只對 20／98、多報 77；SNV 沒加倍是 49／100；同樣條件沒有尾巴是 90／98。SNV 越多，尾巴越像真的小群 | `score/tail2k_on_N1.tsv`、`tail2k_off_N1.tsv` | 已處理一部分：N4 在跑完的 14 棵是 5 → 12（8 好 1 壞，p 0.04），只有先跑完的樹，之後停掉（`diag-tail2k-A05`） |
| S71 | 12-25 08:51 | 體細胞 indel 很少，當標記沒有份量 | HG008 1+1 區 indel 2,566 個，是 SNV（5,349）的 48%；SV 只有 55 個。使用者同意過用 indel、SV，但前面 26 個嘗試一次都沒試 | `jobs/diag-marks-A01.log` | 已處理：理想版標記多 48%，群數對 149 → 149（G3），40× 不缺標記數 |
| S72 | 12-25 09:11 | 尾巴突變會讓新方法多報，但仍不會輸給現有做法 | 40×、20 kb、1 條突變 read 就收：有尾巴時現有做法 46、新方法 22／100（8 好 32 壞，p 0.0002），加尾巴成分 30；沒有尾巴 40 → 48。每棵收進 71.6 個尾巴 SNV；改成至少 3 條只剩 8.6 個 | `rv.tail.{on,off}`、`jobs/diag-rv-A01.log`、`A02.log` | 已處理一部分：改成至少 3 條 read（似然也改）後，有尾巴時 34 → 38，不再輸但也沒贏（N6）；另一份樹的結果見 LOG |
| S73 | 12-25 09:11 | 40× 的成績受限於 clone 太近 | 門檻從 1 條改成 3 條突變 read（真實 caller 的做法、沒有尾巴），新方法對原真值 151 → 99／300，和都答 4 群（128）比更差 → 40× 的成績有一大塊來自「1 條就收」 | `rv.m3`、`truths` | 已處理：似然改成至少 3 條後，對原真值 99 → 119，仍低於都答 4 群的 128 |
| S74 | 12-25 09:33 | θ = 2 是真實尾巴強度的上限（外圈 4 的提案由 HG008 低 CCF SNV 粗估） | 探勘用另一張 HG008 表算：θ 約是主幹突變數的 1.1–2.1%；模擬主幹 500 個、θ = 2 只有 0.4%，所以真實可能重 2.5–5 倍。兩個估計都粗略，HG008 又是細胞株，尚無定論 | `scout_7/prcgap_hg008_tail.txt` | 已處理：真實強度沒有定論，請使用者決定（尾巴更重時的結果見 LOG，這裡不寫） |
| S75 | 12-25 09:33 | 似然以「至少 1 條」為條件，用在至少 3 條才收的清單上差別不大 | 改成以 3 條為條件：群數對 130 → 151／300（38 好 17 壞，p 0.006），最多差一群 258 → 276（p 0.0001），沒有尾巴的樹 | `rv.m3` 的 F、L3b；`jobs/N6-A03.log` | 已處理：之後真實收法的清單一律用 `--min-seen` |
| S76 | 12-25 10:12 | 兩段定序的 read 可以直接接在一起當成同一份資料（G4、G6 的 `alloc`） | 模擬器每次抽 read 都重抽 SNV 位置，兩段的 read pair 互相矛盾，每棵 1–3 萬條 read 被拆掉；同一批樹 93 → 72 | `post.tsv` 的 `# split`；LOG 10:12 | 已處理：G4、G6 作廢；其他 170 組查過沒有這個問題；集中加深有沒有用，這次沒有答案（I25） |
| S77 | 12-25 09:46 | dev 上某個設定的小幅進步可以代表新樹 | 只在 dev 上多幾棵的差別，換一批樹不一定還在（數字見 LOG 的保留組判定，這裡不寫） | LOG 09:46 | 已處理：結論以保留組為準 |
| S78 | 12-25 10:23 | 40× 的進步來自新方法更會分開 CCF 相近的 clone | 替現有做法加「至少答 3 群」，dev 上就有 155／300，和新方法的 153 一樣；現有做法太常只答 1–2 群 | `verify_1/REPORT.md` | 已處理：寫進 REVIEW 與 PROTOCOL，之後都要列這條基線 |
| S79 | 12-25 10:23 | 評分程式不受尾巴突變影響 | 尾巴 SNV 被算進真 clone，差 1–6 棵 | `verify_3/REPORT.md` E1 | 已處理：REVIEW 改用正確值，PROTOCOL 檔尾說明 |
| S80 | 12-25 10:55 | 模擬的 40× 和真實檔名上的深度是同一種（探勘） | HG008 檔名深度是 diploid 推算值，平均深度只有 68–72%（ONT 63× 其實 45×、PacBio 116× 是 79×） | `scout_8/hg008_materials.txt` | 已處理：寫進 REVIEW「限制」；和真實資料比時要用平均深度 |
| S81 | 12-25 10:55 | 八株選殖株的樹可以當 bulk 的群數參考（探勘） | 八株是 p13 分出的路線，主要 bulk 是 p23，可能多出或少掉 clone〔推論〕 | `scout_8/hg008_materials.txt` | 已處理：HG008 沒有群數真值，本來就只當觀察 |
| S82 | 12-25 10:58 | SNV 在基因組上均勻分布，模擬的 read pair 數代表真實（探勘） | COLO829 的 SNV 會成簇（33 kb 內的對是均勻分布的 1.7 倍），但非主幹的 SNV 很少有同類的鄰居：747 個裡只有 120 個（16%） | `scout_8/colo829.txt` | 未處理：模擬的 read pair 對小 clone 的幫助可能高估或低估，方向不明 |
| S83 | 12-25 10:58 | CCF 相近的 clone 是少數情形（探勘） | AML 單細胞：91 個樣本中 57 個（63%）至少有一對突變的細胞比例差 < 0.10（有些可能本來就同一個 clone） | `scout_8/morita.txt` | 已處理：支持把「相近的 clone」當主要問題；寫進 REVIEW |


## 不要提以下機制，也不要提行為等價的變體
1. 輸入：甲基化把 read 分成的兩群來自 clone：某支系丟失一條 HP 後，那條 HP 上的分群應減少；40× 20 kb long read 找到的 SNV 加上 1000× 同樣本標靶 short read，兩批讀數放進同一個似然；40× 100 kb long read 加上 3000× 同樣本標靶 short read；100 kb long read 兩段定序：40× 找 SNV，再只對找到的 SNV 加深到 300×；約 10 倍密的完美標記（甲基化的理想上限）和 SNV 一起連結分群；只靠 read 的條件先拿掉 HG008 的可疑 SNV，看群數會不會從 7 降下來；同一棵樹的 
2. 群數決定：把樹、CCF、群大小、purity 誤差與 SNV 歸屬全部加總，用每個群數的後驗機率決定群數，取代逐步加群的檢定；T1 的群數後驗改答中位數；相連 SNV 一起被看到的機率改用聯合機率（修正 T1 似然的錯）；同一個後驗重複 8 次抽樣取平均（T1 是 2 次），減少群數答案的抽樣亂數；第一名和第二名群數的證據差小於抽樣誤差時，重複 8 次重算；每個 SNV 可以屬於中性尾巴（1/x² 密度），不必硬塞進某個 clone；有、沒有中性尾巴的兩個模型依對數證據加權平均；尾巴突變分成在哪個 clone 裡，相連 read 用條件機率；沒有尾巴、有尾巴（用相連 read）兩個模型依對數證據加權平均
3. 群中心與歸屬：每個 SNV 有自己的漏讀率（細胞有突變、read 沒讀到），從同一份讀數估分布並積分掉；每個 SNV 的漏讀率，分布從生殖系 het 量（和 clone 無關），對它積分；兩段定序的第二段獨立抽時，似然以第二段看得到為條件；每條 read 多一個「來自腫瘤還是正常細胞」的分數（甲基化），把分數的機率放進似然；2000 個 SNV＋100 kb 兩段 300×：每條 read 的腫瘤／正常來源分數（AUC 0.90）放進似然
換參數、加門檻、加權重、加特例都不算不同的做法。請提一個真正不同的做法。

## 交回（只交 1 個候選）
從四種動作選一種：深入（現有方向的機制還沒釐清）、換表示（換一種資料表示或統計量）、相鄰問題（改解一個相鄰的問題）、換方向（關鍵假設被推翻）。然後寫：連回哪個意外（S 編號）、可核對的觀測（檔案）、機制、競爭解釋、兩者在哪個評估單位做出不同預測、最便宜的區分測試、判敗條件、估計成本。提不出不同預測時，寫明缺少哪個觀測。
