# 對下面的結果提 3～5 個質疑

你是嚴格的審查者。每個質疑要寫成一個能實際跑的補充實驗（換參數範圍、換錯誤或雜訊設定、換評估單位、換成真實資料、邊界條件）。不要寫報告檔，把答案當最後回覆交回。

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

## 結果
base 125/300
|-- T1 [主線・群數決定] 把樹、CCF、群大小、purity 誤差與 SNV 歸屬全部加總，用每個群數的後：採用 153/300（+28） 中間量有進步

## 消融
**一句話：〔hold2 出來後填〕**

名詞（後面都用這幾個）
- **看得到的 clone**：第一段定序找到 ≥ 5 個突變的 clone。正式評分用它；另外列「模擬的全部 clone」
- **兩段定序**：先用 40× 的 long read 找突變，再只對找到的突變加深。**門檻**：第一段至少幾條突變 read 才算找到
- **都答 4 群**：不看資料、每棵都答 4。題目只有 3–5 群，它幾乎一定最多差一群，所以「最多差一群」不能單獨當成績
- **尾巴突變**：腫瘤長大時一直產生、不屬於任何 clone 的低比例突變
