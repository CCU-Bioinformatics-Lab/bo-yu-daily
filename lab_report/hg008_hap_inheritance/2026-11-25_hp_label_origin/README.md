# HG008 八株的 97.7% HP 一致率是怎麼來的（2026-11-25）

**結論：** 97.7% 不是直接比各株的 HP1／HP2 編號。程式先把每株、每個分相區塊轉成同一套座標（GIAB 正常細胞組裝的 hap1／hap2），轉完才比。如果直接比原始編號，一致率只有 55.3%，所以老師的顧慮成立，轉座標這一步是必要的。轉完的 hap1／hap2 是同一條物理染色體，不是父源或母源。

使用者問題：11-25 週會待辦第 1 項（Q1）。用到的會議：2026-11-25。

![HP 編號轉座標](hp_label_origin.png)

A 是示意（錨點數與位置非真實資料）；B 是實測。

## 流程（照順序）

```
每株 PacBio reads ──HiPhase（NIST 跑，不是 LongPhase）──> 每株各自的 GT 0|1／1|0 + PS 區塊
                                                               │  （PS、0/1 只在這株、這個區塊內有意義）
GIAB v0.4 somatic VCF：每個 SNV 在 HG008-N v6.3 組裝的 hap1 或 hap2 ──┐
                                                               ▼
對每株每個 PS 區塊：找區塊內其他 truncal SNV 當錨點（留一法，不含被測 SNV）
   錨點 ≥ 3 個且 ≥ 80% 同方向 → 決定「這區塊的 0|1 = hap1 還是 hap2」
                                                               ▼
被測 SNV 在每株得到一個 hap1／hap2 → ≥ 2 株有值且全同 = 一致
```

1. **分相：** NIST 用 HiPhase 1.5.0，每株單獨跑；輸入是該株的 PacBio BAM、正常細胞 germline VCF（HG008N v6.3 dipcall）和該株 DeepSomatic VCF。〔程式〕各株 `HG008T-*.deepsomatic.vcf.gz` 標頭 `##HiPhase_command`。我們沒有自己跑分相。
2. **編號：** GT 0|1／1|0 與 PS 是每株、每個區塊各自的編號。八株各有 2,235–3,169 個含 truncal SNV 的 PS 區塊〔實測〕。
3. **共同座標：** GIAB v0.4 somatic VCF 的 `HG008Nv63SOMATICVARIANT` 標出每個 somatic SNV 落在正常細胞組裝的 hap1 或 hap2（腫瘤組裝 HG008-T v3.4 對兩條正常單倍型分別比對）。這份標籤來自 bulk 腫瘤，和八株的分相無關。〔程式〕VCF 標頭 `##CL=vcfeval`、`##INFO`
4. **轉座標：** `tools/hg008_snv_hap_inheritance.py:121-160`。每株每區塊用錨點決定方向，再把被測 SNV 的 GT 換成 hap1／hap2。
5. **比較：** 同上檔 `:161-162`。≥ 2 株有值且全同就算一致；隨機基準 0.5^(k−1)。

## 數字〔實測〕（來源 `../2026-11-24_hg008_genome_hap_inheritance/tables/snv_hap.tsv`）

| 同一批 3,232 個 main clone SNV | 全部帶它的株都同一個值 |
|---|---|
| 直接比原始 GT（0\|1／1\|0） | 55.3% |
| 轉成 GIAB hap1／hap2 後比 | 97.7% |
| 隨機基準 | 6.6% |

- main clone SNV × 株，共 63,752 列：有轉成座標的 22,050 列（35%）；其餘是沒分相或不是雜合 14,149 列、錨點 < 3 個 27,001 列、錨點方向不一致 552 列。
- 有轉成座標的列中，98.9% 的錨點全部和 GIAB 標籤同方向。這代表每株的分相和 bulk 組裝的分相彼此吻合。
- 原始 GT 一致率 55% 高於隨機 6.6%。**更正（2026-11-26）：** HiPhase 不沿用輸入 VCF 的相位（`docs/user_guide.md:343-344`）。較可能的原因是每個 block 第一個雜合位點固定寫成 0|1（`src/astar_phaser.rs:374-376`），兩株的 block 從同一個 germline 位點開始時，原始編號就指同一條。是否能完整解釋 55%，未計算。〔程式〕〔推論〕見 `research/hp_block_orientation_review_2026-11-26.md`。

## 能證明什麼、不能證明什麼

- 能：同一個 main clone SNV，在各株都和附近的 main clone SNV 保持同一種相對關係（同條或不同條），所以能轉到同一條物理染色體。這和 `../2026-11-20_hg008_phase_inheritance/` 的成對分析（95.4%）是同一件事的兩種算法。
- 不能：
  - **不能說親本來源一致。** hap1／hap2 是 GIAB 組裝的編號；PRCGAP 和 GIAB 的編號在 14／23 條染色體相反（`../../hp_snv_ratio/2026-11-07_hg008_giab_hap_concordance/`）。
  - 錨點和被測 SNV 都是 main clone SNV，方向由其他 main clone SNV 決定。這不是循環論證（被測 SNV 不當自己的錨點，各株分相彼此獨立），但只測「相對位置有沒有保持」。
  - 65% 的 SNV × 株沒轉成座標，沒有證據；這些多在 LOH、拷貝數改變或分相區塊短的區段〔推論〕。
  - 八株也是建參考樹用的資料，不是獨立驗證。

## 這個結果會改變什麼決定

不改模擬器（HP 50%、獨立維持）。投影片上「97.7% 一致」要改寫成「轉成同一套組裝座標後 97.7%；直接比原始編號 55%」，並註明不是親源。

## 重跑

```bash
D=lab_report/hg008_hap_inheritance
python3 tools/plot_hg008_hp_label_origin.py $D/2026-11-24_hg008_genome_hap_inheritance/tables/snv_hap.tsv \
  $D/2026-11-25_hp_label_origin/hp_label_origin.png   # 同時印出 55.3／97.7／6.6
```

## 定序平台（2026-12-02 查，回應 12-02 週會待辦第 1 項）

**結論：** 八株建樹和分相只用了 PacBio HiFi（BCM Revio）。NIST 公開目錄裡，八株沒有 ONT 資料，所以沒辦法換 ONT 重跑做交叉驗證。

- 建樹用的 SNV：各株 `HG008T-*.deepsomatic.vcf.gz`，出自 PacBio HiFi somatic WDL pipeline，輸入是 BCM Revio 的 tumor BAM 對 HG008-N-P。〔程式〕各株 `README_HG008-T-*_vs_HG008-N-P.md:8-11`（本機 `/big8_disk/boyu114/benchmark_data/GIAB/HG008/clones/`）
- 分相：同一個 pipeline 內的 HiPhase，用 HG008 正常組裝。〔程式〕同檔 `:59`、`:80`
- 八株在 NIST FTP 上的平台〔repo〕列 `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/NIST/HG008-T_clones/`，2026-12-02：

| 平台 | 哪幾株 | 備註 |
|---|---|---|
| PacBio HiFi（BCM Revio） | 2D6、2E6、3E4、SC14、SC24、SC28、SC6、SC9（8 株） | 現在建樹、分相用的資料 |
| Illumina 短讀長（BCM ILMN，附 DRAGEN 分析） | 同 8 株 | 短讀長，違反需求表「只用 long read」；只能當對照，不能當建樹輸入 |
| PacBio CiFi（UC Davis） | 3E4、SC14、SC24（3 株） | 仍是 PacBio，屬 3C／Hi-C 類 long read；不是 ONT |
| KaryoLogic | 多株 | 核型，不是定序 |
| ONT | 無 | 在上述目錄、2026-12-02 列出的子目錄裡沒找到 |

- 共用副本 `/big8_disk/yungjen114/data/HG008/ONT/` 的 ONT 63×、ONT-UL 54× 是 bulk 腫瘤（Liss lab 0823p23 批），不是這八株，也不是同一條培養路線（見 `HOW_TREE_WAS_BUILT.md:120`）。
- 注意：3E4 的 PacBio 是 p15plus7，Illumina 是 p15plus11，取樣代數不同；其他株兩平台同一代。

**可行的交叉驗證（未做，帶到週會）：** ① 同 8 株 Illumina（DRAGEN）SNV 對照 PacBio SNV 和樹形，但它是短讀長，不能分相；② 3 株 CiFi 檢查分相區塊的方向；③ bulk 的 ONT 只能比 bulk 層級的統計，不能換掉八株的樹。

## 錨點標籤（GIAB hap1／hap2）用了哪些定序資料（2026-12-06 查）

**結論：** 錨點的 hap1／hap2 編號由**正常細胞組裝 HG008-N v6.3** 定義；腫瘤組裝 HG008-T v3.4 只負責判斷每個 SNV 落在哪條。兩份組裝都用了 PacBio HiFi 和 ONT，正常組裝另外用 Hi-C。所以跨株對齊間接用到 ONT，但八株自己的分相仍只有 PacBio。

| 組裝 | 角色 | 定序資料 | 來源 |
|---|---|---|---|
| HG008-N v6.3（正常） | 定義 hap1／hap2；chromosome-scale 分相 | verkko 2.2：PacBio HiFi＋herro 校正的標準 ONT＋Hi-C | 〔repo〕v0.4 README「Assemblies used」第 1 點；v0.3 README 第 120 行 |
| HG008-T v3.2（腫瘤；v3.4 是它的 polishing 版，分相相同） | 每個 SNV 對到正常的 hap1 或 hap2 | verkko 2.2.1；GenBank 登記為「PacBio; Oxford Nanopore PromethION」，覆蓋 130×；細胞是 Liss 0823p23 bulk | 〔repo〕NCBI `GCA_061372725.1` dataset report（2026-12-06 查）；CNV v0.6 README 第 195–197、223 行 |

- v0.4 VCF 標頭 `##CL=vcfeval -b dipHG8Nv6.3… -c dipHG8Tv3.4…`：SNV 是「腫瘤組裝每條單倍型對正常組裝對應單倍型」比出來的〔程式〕VCF 標頭。
- 腫瘤組裝的候選 verkko 跑法在 FTP `Liss_lab/analysis/Verkko_assemblies_05162024/HG008T/`：`PBhifi_UL_ONTq26`、`BCMhifi_UL_ONTq26`（PacBio HiFi＋ultra-long ONT），以及 herro 校正版（其中 `PBhifi+20kbBCMhifi_UL_ONTq26_herro` 有 `8-hicPipeline/`，用了 Hi-C）〔repo〕FTP 目錄列表。
- **待查：** v3.2 是從哪一個跑法整理（curate）出來的，以及腫瘤組裝有沒有用 Hi-C，在 v0.3／v0.4 README、CNV v0.6 README、GenBank 紀錄裡都沒寫。GenBank 只寫平台，沒寫 ONT 是標準還是 ultra-long。
- **意義〔推論〕：** 腫瘤組裝來自 p23 bulk，不是八株；錨點只用 truncal SNV，八株都有，所以來源批次不同不影響錨點。但「跨株 HP 對齊只靠 PacBio」的說法要改成「八株分相只用 PacBio；對齊的錨點來自 PacBio＋ONT（＋Hi-C）組裝」。
