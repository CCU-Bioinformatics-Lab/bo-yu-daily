# D：本機可行性盤點：新舊模擬器 vs 真實資料（2026-11-18）

只讀調查。沒有改 repo、沒有下載。唯一實測是在 scratchpad 跑現有 release 執行檔，加上讀現有表格。
會議依據：11-18 summary §四（`meeting_record/2026_11_18_meeting_summary.md:36-44`）、11-11 summary §七（`meeting_record/2026_11_11_meeting_summary.md:82-89`）。

## 0. 結論先講

1. **SNV-only 時，新舊模擬器的 REF／ALT／DEPTH 不只分佈相同，同一個 seed 下逐位點完全相同。** 原因是 HP 標籤不論 `prop_snv_on_b` 是多少都會消耗同樣的亂數，而且標籤不進入 depth 或 alt 的抽樣。〔程式〕`diplosim/src/hp.rs:28-31`、`sequencing.rs:145-151`〔實測〕見 §1.3。
   所以**只用 ref／alt 總計數的真實資料比較，不管資料集、指標怎麼選，都分不出新舊模擬器。**
2. 能區分新舊的只有 HP 層的量：(a) SNV 落在 HP2 的比例；(b) 每個 SNV「同 HP ref／alt／另一 HP ref」三個數；(c) 同一條 read 的 SNV 對（cis／trans）。其中 (b) 是舊模擬器根本沒有的欄位。舊模擬器的 SNV 補上隨機 50% 標籤後，(b) 也和新模擬器逐位點相同（§1.3）。真正能區分的只剩 (a) 和 (c)。
3. 真實端已在磁碟上、可直接用的 HP 分開計數只有 **HG008 ONT 與 PacBio 的 `data_hp.tsv`**，以及 **HG008 ONT 的 SNV 對表**。HCC1395 也有 `real_per_snv.tsv`，但 HCC1395 驗證已暫停。PRCGAP、COLO829 T2T 只有組裝層級的每 HP depth／VAF，沒有 read 層級的 ref／alt。
4. 「給新舊模擬器同一棵樹」如果用 HG008 參考樹，就變成「模擬 HG008」，和 O6 衝突。可行做法見 §3。

---

## 1. diplosim 的生成步驟（依執行順序，`diplosim/src/lib.rs:68-115`）

| # | 步驟 | 程式 | 和真實 long read 資料不同的假設 |
|---|---|---|---|
| 1 | 隨機二元樹：把 leaf 隨機切兩半，遞迴，再隨機剪 leaf 到 `n_clones`＋normal | `topology.rs:57-65`（split）、`68-95`、`97-106`（prune）、`109-112`；呼叫 `lib.rs:75` | 樹形只有一種生成規則（CONIPHER），沒有出生／死亡或選擇的過程；clone 大小和樹形無關 |
| 2 | SNV 分到樹的邊：`prop_truncal_snvs`（預設 0.5）放 trunk，其餘切段分給 subclone 的邊 | `evolution.rs:273-285`（`n_subclonal` 在 :275）、`partition` :255；`lib.rs:76` | SNV 數和邊的長度或時間無關；truncal 比例是固定參數（HG008 實際 truncal 3,845／5,816 ≈ 0.66，`lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/README.md:115`） |
| 3 | CN 事件 | `evolution.rs:421-` 等 | SNV-only 預設是 0（`params.rs:17-22`，DECISIONS 2026-11-12），所以全部是 1+1。真實 HG008 只有 43.4% 是 1+1（`lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/README.md:56`） |
| 4 | 每個 SNV 的 HP：每個位置抽一個 uniform，< `prop_snv_on_b` 就是 B（HP2），彼此獨立 | `hp.rs:28-31`；`lib.rs:77` | 獨立 50%（已定案）。沒有 1 kb 內的 cis 聚集（2.5–4.5% 相鄰配對，DECISIONS 2026-11-12） |
| 5 | 對稱改名：B 位置的 A、B 對調 | `hp.rs:37-54`；`lib.rs:78` | 只改標籤，CN 總數和 mutated 份數不變 |
| 6 | 樣本：purity ~ U(min, max)；clone 比例 ~ Dirichlet(1,…,1) × purity；normal = 1 − purity | `sequencing.rs:59-67`；`lib.rs:80` | clone 比例和樹形無關（Dirichlet 平坦），所以內部節點也可以有很大的比例；只有一個 sample |
| 7 | 期望 VAF、CCF | `sequencing.rs:82-129` | — |
| 8 | **depth ~ Poisson(coverage × CN／平均 CN)**；**alt ~ Binomial(depth, VAF)** | `sequencing.rs:145-151` | Poisson 的 VMR 是 1。真實 HG008 ONT 1+1 區的 ClairS PASS 位點 VMR 4.66，PacBio 2.7〔實測〕§2.4。2026-11-06 移除了 `depth_dispersion`（DECISIONS 2026-11-06）。沒有 mapping、reference bias，也沒有 caller 偵測門檻（真實 SNV 是 ClairS PASS 選出來的） |
| 9 | **HP 拆分**：alt 全部給 SNV 所在的 HP X；ref 用 1 次 Binomial 拆，另一條 HP 的機率是 F_O／(F_X − M + F_O) | `hp.rs:68-102`（:93）；`lib.rs:96` | 沒有 HP0／unphased（真實 ONT 22.8%、PacBio 25.7% 的 read 判不出 HP，§2.4）；沒有 mistag 或 phase switch（真實 ONT 有 709／5,816 個 SNV 兩條 HP 都有 alt，PacBio 153／4,995）；沒有定序錯誤。這些都是 N1 規定不模擬的觀測限制 |
| 10 | 位置：染色體依長度抽，位置在染色體內均勻抽；REF／ALT 鹼基隨機 | `output.rs:33-60`（均勻在 :46，鹼基在 :56-57）；`lib.rs:97` | 位置均勻。真實 HG008 有標籤的 SNV 對是均勻預期的 2.6 倍（`lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md`「SNV 對的數量」）；沒有突變 signature、三核苷酸背景、chrX |
| 11 | （選用，`--read-length L`）SNV 對：只取**同 HP**、同染色體、距離 < L 的 SNV 對；跨過的 read 數 ~ Poisson(cov/2 × (L−d)/L)；每條 read 依細胞比例抽一個細胞 → 11／10／01／00 | `pairs.rs:55-90`；同 HP 篩選在 :75-77、Poisson 在 :79、pattern 機率在 :37-50；`lib.rs:99-103` | **不同 HP 的 SNV 對不輸出**（:75-77）；讀長固定；pair read 和單點計數分開抽，互相不一致（DECISIONS 2026-11-15）；沒有錯誤，所以不該出現的 pattern 一定是 0 |

**輸出欄**（`output.rs:107-111`）：`PATIENT SAMPLE VAR_POS CHR POS REF ALT REF_COUNT VAR_COUNT DEPTH TRUE_VAF VAF_OBS TRUE_CCF TRUE_DCF CCF_OBS MUT_CN CN_A CN_B TOTAL_CN CN_PREVALENCE PURITY PLOIDY CLUSTER ALLELE HP1_REF HP1_ALT HP2_REF HP2_ALT`。另有 `_TX.tsv`（CONIPHER 格式，沒有 HP 欄，:148-174）、`_pairs.tsv`（`VAR_POS_I VAR_POS_J CHR POS_I POS_J DIST HAP N11 N10 N01 N00`，:226）、`_cloneprops.tsv`、`_treeedges.tsv`、`_info.tsv`、`truth/`（genotypes、edges、events，:278-319）。

### 1.2 SNV-only 時新舊模擬器的差別〔程式〕

「舊」＝`--prop-snv-on-b 0`（DECISIONS 2026-10-30：設 0 時和 CONIPHER 模型相同）。

| 統計量 | 新（0.5） vs 舊（0） | 理由 |
|---|---|---|
| 樹、SNV 的邊、purity、clone 比例 | **相同**（同 seed 逐位元相同） | `draw_alleles` 不論 prop 都抽 n 個 uniform（`hp.rs:29-31` 的註解），後面的亂數序列不變 |
| REF_COUNT、VAR_COUNT、DEPTH、VAF、CCF 的分佈 | **相同**（同 seed 逐位元相同） | depth 和 alt 只看 CN 總數與 mutated 份數（`sequencing.rs:105-107, 145-151`），對調 A／B 不改這兩個值 |
| 位置（CHR、POS） | **相同** | `assign_loci` 不讀 allele（`output.rs:33-60`） |
| HP 對稱的三個數：同 HP ref、alt、另一 HP ref | **相同**（同 seed 逐位點相同） | 1+1 時 F_X = F_O = 1、M = 細胞比例，`p_other` 和 X 是哪一條無關（`hp.rs:85-93`） |
| `ALLELE`／SNV 在 HP2 的比例 | **不同**：0.5 vs 0 | 定義 |
| 依 HP1、HP2 欄位的統計（例如 HP1_ALT 的分佈） | 不同，但只是 (a) 的重新排列 | 同上 |
| `_pairs.tsv` 的對數與距離分佈 | **不同**：舊的全部 SNV 對都是同 HP，對數約 2 倍；新的約一半 | `pairs.rs:75-77` |
| 每一對同 HP SNV 的 pattern 機率 | 相同 | `pattern_probs` 和 HP 無關（`pairs.rs:37-50`） |

開 CNA 時：總計數仍然相同（對稱改名，`hp.rs:37-54`），只差 CN_A／CN_B 和 HP 拆分。這不在 SNV-only 範圍內。

### 1.3 實測（read-only，scratchpad）

`diplosim/target/release/diplosim`（2026-11-15 18:05 編譯，和 `src/*.rs` 最後修改時間相同），5 clones、3,000 SNV、seed 7、purity 1、coverage 60、`--read-length 30000 --snvs-per-mb 1`，prop 0 和 0.5 各跑一次。輸出在 `/tmp/claude-1024/-bip8-disk-boyu114-main-work/4c5e58b0-3143-43a9-ac39-220ac5d9e028/scratchpad/val/run/`。〔實測〕

- REF_COUNT、VAR_COUNT、DEPTH、CLUSTER、TRUE_CCF、CHR、POS：3,000 列全部相同。
- HP2 比例：0.000 vs 0.516。
- 三個 HP 對稱的數（同 HP ref／alt／另一 HP ref）：3,000 列 100% 相同，平均 7.86／22.14／30.26。
- `_pairs.tsv` 列數：101 vs 55。

**意義〔推論〕：** 「新舊模擬器誰更接近真實」在 SNV-only、1+1 下只剩兩個能區分的地方：
(a) HP2 比例。真實 HG008 已經量過：0.97（`lab_report/hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio/README.md` §1）；ONT 已定相 SNV 中 HP2 占 0.500（§2.4）。這等於重複 11-12 已定案的比例。
(c) cis／trans 的 SNV 對：真實 HG008 不同 HP 的 truncal × L111 對中，兩個都 alt 只有 6 條，同 HP 是 330 條（`lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/README.md`「truncal × L111」表）。沒有 HP 的模型，在 read 層級等於把兩個 SNV 放在同一個分子上，會預測 trans 對也有 11。但 diplosim 現在不輸出 trans 對（`pairs.rs:75-77`），要比 (c)，模擬端要多算 trans 對（新寫，或在比較腳本裡算）。
其他「資料像不像真實」的差距（depth 變異、unphased、mistag、位置聚集、偵測門檻），新舊模擬器都一樣有，所以只能回答「兩者共同離真實多遠」，不能回答「新的是否比舊的近」。

---

## 2. 真實端資料盤點

### 2.1 已經有 HP 分開計數的（可直接用）

| 資料 | 路徑 | 內容 | purity | depth | 區域 | 參考樹 |
|---|---|---|---|---|---|---|
| HG008 ONT（p23） | `/bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv`（＋`data.tsv`、`labels.tsv`） | 5,816 SNV；`ref/alt_hp1`、`ref/alt_hp2`、`ref/alt_unphased`、`snv_hp` | 設 1.0；truncal VAF 中位 × 2 = 0.96 | 中位 54（平均 52.6） | ClairS PASS ∩ NIST CNV v0.6 1+1 區 | 有：8 株參考樹層 `labels.tsv`（truncal 3,845、L111 136、L48 5、L16 2、other 182、none 1,646） |
| HG008 PacBio（p23） | `/bip8_disk/boyu114/hg008_haploclone_pacbio/input/` | 同上格式，4,995 SNV | 核對 1.00 | 中位 107 | 同上 | 同上（truncal 3,871、L111 137、none 798） |
| HG008 ONT SNV 對 | `lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/pairs.tsv`（4.4 MB） | 58,955 對 ≤ 100 kb；`hp1 hp2 layer1 layer2 reads AA AR RA RR other`，**含不同 HP 的 SNV 對** | 同上 | 每對 read 中位 30–32 | 同上 | 有 layer |
| HG008 ONT SNV 對（C4 格式） | `/bip8_disk/boyu114/hg008_haploclone/c4/pairs.tsv` | 46,963 對**同 HP**；`hap n11 n10 n01 n00`（和 diplosim `_pairs.tsv` 同口徑） | — | — | 97% 來自沒有標籤的密集區（`lab_report/cooccurrence/2026-11-15_hg008_c4_rebuild/README.md:36`） | — |
| HCC1395（**暫停**） | `lab_report/hcc1395/2026-10-31_hcc1395_ppc_tuning/2026-10-31_diplosim_ppc_hcc1395_lost045/tables/real_per_snv.tsv` | 31,595 SNV；`ref1 alt1 ref2 alt2 ref0 alt0` | ASCAT 0.97（`lab_report/INDEX.md:114`） | t50 | 全基因組，含 CNA（ploidy 3.06） | 沒有 |

來源：`lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/README.md:110-118, 149-153`；`build_input.py` 檔頭。

### 2.2 只有組裝層級或沒有 read 計數的

| 資料 | 有什麼 | 缺什麼 | 註 |
|---|---|---|---|
| HG008 NIST v0.4 | 9,810 SNV，INFO 有 `chrN_hap1/hap2`，TCN、TAC（`README.md:14` of bulk_rebuild） | VAF 來自組裝，偏 truncal；48、16 層是 0 個 | — |
| HG008 8 株 clone、119 單細胞 | `/big8_disk/boyu114/benchmark_data/GIAB/HG008/`；`lab_report/hg008_tree/2026-11-07_hg008_sc_check/tables/sc_calls.tsv.gz` | short read，沒有 HP；是樹的參考，不是 bulk 計數 | 單細胞比例 8／63／32／16（`2026-11-13_hg008_bulk_rebuild/README.md:7`） |
| HG008 ONT purity 系列 | `/big8_disk/yungjen114/data/HG008/ONT/subsample/<label>/`＋ClairS-TO（`docs/tumor_sample.md:135`） | 沒有 HP 計數 | 屬於純度分析，暫停到第 2 項做完（CLAUDE.md） |
| PRCGAP 8 株 | `/big8_disk/boyu114/benchmark_data/prcgap_sakamoto2026/extracted/`；每個突變的單倍型、`Depth`、`VAF`（`lab_report/hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/README.md:57-61`） | read 對齊到組裝 contig，不是 HP tag 的 ref／alt；`Normal_*` 全 0；過濾偏 clonal；14／23 條染色體 hap 標籤和 GIAB 對調 | 沒有參考樹 |
| COLO829 T2T（Sohn 2026） | `somatic_snvs.vcf.gz`：DP 是單一 HP 的深度（`lab_report/hp_snv_ratio/2026-11-10_colo829_hp_depth_snv/README.md:23`） | 沒有 read 層級 ref／alt，沒有參考樹 | **COLO829 已在 11-06 結案**（CLAUDE.md「目前暫停」） |
| COLO829／其他細胞株 ONT CRAM | `docs/tumor_sample.md`「六種細胞株」 | 沒有 haplotag | 同上；其他株沒有參考樹 |

### 2.3 可重用的程式

| 程式 | 做什麼 | 可否直接用 |
|---|---|---|
| `lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/build_input.py` | ClairS PASS ∩ 1+1 → 自己 pileup（MAPQ ≥ 20），用 NIST 已定相 germline het 判 read HP（±20 kb、≥ 2 個、≥ 70% 一致）→ `data_hp.tsv` | 可，已有 ONT／PacBio 參數 |
| `lab_report/cooccurrence/2026-11-15_hg008_snv_pairs/count_pairs.py` | pysam pileup，用 read 名稱接 SNV 對，數 AA／AR／RA／RR | 可 |
| `lab_report/cooccurrence/2026-11-15_hg008_c4_rebuild/build_pairs.py` | 轉成 haploclone `pairs.tsv`（同 HP） | 可 |
| `lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/pileup_deep_clades.py` | 指定位點的 samtools mpileup alt 數 | 可 |
| `tools/diplosim_ppc_hcc1395.py`（`tools/README.md:13`） | `real`／`sim`／`compare` 三段的 PPC 主程式；`ppc_distance_score.py`（:16）距離評分 | HCC1395 已暫停；依賴 11-06 已移除的雜訊參數（DECISIONS 2026-11-06），只能借**結構**（統計量清單、距離評分），不能直接跑 |
| `tools/hg008_vs_diplosim.py`（`tools/README.md:89`） | HG008 8 株樹 vs diplosim 樹形統計（Colless 等） | 可；這是樹形比較，不是計數比較 |

### 2.4 現有真實表的簡單統計〔實測〕（讀 `data_hp.tsv`，沒有新 pileup）

| | ONT | PacBio | diplosim（SNV-only） |
|---|---|---|---|
| SNV 數 | 5,816 | 4,995 | 參數 |
| unphased read 比例 | 0.228 | 0.257 | 0（沒有 HP0） |
| 兩條 HP 都有 alt 的 SNV | 709（12.2%） | 153（3.1%） | 0 |
| `snv_hp` 判不出 | 956 | 650 | 0 |
| 已定相 SNV 中 HP2 比例 | 0.500 | 0.519 | 0.5（新）／0（舊） |
| depth VMR | 4.66 | 2.70 | ≈ 1（Poisson） |

---

## 3. 限制分析：O6 vs「給新舊模擬器同一棵樹」

**兩條規則的原文：**
- O6（11-11）：「兩條路線不能混成『先模擬再生成 HG008 的樹』」〔會議〕`meeting_record/2026_11_11_meeting_summary.md:89`；整理成「HG008 不模擬；模擬驗證與真實資料驗證分開跑、分開報告」（同檔 :123；CLAUDE.md「驗證模擬」）。
- 11-18 §四：老師提「給新舊模擬器相同的樹，再與真實資料比較」，但明確說只是例子，不要限制探索（`meeting_record/2026_11_18_meeting_summary.md:42-44`）；P3 要求「能重建回原樹」和「資料符合真實」分開驗證、分開報告。

**衝突在哪裡：**
- 「與真實資料比較」時，真實端在本機實際上只有 HG008 可用（§2.1；HCC1395、COLO829 暫停）。HG008 是唯一有參考樹的資料。
- 若「同一棵樹」＝HG008 參考樹（加 p23 單細胞比例 8／63／32／16、各層 SNV 數），就是用 HG008 的樹去模擬 HG008，正是 O6 說的「HG008 不模擬」。
- 混淆的具體風險：(1) 參考樹本身未完全驗證（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/README.md:9`：末端未驗證；P1 說篩選細節還說不清），模擬端會繼承它的錯；(2) 如果再用這些模擬資料調 haploclone，或把模擬結果當 HG008 重建成功的證據，兩條路線就合在一起，HG008 不再是獨立佐證（11-11 :89）；(3) 用一個樣本的樹加比例去比，等於只有一個資料點，容易變成對 HG008 調參（memory：simulator-not-overfit、calibrated-defaults-off）。

**設計上要做到的（避免 O6 混淆）〔推論〕：**
1. 定成**第三個問題**：「模擬資料像不像真實」。它和模擬驗證（已知樹→重建）、HG008 bulk 重建（bulk→參考樹）分開跑、分開報告（P3、O6）。這個比較的輸出不進任何重建評分。
2. 樹的來源有兩個選擇，要寫出取捨，交使用者決定（P4 例外）：
   - **A. 不用 HG008 的樹：** 新舊模擬器都用 diplosim 的隨機樹（同 seed 就是同一棵樹，§1.3），只比和樹無關或對樹不敏感的統計量（HP2 比例、HP 內 VAF 對總 VAF 的關係、cis／trans 對的 AA 率、depth 變異）。這不違反 O6，但比不到「同一棵樹」。
   - **B. 用 HG008 參考樹的高信心部分（truncal、L111、L48、L16）只當條件：** 只為了讓 CCF 分佈可比。要事先寫明：不調模擬器參數、不用來評估 haploclone、只報告差距。這比較接近老師的例子，但要先由使用者／老師確認是否接受 O6 的這個例外。
3. 不管選 A 或 B，都要先承認 §1.2 的結果：只用總計數，新舊一定一樣。比較一定要用 HP 層統計，或 SNV 對層統計。
4. 真實端的觀測限制（unphased、mistag、caller 偵測門檻、密集區）依 N1 不進模擬器。比較時要在**真實端**處理，例如只用已定相 read、排除兩條 HP 都有 alt 的 SNV、排除密集區（規則先寫下）。不然差距主要反映觀測，而新舊模擬器在這部分是一樣的。

---

## 4. 粗估成本

| 真實端候選 | 要算什麼 | 現有程式 | 粗估時間 |
|---|---|---|---|
| HG008 ONT `data_hp.tsv` | 每個 SNV 的 HP 統計（HP2 比例、HP 內 VAF、另一 HP ref 比例、VMR），依參考樹層分組 | 新寫小腳本（讀現有 TSV） | 寫 1–2 小時，跑幾秒。模擬端 diplosim 每次幾秒 |
| HG008 PacBio `data_hp.tsv` | 同上，平台對照 | 同上 | 幾乎不加時間 |
| HG008 ONT SNV 對 `pairs.tsv` | cis vs trans 的 AA 率、對數 vs 距離 | 新寫小腳本；模擬端要加 trans 對（diplosim 改程式要走 M1；或在比較腳本內用 truth 重算） | 腳本 1–2 小時；改 diplosim 是設計決策，不算進來 |
| HG008 重做 pileup（例如改過濾、加密集區規則） | 重跑 `build_input.py`／`count_pairs.py` | 有 | README 沒記錄執行時間〔repo〕；ClairS 本身不用重跑（ONT 2.4 h、PacBio 1.7 h 已完成，`2026-11-13_hg008_bulk_rebuild/README.md:64, 151`） |
| 方案 B（HG008 樹當條件） | diplosim 讀入固定的樹與 clone 比例 | **沒有**：diplosim 沒有輸入樹的參數（`src/` 內 grep `tree_file`／`--tree` 沒找到；樹只來自 `topology.rs:109-112`） | 要改模擬器，走 M1 列方案 |
| HCC1395 `real_per_snv.tsv` | 已有表 | `tools/diplosim_ppc_hcc1395.py` 依賴已移除參數 | **暫停**，不建議 |
| PRCGAP、COLO829 T2T | 只能比 HP2 比例，已經做過 | 有 | 不會改變決定（比例已在 11-12 定案） |

**能改變決定的〔推論〕：** 只有 HG008 的 HP 層與 SNV 對層統計，而且只有 (c) cis／trans 能區分新舊。其他比較只能說「兩個模擬器共同離真實多遠」。這也有用，例如決定要不要在真實端過濾，或要不要重新提 depth 變異，但它不回答「新的是否更接近」。
