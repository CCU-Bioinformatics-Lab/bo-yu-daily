# 新舊模擬器 vs 真實 long read：CONIPHER＋事後補 long read 層 vs diplosim（2026-12-12，計畫）

**問題（使用者 2026-12-12，週會方向）：** 和 CONIPHER 這類專門產生重建用模擬資料的模擬器比，diplosim 能不能產生更接近真實 long read 的 bulk 資料，幫助驗證重建軟體？

**為什麼要這樣比：** 12-07 A1 已顯示總 VAF 新舊重疊；HP、配對只有 diplosim 有，直接比「新 vs 真實」答案事先知道（A1 README「不能說明」）。
所以舊版要給一個公平的 long read 版本：**CONIPHER 輸出 ＋ 事後補 long read 層**（任何人拿 CONIPHER 想測 long read 工具時最直接的做法）。

## 三組模擬（每株真實資料各配一套，深度、SNV 密度、純度、拷貝數狀態比例對齊該株）
- **O（舊＋事後補）：** CONIPHER `tx_simulation` 產生樹與 SNV 計數；每個 SNV 隨機 50% 放到 HP1／HP2，alt 全給該 HP，ref 依兩 HP 拷貝比例二項拆；
  配對：同 HP、距離 < 讀長的 SNV 對，跨讀 read 數照 diplosim 同公式，但每條 read 在兩個 SNV 上**各自獨立**依該 SNV 的 hVAF 抽 alt（不知道樹）。
- **N0（diplosim 預設）：** main `0260625`，只開 `--read-length`、`--snvs-per-mb`、`--cn-contiguous` 等對齊用旗標。
- **N1（diplosim＋已在 main 的 opt-in 逼真度旗標）：** N0 ＋ `--pair-copy-reads --pair-copy-tree --pair-read-error 0.008 --hp-rho 0.01`。

## 真實資料（已有表，不重抓）
- 每 SNV HP 表：`/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/<LINE>.snv.tsv.gz`（H1437、H2009、HCC1395、…）。
- 配對分類：`autoexp/20261211b/explore_1/work/`（`pair_classes.tsv`、`mclass.tsv`、`errmodel.tsv`、`ppsnv.tsv`、`decay.tsv`）；原始配對 `/bip8_disk/boyu114/autoexp_20261211b_data/explore_1/pairs/`。

## 統計量與判準（看結果前寫定）
- S1 總 VAF 分布（新舊共有的量，預期三組一樣）。
- S2 主幹 hVAF 分布（hVAF > 0.8 的位點占比與中位數）。
- S3 HP 深度占比（SNV 所在 HP 的深度／總深度）中位數與 IQR。
- S4 配對四配子比例（≥ 8 條跨讀 read、類別 ≥ 2 reads），依 HP 拷貝數 c = 1、2、≥ 3。
- S5 c = 1 區的配對類別（cis／nested／split）比例。
- 判準：每株、每個統計量，真實值是否落在該組模擬（≥ 20 seed）的 90% 區間內；報每組「落在區間內的株×統計量」數。主張「新版較好」需 N0 或 N1 的覆蓋數 > O，且 S1 不比 O 差。
- 不能說明：樹或演化過程是否真實（N3）；細胞株不是病人腫瘤；拷貝數狀態用細胞株的實測比例。

## 執行細節（2026-12-12，跑模擬前寫定；只補計畫沒寫的操作定義，判準不變）
- **株：** H2009、H1437、HCC1954（有每 SNV 表＋配對分類＋Wakhan）。HCC1937 不用：CRAM 有 36.6% 重複 read，每 SNV 表的深度與計數未去重（只有配對已去重）。HCC1395 不用：沒有配對分類（explore_1 因只 47% read 有 phase 跳過）。
- **拷貝數（Wakhan rank 1，同 explore_1：H2009 2.39_0.97、H1437 2.87_1.0、HCC1954 4.59_0.99）：** 真實 SNV 比例（去掉 0+0）→ 三組共用的 CONIPHER 參數（diplosim 用同一組）。只對齊粗分類（1+1、1+0、LOH ≥2 份、不平衡 gain、平衡 gain），用 diplosim 4 seed 檢查：
  - H2009：`prop_pos_gained 0.387`、`prop_pos_lost 0.297`、gain = 9:9:1（A:B:both）、loss = loss_B:cnloh_B 1:5。真實 .316/.047/.250/.350/.037，模擬 .316/.049/.248/.366/.021。
  - H1437：gained 0.495、lost 0.216、gain 5:5:2、loss 只 cnloh_B。真實 .289/.001/.215/.406/.089，模擬 .289/0/.216/.411/.084。
  - HCC1954：`clonal_wgd`、gained 0.66（gain_A、gain_B）、lost 0.17（loss_B、cnloh_B）。真實 LOH .082／不平衡 .744／平衡 .168，模擬 .087/.743/.170。限制：CONIPHER 事件模型下 WGD 後沒有 c=1（真實 16%），無 WGD 時沒有 c≥3（真實 H2009 5%、H1437 7%、HCC1954 52%）。三組相同限制。
- **其他對齊：** 深度＝真實中位數（95、75、72）；SNV 密度 47、26、7 /Mb（= 真實 SNV 數 / 2,875 Mb）；純度＝Wakhan（0.97、1.0、0.99）；4 clones、`prop_truncal_snvs` 0.8（同 explore_1）；每個模擬 20,000 SNV；`--read-length` 由真實 decay.tsv 算：使 (1−d/L) 在 0–30 kb 的平均等於真實跨讀比例（依 bin 寬加權）→ H2009 28,000、H1437 33,000、HCC1954 30,000。所有組的配對只用距離 ≤ 30 kb（真實的抽取窗）。
- **O 的位置：** CONIPHER 的 CHR/POS 乘以 (n_snv / 密度) / CONIPHER 基因組長，等同 diplosim 的縮放；位置與拷貝數無關（CONIPHER 原樣，不做 contiguous）。HP1＝CN_A、HP2＝CN_B。ref 拆分機率＝c_X/(c_X+c_O)（兩者 0 時 0.5）。配對平均跨讀數＝coverage/2·(L−d)/L·w，w＝兩位點該 HP 平均拷貝（purity·c_X + (1−purity)·1）；每條 read 在兩個 SNV 各自以該 SNV 觀測 hVAF 抽 alt。
- **seed：** seed 1 起，取前 20 個 O、N0、N1 都跑成功的 seed（diplosim 在高密度會因重複位置中止）；三組用同一批 seed。
- **統計量的操作定義：** S1–S3 用 A1 `stats.py` 的 SNV 篩選（X 上 alt ≥ 3 且 ≥ 90% tagged alt 在 X）；S1＝總 VAF 中位數與 IQR（q75−q25）；S2＝hVAF > 0.8 占比與 hVAF 中位數；S3＝HP 深度占比中位數與 IQR。S4、S5 用 explore_1 `analyze.py` 的分類（pattern ≥ 2 reads、pair ≥ 8 reads、同 state、同 c、SNV phased alt ≥ 2；真實端 LOH 區加未 tag read），c 分 1、2、≥3；S4＝四配子占比（3 個），S5＝c=1 的 cis、nested、split 占比（3 個）。每株 12 個統計量，共 36 格。
- **區間與缺值：** 90% 區間＝20 seed 的 5%–95% 分位數（含端點）。某 seed 該格 pair < 30 或 SNV < 150 → 該 seed 缺值；有值 seed < 10 → 該格記「模擬做不出」，算 out。

## 追加（2026-12-12，看過第一輪結果後；標「探索」）
- 第一輪 O 的 ref 拆法不公平：ref 依拷貝比例拆，沒扣掉已放在該 HP 的 alt，1+1 區 hVAF 被釘在約 0.67，c=1 也有 60–80% 四配子（`REPORT.md` caveat）。「新版較好」的差距一部分來自這個定義，不是 CONIPHER 本身。
- 追加 **O2（較公平的事後補）：** 該 HP 的深度 ~ Binomial(總深度, 期望 HP 分子占比 (t·c_X＋(1−t))／(t·(c_X＋c_O)＋2(1−t)))，且不少於 alt；ref_X＝深度_X − alt；配對照 O（兩個 SNV 各自獨立抽，不知道樹）。
  統計量、seed、判準不變；O2 是看過結果才加的，結論標「探索」，主張只寫成「在這個公平版本下 N 是否仍勝 O2」。
