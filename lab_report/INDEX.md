# lab_report 索引

一個實驗一個目錄（`YYYY-MM-DD_<主題>/README.md`）。同一主題的實驗放在主題資料夾裡（2026-11-24 合併），新實驗放進對應的資料夾：

| 資料夾 | 主題 |
|---|---|
| `hp_snv_ratio/` | SNV 在 HP1／HP2 的比例與獨立性（findings Q1、Q2） |
| `hg008_hap_inheritance/` | 後代是否在同一條 HP 帶著祖先 SNV（Q3） |
| `sim_vs_real/` | diplosim 和真實資料比（Q4） |
| `haploclone_reconstruction/` | 模擬 → haploclone 重建（Q5） |
| `hg008_tree/` | HG008 參考樹與單細胞建樹（Q6） |
| `hg008_data/` | HG008 原始定序資料本身的性質（深度、read 長度） |
| `cooccurrence/` | 同一條 read 的共現（Q7） |
| `hcc1395/` | HCC1395 細胞株：ASCAT、實測 purity、真實資料表、已結束的舊模擬器調參與 purity holdout 系列 |
| `simulator_choice/` | 模擬器選擇的依據 |
| `autoexp/` | 每次 autoexp 的紀錄、程式碼 branch、main_work 外資料夾的總索引 |

10-22 到 10-30 的早期實驗在 2026-12-14 搬進主題資料夾，最上層只放主題資料夾。本檔列出每個實驗的一句結論和狀態。

> **2026-11-21：使用者解除 HCC1395 暫停**（`../diplosim/DECISIONS.md` 2026-11-21）。以下是 11-04 的原註：
>
> **2026-11-04：HCC1395 的觀察與驗證已暫停**（`../diplosim/DECISIONS.md` 2026-11-04）。下面 diplosim 驗證、調參兩節的「現行」只表示那是暫停前最後的結論，不代表還要接著做。

**依研究問題找：** [`../research/findings.md`](../research/findings.md) 把實驗依研究問題分組，並連到相關的文獻調查。新增實驗時，也在那裡對應的問題加一個連結。

**先看這幾份：**

1. `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_diplosim_purity_summary/`：diplosim 在 HCC1395 5 個 purity 上的驗證總結（10-31 到 11-01 的六步）。
2. `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-03_diplosim_mask_ig_loci/`、`hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-03_diplosim_vmr_t50_repeats/`：總結之後還沒解開的兩個差距，原因都在真實端。
3. `../diplosim/DECISIONS.md`：每個實驗最後採用了什麼。

**狀態：**

- **現行**：目前的結論或方法，可以直接引用。
- **已整理**：結果已寫進另一份總結，要細節才看這裡。
- **被取代**：有更新的版本，以後者為準。
- **原始輸出**：沒有 README，只有表和圖；說明寫在另一份 README。
- **依賴已刪**：用到的資料在 2026-11-04 刪除，結論可讀，重跑不了。

新增實驗時，在對應的表加一列；某個實驗被取代時，改它的狀態。

## 模擬驗證：diplosim SNV-only → haploclone（11-11 主軸第 3 項）

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `haploclone_reconstruction/2026-11-12_diplosim_haploclone_first_run/` | 第一次試跑（5 clone、1,000 SNV、1 個 seed）：binomial 下找回 5 群中的 4 群（ARI 0.95）；CCF 夾在中間的 clone 被拆掉。A1（HP）沒有比 base 好；全部 1+1 時 HP 只讓 CCF 稍準，不提供樹形資訊，預期之內。只有一棵樹 | 被下一列取代 |
| `haploclone_reconstruction/2026-11-12_diplosim_haploclone_hp_vs_base/` | 10 棵樹 × 2 seed：樹關係正確率 A1 − base −0.011（CI −0.036 到 +0.013），符合事先定的「沒差」；CCF 誤差 A1 略小（−0.002，CI 不含 0）；ARI +0.023（CI 含 0）。haploclone 從 5 群找回 3–5 群。SNV-only、1+1、單一 sample 下沒看到 HP 改善樹形（CI 下限 −0.036，未證明等價；11-13 複查通過，投影片說法見 §7）。11-14 補：和最近 clone 的 CCF 差 ≥ 0.20 全部分好、< 0.10 大多分不好，加不加 HP 一樣（§8） | 現行 |
| `haploclone_reconstruction/2026-12-07_float_variants/` | haploclone 三種加速改法（不看順序的 memo key、SIMD libm、改 FFT 設定）各實測一次：單點 `log_p` 差多少、簡單一組實驗的樹分布有沒有變 | 進行中 |
| `haploclone_reconstruction/2026-12-06_jobs_timing/` | haploclone 加速：同一批 80 次 run（11-20 基準輸入），`--jobs` 20／24／27 總時間 3,465／3,382／3,526 秒，差不到 5%；總時間被最慢的 run（36–49 分鐘）拖住。profile：不改結果只能省約 10%，大幅加速都會改變結果 | 完成。12-07 追查：慢由輸入決定；3 節點且直線／分支各半的 run 最慢（820–2,510 秒，直線為主約 700 秒）；快取失效的解釋未驗證 |
| `cooccurrence/2026-11-15_diplosim_c4_center/` | 模擬中心點加入 read 共現（A1 vs A1＋共現 vs 共用比例） | 完成：只多找回 0.20 群（1.95 → 2.15），沒過門檻；兄弟 SNV 對有被共現分開，但每對相近 clone 只有 0–7 對 SNV，其他 SNV 仍受 read 計數天花板限制 |
| `cooccurrence/2026-11-15_diplosim_c4_density/` | 掃 SNV 密度（每 Mb 20／50／100／200），看共現要多少 SNV 對才有改善 | 20／50／100 完成：每 Mb 100 個（每棵樹約 1,600 對）才過門檻（1.95 → 3.00 群，3／20 樹全對）；CCF 差 < 0.1 仍只 0–20%。200 因重複位置失敗 |
| `cooccurrence/2026-11-15_cooccurrence_sim_design/` | 模擬 read 共現的設計建議（4 個 subagent 調查整合） | 第 1、2 步已實作（haploclone `--pair-pool`；diplosim `--read-length`、`--snvs-per-mb`），第 3 步掃描未開始。設計重點：haploclone 現行逐對評分讓 HG008 truncal×L111 偏向同一群（−12.6），共用比例則偏向分開（+7.0），所以先修評分；diplosim 建議只模擬 SNV 對＋ read 長度分布＋ SNV 密度旋鈕 |
| `cooccurrence/2026-11-16_cooccurrence_oracle/` | 加了共現以後的天花板（已知真值 CCF 與樹；每 Mb 5.3／20／50／100 個 SNV） | 完成：密度 5.3（HG008 等級）時上限和只看計數相同（2.40 群），逐個 SNV 分對做不到；但相近的 clone 9 對中 7 對，資料支持「是兩群」（兄弟只要 1 對 SNV）。密度 100 時上限 4.00 群，haploclone 3.00，CCF 差 < 0.1 的群上限 50–71% 對 haploclone 0–20%，差距不是資訊不夠造成的 |
| `haploclone_reconstruction/2026-11-16_haploclone_truth_score/` | 用 haploclone 自己的評分比真值樹和 MAP 樹（A1＋共現＋共用比例；4 組密度 × 20 次） | 完成：80 次中 78 次真值樹分數較低，所以是評分問題，不是搜尋問題。壓低真值的是 prior 的分群項（中位數 −31 到 −213）；read 計數加共現在 11–15／20 次支持真值，但幅度只有幾到幾十。三種 prior（tau、uniform、Pitman–Yor，8 個設定）離線重算：沒有一種同時偏好真值又擋得住假分群（最好 4／20，門檻 15／20）；假分群靠 read 計數能多拿約 60 分，真的相近群只多幾到幾十分（§8）。共現比例綁到 CCF 差的離線重算（§9）：密度 50 以上擋得住假分群，但最好只有 13／20（密度 100），沒過門檻；密度 5.3 是 0／20。下一步（改成群層級評分，或寫成限制）帶週會 |
| `haploclone_reconstruction/2026-11-17_c08_search_vs_score/` | 3 群、60× 的 10 棵樹（c08，加 HP）：重建失敗是資料、評分還是搜尋的問題（只診斷，不改程式） | 完成：三種原因都有。資料分不出來 3 棵（混合模型多分一群只多 0.3–2.7 分）；評分偏好併群 2 棵（資料支持多分一群，prior 扣得更多）；搜尋走不到 3 棵（有比 MAP 高 23–58 分的 3 群樹，取樣器沒走到；第 7 棵要先連續走下坡約 20 步）。修正 11-16「不是搜尋問題」：那次只比真值樹。一條線或分支分數只差 0.7，計數分不出。候選方法（分裂／合併移動、先分群再建樹）帶週會 |
| `haploclone_reconstruction/2026-11-16_hp_gain_by_ccf/` | 加 HP 的好處是不是集中在高 CCF 的群（300 棵新樹、已知 CCF 的天花板；§9 另用 60 棵樹跑 haploclone 確認） | 完成：假說部分成立。增益隨 CCF 變大：CCF < 0.3 是 +1 點，0.3–0.6 是 +10，0.6–0.8 是 +36（差 ≥ 0.2 時 3% → 70%）。但 CCF ≥ 0.8（貼近主幹）幾乎都找不回（0% → 1%），CCF 差 < 0.1 的群只從 8.9% 到 10.5%。haploclone 確認（60 棵樹 × 2 seed，§9）：四條預測都成立。CCF 0.6–0.8 是 0% → 35%（+35，區間 +20 到 +53），差 ≥ 0.2 時 0% → 63%；CCF < 0.3 +3、CCF 差 < 0.1 +2、CCF ≥ 0.8 是 0% → 0% |
| `cooccurrence/2026-11-17_clone3_group_level/` | 3 群、20 棵樹：用群層級標準（群數對、樹拓樸全對）看只看計數和加共現 | 完成：拓樸全對 40 次中，只看計數 14、加共現（每 Mb 5.3 個，HG008 等級）19、加共現（每 Mb 50 個）30。CCF 差 < 0.1 的 6 棵樹：只看計數 0／12，每 Mb 50 個也只有 4／12；和主幹差 ≤ 0.05 的群仍分不開。HG008 等級密度下共現讓 1 棵一條線的樹變成分支。模擬共現偏樂觀 |
| `cooccurrence/2026-11-17_cooccur_igv/` | read 共現：HG008 真實 ONT read 和 diplosim 模擬並排畫 IGV 圖（各一對 SNV） | 完成：上下關係的 pattern 一樣（有 11、有 10、沒有 01）。但模擬沒有 read，只有 4 種 pattern 計數；單點計數和共現分開產生、互相不一致（0.36 群 SNV 13% 對 30%）；只有同 HP read、沒有缺失或錯誤（真實 8% 的 read 在位點上是缺失或別的鹼基）。模擬比真實樂觀 |
| `cooccurrence/2026-11-15_hg008_snv_pairs/` | HG008 ONT read 能跨過多少對 somatic SNV（共現值不值得做） | 完成：有標籤的 SNV 對 1,470 對有 read 跨過（約均勻預期的 2.6 倍）；truncal × L111 同 HP 時只有 L111 alt 3 條、只有 truncal alt 38 條，比例 6.2% 對上單細胞 7%，共現能看出 CCF 只差 0.07 的上下關係 |
| `cooccurrence/2026-11-18_trunk_cooccur_ccf/` | 用共現直接估貼近主幹那群的 CCF：先用錨點 EM 定候選集合，再用「只有主幹 alt」的 read 比例估 | 完成，不通過：共現估對 17%，計數 EM 65%；偏差 −0.084。候選集合混了 CCF 0.6–0.9 的其他群（貢獻 30% 的關鍵 read），把估計拉低。另發現錨點 EM 的固定主幹成分 SNV 數中位數是 0，上一列的「分開 67%」大多是假象 |
| `cooccurrence/2026-12-12_real_ont_pair_coverage/` | 真實 ONT 4 株：多少真值 SNV 有 long read 跨過的配對（≥ 8 read、≤ 30 kb）且合法，依拷貝數拆開 | 完成：H2009 92.8%、H1437 83.4%、HCC1954 43.1%、HCC1937 33.1% 有合法配對；違反樹 < 0.1%；主要看突變密度，不看拷貝數；benchmark 高信心區、chr1–22，不是全基因組 |
| `cooccurrence/2026-11-18_trunk_anchor_em/` | 不給分群：共現錨點（帶別的 SNV alt、自己沒 alt 的 read ⇒ 不是主幹）＋計數 EM（主幹固定 CCF 1，BIC 選群數），貼近主幹的群找不找得回 | 完成：照事先判定通過（分開 67% 對無錨點 35%）。事後檢查：有這種群的樹 83% 多出 0.9–1.0 成分、沒有的樹 5%（無錨點 38%／1%）；但那個成分約 79% 是主幹 SNV，看得出「有這一群和 CCF」，分不出它的 SNV。差 0.05–0.1 那層錨點版較低（43% 對 52%）：多出的成分混了主幹 SNV，CCF 偏高（中位數 +0.046），超出容差；差 < 0.05 那層的 85% 有一部分是同一偏差碰巧落在容差內（§8）。**更正（§9）：固定 CCF 1 的主幹成分幾乎是空的，主幹峰整個移到 0.98–0.999，「分開 67%」大多是假象。** 沒有定序錯誤 |
| `haploclone_reconstruction/2026-11-20_pure_tumor_baseline/` | 單純條件基準（11-18 待辦 2）：3 群、1,000 SNV、60×、purity 1.0，20 棵樹 × base／加 HP × 2 seed；判定只看 clone 數與樹形；附 diplosim、haploclone 步驟說明（§5） | 完成：clone 數一樣（以樹計）base 6／20、加 HP 13／20 棵（配對 7 比 0）；完整重建 7／40 → 18／40 次，幾乎全來自 clone 數，樹形判斷沒比「全猜直線」好。加 HP 多找回的多是 CCF 偏高（0.56–0.95）的子 clone。單一 sample 時分支樹也能排成直線，計數分不出（推論）；加 HP 偏好直線，來源未查 |
| `sim_vs_real/2026-12-12_conipher_vs_diplosim_longread/` | CONIPHER 事後補 long read 層 vs diplosim，對 3 株真實 ONT（每組 36 格統計量，看真實值是否落在模擬 90% 區間） | 完成：補層 1／36（改用較公平的拆法 O2 仍是 1，探索）、diplosim 預設 3、加逼真度旗標 7。diplosim 較好，主要贏在讀數配對；但三組都低，離真實資料仍遠 |
| `sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/` | diplosim 跨癌種逼真度（autoexp 20261210）：樹和 5 個真實資料集（TRACERx、Morita、Miles、PCAWG、TCGA）配對比，bulk 和 6 株 ONT 細胞株比 | 完成：樹的差距大多來自各資料的觀測方式（調參集 0.218 → 約 0.14），生成器替代都較差；bulk 新 opt-in 旗標組合讓保留株主幹 hVAF KS 0.219 → 約 0.06–0.09；攜帶 HP 上 hVAF 0.7–0.9 的 ref 是真的未突變分子（HP1）；逼真雜訊下 haploclone 預先分群把主幹切開，給重建的建議見 README |
| `sim_vs_real/2026-12-10b_noise_ablation/` | autoexp 20261210b：diplosim 雜訊逐項消融對 haploclone 的影響、`--noise-profile ont`、bulk 逼真度續（COLO829、Wakhan CN、增加前突變比例）、單樣本上偵測界與 HP | 完成：ref 讀數（純樣本）與 ρ（不純樣本）造成主幹切開／多切；HP 讓高 CCF 子克隆回收 1→18／60（無雜訊）、逼真雜訊下 8／60；加深要配合 `--precluster-rho`；下一輪改做拷貝數＋純度、雜訊縮成一個參數 |
| `sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/` | 1+1 區 SNV：真實 HG008 ONT 對 diplosim（深度 54、purity 1.0），HP 分配與計數特徵 | 完成：HP1／HP2 各半一致；模擬比真實乾淨（read 全有 HP、深度 VMR 1 對 4.66），HP 資訊是上限 |
| `sim_vs_real/2026-11-19_pure_tumor_vaf/` | 純腫瘤（purity ≈ 1、1+1）VAF 分布：HG008 ONT／PacBio 對 diplosim 200 棵樹 | 完成：真實值都在模擬範圍內，HG008 偏「truncal 多」那端；VAF ≥ 0.9 的少數位點 diplosim 產生不出 |
| `sim_vs_real/2026-11-19_hg008_tree_count_check/` | 把 HG008 參考樹給 diplosim 的計數公式（O6 例外，只檢查計數層、不改模擬器），比 VAF | 完成：計數層大致重現（峰偏左 0.02、寬 15%）；差距主要來自樹生成，不是計數模型 |
| `sim_vs_real/2026-11-23_hg008_params_diplosim/` | HG008 1+1 參數取整輸入 diplosim（4 群、4,000 SNV、truncal 0.98、深度 56、purity 1），200 次，比 bulk 計數和 HG008 嚴格 1+1 組（3,381 個，8 株都 1+1） | 完成：200 次都 4 群；5 項判定 1 項接近（VAF<0.2，唯一和 subclone 有關、檢驗力弱），4 項範圍外：VAF 中位數 0.481 對 0.500、峰寬 0.076 對 0.067、深度 VMR 1.59 對 1.00、KS 0.114 對 0.020。差距都在觀測層（同 11-19），diplosim 比真實乾淨。purity 改 0.96：VAF 中位數對上（剛好在 95 百分位邊界）、KS 0.114→0.055，峰寬與 VMR 不變。樹形：200 次只有 31% 直線；方案 C 10,000 次挑樹：直線＋SNV 遞減 537（5.4%），再加 CCF ±0.10 只有 22（0.22%）。最像的 seed 5825 跑 haploclone：base 2／4 群（clone 2 CCF 0.93 全併進 main），A1 3／4 群（clone 2 分出 40／71），和 HG008 真實的失敗型態相同 |
| `cooccurrence/2026-11-18_trunk_adjacent_cooccur/` | 貼近主幹的群（1 − CCF < 0.1）：已知真值分群時，共現能不能把它和主幹分開（300 棵樹重產共現，每 Mb 5.3 個） | 完成但沒回答問題：48 群中只用計數 73%、加共現 81% 支持兩群，不在事先定的兩條判定內。檢定先給了分群，計數就夠；真正難的是找出哪些 SNV 屬於該群，這個檢定量不到。和主幹的 SNV 對中位數 10 對（小群 2 對） |
| `haploclone_reconstruction/2026-12-22_loss_evidence/` | 把「子群獨自丟失一段染色體」放進聯合分群：30 棵新的相近父子樹（CCF 差 < 0.10），ONT 讀錯＋HG008 校準假 SNV，加 2 群對照 | 完成：丟 30 Mb 時整棵樹對（含 CCF）4 → 33／60（p 6.7e-6），對照多切 13 → 6／60，採用條件全過；丟 10 Mb 0 → 6／30；父群丟失、拷貝數誤差 0.10 沒有明確幫助；沒有丟失的樹 2／30，仍未解決；SNV 分配中位數只對 60% |
| `haploclone_reconstruction/2026-12-22_loss_model_fix/` | 修正 `--joint-loss` 對「拷貝數量錯」的假設，60 棵新樹正式驗證（修正後的假 SNV），加三種 2 群對照 | 完成：採用條件全過，但新版沒有明顯贏過舊版（子群接近主幹 31 對 25／60，p 0.25）。丟失證據本身有用：13 → 31／60（p 0.0013）、主幹以下的相近父子 1 → 13／30（p 0.0005），對照沒有多切更多 |
| `haploclone_reconstruction/2026-12-22_l30_wrong_trees/` | 主幹以下相近父子（子群 LOH 1+1 → 0+1，30 Mb）答錯的 17 棵逐棵找原因，加「拿掉假 SNV」對照 | 完成：看到 ≥ 7 個父群 SNV 時 12/17 對，≤ 5 個只有 1/13。拿掉假 SNV 13 → 19／30、多切 3 → 0，是上限不是可達成績；其餘 11 棵是父群 SNV 太少。不是搜尋問題 |
| `haploclone_reconstruction/2026-12-22_loh_length_clean/` | 沒有雜訊（無假 SNV、無讀錯）時，子群 LOH（1+1 → 0+1）30 和 95 Mb 對相近父子的幫助；30 棵新樹，加 2 群對照 | 完成：沒有 LOH 11／30、30 Mb 27／30（p 3e-5）、95 Mb 28／30；兩種長度沒有差別（p 1.0，接近滿分），對照多切 0／30。有 LOH 卻不用這項證據會變差（3、1／30）。SNV 歸屬沒有解決 |
| `haploclone_reconstruction/2026-12-23_cnloh_clean/` | 沒有雜訊時，子群的 copy-neutral LOH（1+1 → 0+2，30 Mb）對相近父子的幫助；30 棵新樹，加 2 群對照，程式沒改 | 完成：沒有 LOH 8／30，1+1 → 0+2 26／30（p 4e-5），同樹的 1+1 → 0+1 28／30（p 0.5）；對照多切 2／30。子群有 2 份的那條 HP 上，父群 SNV 84% 被放進主幹，群數和樹形不受影響 |
| `haploclone_reconstruction/2026-12-23_sibling_loh_clean/` | 沒有雜訊時，兩個 CCF 相近的兄弟中有一個帶 LOH（30 Mb）的幫助；40 棵新樹，加 2 群對照，程式沒改 | 完成：沒有 LOH 13／40，1+1 → 0+1 33／40（p 2e-6），1+1 → 0+2 29／40（p 4e-4）；對照多切 0、1／40。剩下的錯誤集中在 CCF < 0.2 的兄弟；1+1 → 0+2 留下的 HP 在低 CCF 時會多出小群 |
| `haploclone_reconstruction/2026-12-23_kept_hp_model/` | 子群 1+1 → 0+2 後留下的 HP 有 2 份：haploclone 新模型的驗證（60 棵新樹，無雜訊）；低 CCF 兄弟分不開的診斷 | 完成，採用（預設關，未合併）：那裡的子群 SNV 誤放進主幹 43% → 3%（p 5e-13）；完全答對 44 → 47／60（p 0.45，沒有明顯變多）；對照多切 1、1／60。低 CCF 分不開多半是檢定門檻太高，不是搜尋問題；原因推論，未修 |
| `haploclone_reconstruction/2026-12-23_validation_sets/` | 五組參數（基準、5 個 clone、clone 大小更不平均、purity 0.6、500 個 SNV）各 50 棵新樹的獨立驗證，無雜訊；舊版（HP 分群）、新版（HP＋read pair 聯合分群）、PhyClone 跑同一批資料 | 完成：樹形對 舊版 102 → 新版 **150**／250（51 好 3 差，p 3e-12），clone 數對 129 → 170；單獨看，purity 0.6（14 → 32）和 500 個 SNV（27 → 41）確認有效。PhyClone 官方建議設定 12（多分）、預設 prior 50。5 個 clone 沒有解決（新版 4／50，40 棵分群少切）。這批資料只供驗證，不要拿來調方法 |
| `haploclone_reconstruction/2026-12-24_clone5_undersplit/` | 5 個 clone 為什麼在分群時少分；同一批 100 棵新樹換深度、read 長度、SNV 數，無雜訊 | 完成：少分 70／100，搜尋問題 0、沒有證據 54、證據不夠 16，所以不改程式。整棵樹對 40× 10 → 160× **32**（p 2e-4）、80×＋50 kb＋2000 SNV 41；SNV 加倍沒幫助。CCF 差 < 0.05 到 160× 仍 77% 分不開。真實讀錯下深度是否有用未測 |
| `haploclone_reconstruction/2026-12-22_no_pair_features/` | 父子之間沒有 read pair 時還有什麼特徵可用（樹 28 型，無讀錯，50 個 seed） | 探索完成：子群自己丟失一段時，丟失的 HP 上還看得到父突變就是證明，10 Mb 約 93% 有可用的 SNV（公式）（已放進分群並驗證，見上一列）；HG008 內層支系沒有這種丟失。100 kb read 8 → 27／50，120× 8 → 19／50（只有變長能補出配對） |
| `haploclone_reconstruction/2026-12-22_parent_child_compare/` | 兩棵父子樹 CCF 差相近（0.091、0.080），為什麼一棵分得開、一棵不行：證據拆解、只改一對 SNV 的介入、200 棵重抽 | 完成：差別在「只帶父突變」的 read：0 條 4／84、1 條 8／29、≥ 2 條 87／87 分出 3 群。條數由父、子 SNV 數決定（91／409 對 484／16：78 對 21／100，p 3.6e-16），換 CCF 值沒差（p 0.57）。分出 3 群時 SNV 仍大多沒放對；只在無讀錯下成立 |
| `haploclone_reconstruction/2026-12-22_proof_split/` | CCF 差 < 0.10 的兄弟樹 10 棵、父子樹 10 棵：聯合分群加「估壞位點比例」與「假 SNV 選項」，假 SNV 用 HG008 校準 | 完成：主檢定沒過（5 好 0 壞，p 0.0625）；兄弟 joint 7、只估壞位點 17／30，但壞位點 1.3% 設太高，改成真 1+1 的 0.45% 後是 14 對 17（p 0.25），沒有可採用的改善；父子全部 0／30，無讀錯也只有 2／10（證據只有「有父沒子」的 read）；假 SNV 選項在校準後只丟掉 1% 假 SNV，沒用 |
| `haploclone_reconstruction/2026-12-22_autoexp_retro/` | autoexp 20261221 覆盤：相近 CCF 的 clone 之間，read pair 證據有沒有被用到（只用真值判讀） | 完成：最相近那對有證明的 11／90 次，全是兄弟；11／11 次兩個 clone 的多數 SNV 仍在同一群，因為帶證明的 SNV 被混雜群吸收。更正了該次 LOG 的 A12b |
| `haploclone_reconstruction/2026-12-22_cn_fix/` | 修正拷貝數轉檔＋整段拷貝數，10 棵不挑難度的新樹 × 3 次 read | 完成：整棵樹正確 基線 5、聯合分群 9–11、給真值分群 26／30；轉檔修正讓基線 1 → 5、聯合分群 11 → 11，都未達顯著（10 棵） |
| `haploclone_reconstruction/2026-12-20_purity/` | 聯合分群＋聯合排樹在 purity 0.3–1.0，原 50＋新 50 棵各模擬 1 次（haploclone 加上 purity 支援） | 完成：整棵樹正確 purity 1.0→0.3：84、82、65、70、65、63、52、36／100；主要錯法是三群併成兩群；purity 給真值、總深度固定 40×、無讀錯 |
| `haploclone_reconstruction/2026-12-20_joint_rust/` | 聯合分群、10／01 規則、own-HP 計數移進 haploclone（Rust，branch `joint-precluster-20261220`，預設關閉） | 完成：整棵樹正確和 Python 版相同，規則開 423／500、關 416／500；群數相同 497、494／500；分群單執行緒快 3.3 倍；只接受 1+1、purity 1、無讀錯 |
| `haploclone_reconstruction/2026-12-20_joint_rule/` | 聯合分群加硬規則「出現 10 或 01 就不能同群」，原 50＋新 50 棵重跑 | 完成：整棵樹正確 416 → 423／500（聯合排樹），5 棵變好、0 棵變差，10 號與 31033 新解決；規則看過資料才加，非獨立驗證；只適用無讀錯 |
| `haploclone_reconstruction/2026-12-20_close_ccf/` | CCF 差 < 0.10 的樹為什麼有的分得開、有的不行（原 50＋新 50 棵） | 完成〔探索〕：看兩群的關係，不看差多少：其中一群是主幹 9／10、兄弟 10／10、都不是主幹的父子 2／8；父子要靠只帶祖先突變的 10 read，0 條 0／23、1 條 2／9、≥ 2 條 8／8 分開；無讀錯 |
| `haploclone_reconstruction/2026-12-20_joint_fresh50/` | 新的 50 棵樹（固定參數、方法凍結）驗證聯合分群與聯合排樹 | 完成：整棵樹拓樸全對 HP 分群＋read pair 排樹 28–33、聯合分群 **40–42**、聯合分群＋聯合排樹 **40–46**／50。聯合分群確認較好（23:3，p 0.000088）；聯合排樹看起來較好、沒確認（8:2，p 0.11），進步多半來自降權重；剩 7 棵，類別同原本；無讀錯 |
| `haploclone_reconstruction/2026-12-19_genome_scale/` | 剩下的 11 棵：同樣的樹與密度，範圍 200 Mb → 1 Gb（HG008 1+1 區大小）→ 3 Gb | 進行中：50 棵用上星期做法 32–34 → 37–40（24:6，p 0.0014）；聯合分群 11 棵 34／55 → 49／55（6:0，p 0.031）；1 Gb 下貼近主幹 15／15、兄弟 24／25、CCF 太接近 10／15（11 棵有 10 棵 ≥ 3／5，剩第 24 棵）；無讀錯 |
| `haploclone_reconstruction/2026-12-19_joint_same_reads/` | 固定 50 棵、無讀錯、HP 條數與 read pair 來自同一批 read（模擬 5 次）：只用 HP、HP＋配對規則、HP＋read pair 聯合模型的群數；群數與整棵樹拓樸 | 完成：整棵樹拓樸全對 HP 分群 27–30、聯合分群 **36–39**／50（同一個 read pair 排樹；20:2，p 0.00012）；群數對 38–41、42–48、**44–48**／50；5 次都對的樹 29、34、42；聯合模型對只用 HP 18:0（p 7.6e-6），對規則 9:4（未分勝負）；只用 HP 分不開的 9 棵救回 6（剩 10、24、28） |
| `haploclone_reconstruction/2026-12-17_bayes_k/` | 群數怎麼選（3 clone、40×、purity 1、無雜訊，同 50 棵）：貝氏動態門檻、alt ≥ 2 過濾、截斷似然、配對不一致規則、小 clone 檢定、真值參數上限 | 完成：群數對 截斷在 2 為 42／50；＋配對不一致規則 46（4:0），另外 50 棵新樹 36 → 43（7:0，p 0.016）。貝氏門檻多切 22 棵、小 clone 檢定 0 棵救回，都不採用。剩下的多是 CCF 太接近，VAF 分不開。只在無讀錯下成立。12-18 補建樹：100 棵群數＋拓樸全對 58（不用配對 46）；19 棵群數對但兄弟被排成父子 |
| `haploclone_reconstruction/2026-12-15_pairs_only/` | HP 分群固定後，樹形只靠讀數配對；另有配對參與分群、密集設定、PyClone-VI 對照、放寬群數檢定 | 完成：同一分群下，純 read pair 26／50 全對，純 HP 18（9:1，p 0.021）。5 SNV/Mb、20 kb 下配對參與分群沒幫助；100 kb、25 SNV/Mb 時 30 → 36（8:2，p 0.11）。放寬 α 只多切 |
| `haploclone_reconstruction/2026-12-15_ccf_gap_limit/` | 兩個 clone 的 CCF 差多少會被 HP 預先分群合併（每格 20 個 seed） | 完成：兩群各 250 個 SNV 時，差 ≤ 0.12 多數合併（15–20／20）、≥ 0.20 幾乎都分開；小 clone（25 個 SNV）差 0.30 才大多分開 |
| `haploclone_reconstruction/2026-12-12e_pair_split/` | 群內有不一致 read 就把整群依 VAF 拆開（原型） | 完成，不採用：全對 28 → 21（0:7，p 0.016）；觸發的證據多來自分錯群的 SNV。12-17 的規則先排除這種 SNV，且只改群數 |
| `haploclone_reconstruction/2026-12-11_cn_purity_longread/` | autoexp 20261211：拷貝數（無／增加流失／LOH／全基因組加倍）× 純度 0.3–0.9 下，HP 分相＋分相拷貝數 vs 只用總讀數（PyClone-VI）；同演算法對照、ρ 0.01、不完美定相 | 完成：1+1、增加流失、LOH 下 HP 多分對 8–30% 的樹（同演算法對照仍 +8–17%，子克隆純找到 18–26 vs 0–2 棵）；50% 讀數隨機未分相時優勢消失（成片段未分相大致保留；輸入端二項分配救回約一半）；全基因組加倍時所有做法都失敗（HP 預先分群全 1 群）；共現只多對 2–4 組群對 |
| `haploclone_reconstruction/2026-12-11b_subclonal_cn_design_cooc/` | autoexp 20261211b：subclone 拷貝數（隨機＋設計樹 `--design`）、HP 值多少深度、拷貝數表示（ceil vs 片段狀態）、主幹加倍 40–200×、同讀數共現分群、真實 ONT 共現 | 完成：subclone 增加流失／LOH 下 HP 仍有用（嚴格一對一 14 vs 1、9 vs 0／160）；HP ≈ 多 25–50% 深度（100× 總讀數勝 40× HP）；片段狀態讓 subclone LOH 時 HP 有用，但不勝 haploclone 預設；主幹加倍到 200× 總讀數仍 1／180，改用 subclone 多重性限 1＋等位上限後 200× 一對一 44–47／60（有無 HP 皆可）；共現分群在嚴格標準下沒有可靠增益（只減少主幹切開）；HCC1937 CRAM 36.6% 重複讀數 |
| `haploclone_reconstruction/2026-12-12g_1plus1_failures/` | autoexp 20261212b：1+1 固定參數下重建失敗的樹（責任拆分、小 clone 可辨識性、讀長／密度、配對指派與拆群、從頭重做的推論、5 clone） | 完成：分群錯 13＋排樹錯 12／50；真實密度從頭重做 94 vs 85／150（p 0.049，脆弱）；高密度 M4／M9 勝 haploclone（混合 K 群數對 47 → 66／120）；5 clone VAF 上限 3／50；真實密度三分之一樹形原理上分不出 |
| `../autoexp/20261213/` | autoexp 20261213：1+1 只有 SNV 加入真實假 SNV（HG008 校準），HP 過濾 vs read 層過濾 | 完成：假 SNV 讓全對 18 → 7／120；HP 過濾真實只濾 5%，保留組 8 vs 8／240；read 末端過濾套回模擬保留組 8 → 17／240（p 0.023）；假 SNV 多為成簇旁系同源錯比 |
| `haploclone_reconstruction/2026-12-12_longread_features_vs_depth/` | autoexp 20261211c：long read 哪些特徵勝過加深（分相拷貝數準確度、同讀數配對、拷貝移除祖先約束、SV、甲基化；CASTLE 與 HG008 真實資料） | 完成：配對讓群已知時的樹形約翻倍（26 → 48／80），300× 不行；CCF 相同的兄弟 1000× 分不開、配對 100× 可偵測；拷貝數準確度不是優勢；端到端可辨識計分 14–16 → 24–30／80，但與「盡量分岔」規則打平；分群是資訊極限 |
| `haploclone_reconstruction/2026-12-12f_feature_eval_cn/` | 特徵檢查 3：拷貝數區域（主幹 gain 50%、loss 30%）重測 HP 與讀數配對，同 50 棵樹 | 完成：整棵樹全對 不給 HP 5、給 HP 14（p 0.035）、＋配對 24（p 0.002）／50；HP 效果比 1+1（4→19）小，掉分來自 gain 片段的份數換算；配對仍有用；加 `--precluster-segstate`：分群一對一 27 → 34（p 0.039），整棵樹全對 14 → 21、＋配對 24 → 29（回到 1+1 水準） |
| `haploclone_reconstruction/2026-12-12d_feature_eval_pairs/` | 特徵檢查 2：讀數配對（同 50 棵、同固定參數，加 20 kb read、每 Mb 5 個 SNV） | 完成：整棵樹全對 給 HP 19 → 加配對 28／50（9:0，p 0.004），分支樹 3 → 10／25 → 配對留下；只改樹形不改分群（親子 CCF 太接近 0／4） |
| `haploclone_reconstruction/2026-12-12c_feature_eval_hp/` | 特徵檢查 1：HP 分相對 haploclone 重建有沒有用（diplosim 固定參數 3 clone、1000 SNV、40×、purity 1、無雜訊；平衡版直線 25＋分支 25，CCF 不設限） | 完成：整棵樹全對 不給 HP 4／50、給 HP 19／50（p 0.0015）→ HP 留下；直線 1→16／25，分支 3→3／25（分群救回但樹形仍錯），下一步看讀數配對 |
| `haploclone_reconstruction/2026-12-12b_clustering_information/` | autoexp 20261212：單一 bulk 樣本分群還能改善多少（指派／選群數、signature、HG008 讀數甲基化、拷貝數片段比例錨定） | 完成：VAF 資訊極限；signature 0；讀數甲基化是真實支系標記但分群增益不顯著；φ 錨定在 φ 精確時 56 vs 43／160，誤差 0.03 就反轉 |
| `haploclone_reconstruction/2026-11-18_group_level_by_gap/` | 群層級評分依 CCF 差拆開：CCF 相近的群到底有沒有分開（既有輸出重評，60× 共 70 棵樹） | 完成：60× CCF 差 < 0.1 的相近對，haploclone 分開 0／89（加不加 HP 都是 0）；天花板已知群數 38–42%、BIC 選群數 6–8%。群層級評分沒有改變結論，主要卡在看不出有幾群；400× 時天花板 82–91%、haploclone 約 9% |
| `haploclone_reconstruction/2026-11-15_close_ccf_oracle/` | CCF 相近的群：只看 read 計數，已知真值 CCF 時最多能找回幾群（天花板），和 haploclone 比 | 完成：60× 時 CCF 差 < 0.1 的群，天花板也只找回 0–10%，是資料極限；haploclone 加 HP 比天花板少 0.1–0.65 群（中心 0.45），方法空間主要在差 ≥ 0.1 的群。群層級評分（§6）：60× 加 HP，haploclone 2.80、已知群數的天花板 3.50、BIC 選群數的天花板 3.30（群數 0／10 選對）；400× 已知群數 4.90／5 |
| `haploclone_reconstruction/2026-11-14_diplosim_haploclone_ofat/` | 一次改一個參數（depth、purity、clone 數、SNV 數，11 組 × 10 棵樹），看 HP 在哪些條件下改善重建 | c01–c10 已整理：加 HP 的增益隨深度下降而變大（30× +0.90 群，過門檻；400× +0.05）；purity 0.3 無差、0.7 過門檻；clone 數各組 +0.3–0.5 未過。60× 時不論加不加 HP 只找回 5 群中約 2 群。c11（5,000 SNV）+0.85 群，過門檻，但樹和中心點不同。群找不找得回主要看和最近一群的 CCF 差（§5.1） |

## 真實資料驗證：HG008 bulk → haploclone（11-11 主軸第 4 項）

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `hg008_tree/2026-11-13_hg008_bulk_rebuild/` | 規劃（流程圖；D1–D4 由使用者 11-13 直接決定）。NIST 名單在參考樹分支上只有 139 個 SNV，幾乎全在最上層（111／119 細胞）那一支，48、16 顆兩層是 0；全基因組 43% 是 1+1。ClairS 從 read call：NIST recall 90.6%，深層兩層只抓到 6/14、3/68；原始 read 數 alt 顯示兩層 SNV 都在 bulk 裡（合併 VAF 0.14、0.057，背景 0.001），漏抓是偵測極限。haploclone 重建（ClairS PASS、1+1、ONT，使用者 11-13 定 D1–D4）：4 次都找回 truncal 群（CCF 0.96）和約 0.45 的次群（48 層 SNV 落在這裡）；111 層沒和 truncal 分開；A1 多分一群但兩個 seed 樹形不同。PacBio 重跑（11-14）：樹變成穩定的鏈 1.00→0.56→0.30（A1 多一個 0.90 群，收了 111 層約 35%），但 48 層 CCF 0.24–0.30 沒對上 0.40 | 第一輪完成 |
| `cooccurrence/2026-11-15_hg008_c4_rebuild/` | HG008 ONT 的 A1 加上同一條 read 的共現（C4），看 L111 能不能和 truncal 分開 | 暫停：使用者 11-15 同意停掉，先做 diplosim 的共現模擬；沒有結果。重跑前要先寫下過濾密集區的規則（§4） |
| `hg008_tree/2026-11-22_hg008_sc_independent_tree/` | 只用 119 顆單細胞建樹（不用 clone 資料）：細胞自己 call 的位置 → 去 gnomAD → normal PacBio BAM 過濾，留 124,762 個；Jaccard + UPGMA + bootstrap | 第一輪失敗：支持度 ≥ 0.9 的只有 117 顆一大群和 3–8 顆的小群，111／48／16 三層沒有出現；雜訊位置（3–9 顆細胞）遠多於分枝 SNV。事後只用 10–110 顆位置，3E4 側 7 顆、EF 約 28／32 顆分得出，CD 和 GAB 混在一起。方案 A 小檢查（11-22，規則事先寫）：陽性對照通過（48 層 Jaccard 1.00、16 層 0.94），陰性對照沒過（打亂後仍有約 6,700 個高頻位置聚成一群），這一版不通過。第二版（加「重疊比隨機多」條件）：陰性 0／3 群、陽性 48 層 0.88、16 層 1.00，兩項通過；排成樹（§11–12）：194 枝只收 8 枝；E F 群自成一枝、H 8 顆同枝，但 C D 16 顆和 48 層因和來源不明的大枝衝突沒收進樹，排樹規則有問題，不能當成兩棵樹不同的證據。§13：74 顆那枝是 chr2 後段＋chr10 丟失的標記（407 個 truncal SNV，約 45 顆細胞沒有），不是分枝；47 顆那枝是丟失的那群細胞，有 94 個 bulk 看得到、8 株沒有的突變。§14–15 排樹規則第二版（事後訂）：找回 111 層和 C D 16 顆，但 E F 被 82 顆的拷貝數相關枝擠掉、H 被「兩條染色體 ≥ 80%」規則誤排除 |
| `hg008_tree/2026-11-26_hg008_full_tree_composition/` | 完整 8 株樹、全基因組、不限 1+1 的 SNV 組成（12,580 個，QUAL ≥ 20） | truncal 占全部 SNV 61.9%（exact）–66.0%（dollo），只算主線 4 層 93.5%；11-23 的 97.7% 另限 1+1 與 bulk。private 3,593、側枝 108–120 | 現行 |
| `hg008_tree/2026-11-26_hg008_signature_batch/` | 8 株 SNV 的 mutational signature、挑株批次與樹、bulk 不限 1+1 的 truncal 比例 | truncal 有 platinum signature（SBS31 0.20、SBS35 0.15），private 沒有 → 共同祖先在化療後，化療後有單細胞瓶頸；樹不照第 14／19 代批次；private 數和挑株後代數無關（ρ −0.34）；NIST bulk truncal 87–90%（benchmark 只收 clonal） | 現行 |

## diplosim 驗證：HCC1395 purity holdout（10-31 至 11-03）

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-03_diplosim_mask_ig_loci` | 低 purity 的 LOH 比例對不上，不是 diplosim 的問題：normal（B 細胞株）在抗體基因區少一條 allele；真實端排除 3 區後對上 | 現行 |
| `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-03_diplosim_vmr_t50_repeats` | t50 的 depth VMR 只高出模擬區間 0.07，原因是 reference 重複序列 | 現行 |
| `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_diplosim_purity_summary` | 六步後 13 項通過數從 8/6/5/3/1 升到 12/13/12/11/8（t50→t10）；低 purity 的差距多來自量測端 | 現行（總結） |
| `hcc1395/2026-10-31_hcc1395_purity_holdout/2026-11-01_clairs_detection_curve` | ClairS 偵測曲線和 purity 有關，一條共用曲線不夠；曲線檔是 `tools/clairs_detection_curve_hcc1395.tsv` | 現行（偵測曲線的來源） |
| `hcc1395/real_tables` | HCC1395 t50 逐 SNV 的 HP 計數與 ClairS 高信心位點（真實資料表） | 現行（資料） |
| `hcc1395/2026-10-31_hcc1395_ppc_tuning/2026-10-31_ppc_distance_score` | PPC 改用距離評分；CN 相關 6 項 `--prop-pos-lost` 0.45 與 0.5 最接近 | 現行（評分方法） |

## diplosim 調參：只用 t50_n00（10-31）

結論都已寫進 `../diplosim/DECISIONS.md` 2026-10-31 列；逐參數的調參實驗已在 2026-12-14 刪除（見「已刪除的實驗」）。HCC1395 t50 真實資料表移到 `hcc1395/real_tables/`。

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `hcc1395/2026-10-31_hcc1395_ppc_tuning/2026-10-31_cn_state_ascat_vs_diplosim` | diplosim 只產生 5 種 CN 狀態，對不上 ASCAT（例如 (3,0)），促成「第二次 truncal CNA」 | 現行（證據） |

## 真實資料量測

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/` | PRCGAP 公開結果 8 株：兩條拷貝數相同的 229 個 20 Mb 區段只有 7 個校正後顯著，沒有明顯全面偏向，但差異比純隨機大；逐染色體受拷貝數影響；過濾在 HG008 對 GIAB 吻合 99.9%；不知親源 | 現行 |
| `hp_snv_ratio/2026-11-10_prcgap_snv_vs_hap_depth/` | PRCGAP 8 株：同一 20 Mb 區段，depth 高的 haplotype SNV 較多，但主要來自一條幾乎消失（LOH 類）的區段；兩條 depth 差 2 倍內時，斜率 0.04–0.31（HCC1954 0.71），遠低於「成正比」的 1；拷貝數和偵測力沒有分開 | 現行 |
| `hp_snv_ratio/2026-11-10_colo829_hp_depth_snv/` | COLO829 T2T：VCF 的 DP 是單條 HP 的深度（約 60×／份）。SNV 總數偏向深度高的 HP 只因 LOH；留著的拷貝上每 Mb 密度不隨深度增加（CN1 8.9、CN2 9.1、CN4 9.9），同源對的密度占比接近 50%。推論多數 SNV 在拷貝數變化前 | 現行（使用者指定的單一問題） |
| `hp_snv_ratio/2026-11-07_snv_hp_independence/` | COLO829、HG008：1 kb 以上相鄰 SNV 沒有否定 HP 獨立；1 kb 內局部偏向同一條 HP（配對約占 2.5–4.5%）。COLO829 未通過事先定的對照，事後診斷見報告 | 現行 |
| `hp_snv_ratio/2026-11-07_hg008_giab_hap_concordance/` | HG008：PRCGAP 和 GIAB 的單倍型對調後 97.41% 一致（6,139／6,302），14／23 條染色體編號相反；兩份組裝互相吻合，不是絕對真值，也沒有親源 | 現行 |
| `sim_vs_real/2026-11-21_hcc1395_vs_diplosim_1p1/` | HCC1395 ONT 純腫瘤 1+1 區 1,094 SNV 對 diplosim 固定參數 20 棵（深度從 60× 改成 40× 對齊真實，另附 60× 20 棵對照）：VAF 位置、HP 上 VAF、alt 在單一 HP 都在或接近模擬範圍；深度 VMR 5.7 對 1.0、HP 深度比例散布 2 倍、VAF Q3 > 0.5，真實較散。不能證明樹（N3）。追加 haploclone：去掉 104 個 alt=0 SNV 後，base 5 個 seed 都是「主幹 → CCF 0.6 → CCF 0.1」鏈狀 3 群，但 CCF 0.1 群一半只有 1 條 alt read；A1 分群較穩（ARI 0.95 對 0.66）、樹形較不穩；155 個 SNV 在所在 HP 上 VAF 1.0 但該 HP 只佔三分之一深度，base 判 subclone、A1 判主幹 | 現行 |
| `hg008_hap_inheritance/2026-11-23_hg008_1p1_hap_inheritance/` | HG008 copy number 1+1 區、逐個 SNV 定 HP：main clone SNV 在 8 株 clone 同一條 HP 98.0%（2,433／2,482；隨機 6.2%），8 株都定出的 1,486／1,497 全同；分支 SNV 99.3%（150／151）。119 顆單細胞每顆都查到 71%–94% 的 main clone SNV（繼承），但單細胞 VCF 未定相，看不到 HP。37% 的 main clone SNV 定不出 HP | 現行 |
| `hg008_hap_inheritance/2026-11-25_hp_label_origin/` | 11-25 週會 Q1：97.7% HP 一致率從哪來。NIST 用 HiPhase 各株單獨分相（不是 LongPhase）；程式先用區塊內其他 main clone SNV 的 GIAB 標籤把每株每區塊轉成組裝的 hap1／hap2 再比。直接比原始 GT 只有 55.3%，轉座標後 97.7%（隨機 6.6%）；hap1／hap2 是組裝編號，不是親源 | 現行 |
| `hg008_hap_inheritance/2026-11-24_hg008_genome_hap_inheritance/` | 同 11-23 的方法改成全基因組（不限 1+1 區）：main clone SNV 在 8 株同一條 HP 97.7%（3,158／3,232；隨機 6.6%），8 株都定出的 1,834／1,849 全同；分支 98.6%（210／213）。59% 的 main clone SNV 定不出 HP（多於 1+1 區的 37%）。投影片 tree_recon_basics 第 16 頁用這組數字 | 現行 |
| `sim_vs_real/2026-11-24_diplosim_hg008_like/` | diplosim 照 HG008 設定（4 群、3,988 SNV、main clone 96.4%、40×、purity 1）跑 20 seed：7 棵直線，最像的 seed 15 CCF 1.0／0.96／0.50／0.17（HG008 1.0／0.93／0.40／0.13）；subclone SNV 數 8／39／96（HG008 136／5／2）。只跑 20 seed，結論說過頭 | 被 `sim_vs_real/2026-11-23_hg008_params_diplosim/` 方案 C 取代 |
| `sim_vs_real/2026-12-22_subclonal_loss_frequency/` | 真實腫瘤的子群多常自己丟掉一大段染色體（PCAWG 兩狀態拷貝數、TRACERx 樹＋區域；〔再分析〕，short read） | 現行：≥ 30 Mb 在 PCAWG 838/1816（46%，嚴格 22–28%）、TRACERx 204/508 條父子邊（40%，對照 11%）；接近主幹（丟失比例 0.85–0.95）只有 3%；癌別差很多。12-23 補：TRACERx 1+1 → 0+1 和 1+1 → 0+2 各 8%（對照各 3%），PCAWG 數不出後者 |
| `sim_vs_real/2026-11-27_pcawg_truncal_by_histology/` | PCAWG 38 癌別的 truncal（clonal）SNV 比例範圍（open 表，nrpcc ≥ 10，1,901 樣本；short read，只當參數來源） | 現行：全部中位數 0.689、P10–P90 0.37–0.90（和 TRACERx 幾乎同）；癌別中位數 0.43（PiloAstro）到 0.94（Melanoma）；比例 = 1 在不限 nrpcc 時 23%、nrpcc ≥ 10 時 5%，偵測力低看起來較 clonal |
| `sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/` | PCAWG：clonal SNV 比例 vs 偵測到的 subclone 數，控制 nrpcc、突變量、癌別（〔再分析〕，short read） | 現行：0→1→2→3+ 個 subclone 中位數 1.00→0.75→0.53→0.36；nrpcc 分層、突變量分層內都在；21 癌別 ρ 全負（19 個 p<0.05）；clonal 絕對數也變少（3,609→2,004）；成因分不出生物、重建解析度或遮蔽 |
| `sim_vs_real/2026-11-28_tracerx_truncal_vs_subclones/` | TRACERx421（多區域 WES，401 腫瘤）：truncal 比例 vs subclone 數、樹形、clonal driver（〔再分析〕） | 現行：ρ −0.57；控制區域數、purity、TMB 後偏 ρ −0.68；clonal 絕對數不變（+0.13），主要是算術效應；控制 clone 數後 branching_index 無關（0.06）；clonal driver 和比例偏 +0.44 |
| `sim_vs_real/2026-11-28_tcga_raynaud_truncal_vs_subclones/` | TCGA（Raynaud 2018 S1，5,056 樣本，單樣本 WES）：同樣統計 | 現行：ρ −0.57；控制深度、突變量、purity 後 −0.58；29 癌別全負；clonal 絕對數也變少；低 purity 效應較強；樹形無關 |
| `sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones/` | Liu 2020（293 前列腺癌 × 20 pipeline）：同一腫瘤只換方法 | 現行：同腫瘤內 ρ −0.80（277/277 為負），去掉 1-clone 仍 −0.52（事後檢查）；重建方法本身足以產生整個模式 |
| `sim_vs_real/2026-12-06_liu2020_pipeline_effect/` | Liu 2020：同一腫瘤換 pipeline，subclone 數與 truncal 比例變多少、哪一步影響最大 | 現行：subclone 範圍中位數 3、truncal 範圍 0.89；SNV caller 影響最大（MuTect vs SomaticSniper：subclone +1、truncal −0.44）；pipeline 解釋的變異大於腫瘤本身 |
| `sim_vs_real/2026-12-06_five_datasets_method_check/` | 其他五組（PCAWG、TCGA、TRACERx、Miles、Morita）：subclone 數估法、去掉定義效應、換方法／取樣 | 現行：PCAWG、TCGA、TRACERx 去掉 0 個 subclone 後仍負相關（ρ −0.47 到 −0.56）；Morita 消失（定義造成）；PCAWG CliPP 與 consensus 68% 同 subclone 數；TRACERx 抽 2 區少 4 個 subclone 但相關不變 |
| `sim_vs_real/2026-12-07_a1_cn_hp_layer/` | A1：diplosim vs CONIPHER，三株細胞共用一套 CN 參數，比總 VAF 與 HP 層（hVAF、HP 深度占比） | 現行：總 VAF 新舊重疊；HP 層只有 diplosim 有，和 HCC1395 接近、和 HG008／COLO829 差在 hVAF＝1 的比例（主因推論為主幹比例，不是 CN） |
| `sim_vs_real/2026-12-07_vaf_reachability/` | 可達性：diplosim 用各細胞株自己的參數，總 VAF 直方圖能不能像真實（中位數差 ≤ 0.05、KS ≤ 0.10） | 現行：兩株都未達標；HG008 KS 0.238 → 0.105（差 0.005），HCC1395 0.133 → 0.155 反而變差；共同差距在低 VAF subclone 與 0.9 附近（purity）；第二步放開樹、主幹比例、purity 擬合後兩株合併 KS 0.055、0.025 都達標（只證明做得出，不證明逼真） |
| `sim_vs_real/2026-11-28_miles2020_sc_truncal_vs_clones/` | Miles 2020 Tapestri（111 樣本，骨髓腫瘤，driver panel）：單細胞 clone 數 vs truncal 比例（〔再分析〕） | 現行：ρ −0.45；控制突變數、細胞數後偏 −0.29；truncal 絕對數也變少（可能是多起源 clone 或 dropout 假 clone） |
| `sim_vs_real/2026-11-28_morita2020_sc_truncal_vs_clones/` | Morita 2020 Tapestri AML（123 位）：單細胞樹＋bulk VAF 對照 | 現行：bulk truncal 比例 vs 單細胞葉節點數 ρ −0.56（81 位），控制突變數後 −0.51；相關不只是 bulk 分群造成 |
| `sim_vs_real/2026-11-30_truncal_vs_treeshape/` | TRACERx421＋TCGA Raynaud：同癌別、同 truncal 區間內，樹形類別（linear／mixed／star，依 Tree score）分布；固定 clone 數後比較類別間 truncal | 現行：同區間內多種樹形都出現，直線少（N≥3 約 3–6%）；固定 N 後只有弱相關，TCGA 分支樹 truncal 略高（+0.105，p 0.0005），TRACERx 無一致方向；N=3 直線 TCGA 11%、TRACERx 28% vs diplosim 66% |
| `sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape/` | Morita 2020 AML 單細胞 SCITE 樹：樹形類別 vs 獨立 bulk truncal（第 9 頁同一套統計） | 現行：N = 3 直線 18／19；truncal 高 → 直線多（−0.335，p = 0.001），但 sibling VAF 上限造成部分循環 |
| `sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/` | 單細胞 colony 樹（Williams 2022 MPN 12 位、Kamizela 2025 CML 8 位）：trunk 比例 vs 樹形（subagent 線 B 算） | 現行：MPN trunk 約 0.1 的病人可星狀爆發或慢擴張長分支（ρ 0.28，n=11）；CML 樹形相同、比例 0.71–0.88；n 小，不推論 |
| `sim_vs_real/2026-11-27_truncal_sweep_topology/` | 只調 truncal 比例 U(0.37, 0.90)，其他固定（3 clone、1,000 SNV、40×、purity 1），10,000 次，看真值樹拓樸 | 現行：拓樸和比例無關（直線 66.2%、各區間 64–67%），CCF 也不變；只有每個 subclone 的 SNV 數從 285 降到 72（程式先產生樹再切 SNV） |
| `hg008_hap_inheritance/2026-11-20_hg008_phase_inheritance/` | HG008 8 株 clone：3,893 對主幹 SNV 中 95.4% 在每一株都是同一種關係（同條或不同條；隨機約 5.7%），兩兩比較 98.8%–99.4%；不一致的集中在遠距離與 LOH 區，像定相誤差。支持「後代繼承 SNV 與它所在的那條染色體」；只有相對關係，不是病人腫瘤 | 現行 |
| `hg008_tree/2026-11-07_hg008_tree_rebuild/` | 8 株重建出二元樹，和 `diplosim` 的樹形不矛盾；主架構有單細胞支持，末端未驗證；拷貝數有不符合樹的區段 | 現行 |
| `hg008_tree/2026-11-07_hg008_sc_check/` | 119 顆單細胞支持 3 層巢狀分枝（111、48、16 顆），事先定的巢狀檢查無違反；{2D6, 2E6} 部分支持，{SC24, SC9} 和多數 private 枝未驗證；少數細胞訊號混合 | 現行 |
| `hp_snv_ratio/2026-11-06_hg008_hap_snv_ratio/` | HG008 long read 組裝的 truncal SNV：原始 hap1:hap2 44:56，有 LOH 的影響；體染色體留著的片段 2.31 比 2.39 個／Mb（比值 0.97，CI 0.93–1.01）；chrX 比值 0.66（inactive X）、chr5 比值 1.32；不知親源，只有一個細胞株 | 現行 |
| `hp_snv_ratio/2026-11-06_colo829_loss_events/` | 用 ONT 深度、雜合位點和同 read 定相驗證：61:39 主要來自 LOH（約 765 Mb 只剩一條，多為多份）；2:1 區分早晚後，1 份那條仍比對稱預測少約 10%（原因未定，不等於爸媽偏向）；三批 COLO829 的 chr1p 拷貝數不同。含 `HANDOFF.md` | 已結案（2026-11-06，不再追查） |
| `hp_snv_ratio/2026-11-06_colo829_hap_snv_ratio/` | COLO829 long read 的 hap1:hap2 原始 61:39，主要因一條流失；扣掉無突變片段、只算體染色體後 9.24 比 9.31 個／Mb（比值 0.993；11-12 更正，原 9.34／9.31 含性染色體），不知親源，只有一個細胞株 | 現行 |
| `hcc1395/2026-10-30_ascat_hcc1395_5khz` | HCC1395 ONT 5kHz 的 ASCAT：purity 0.97、ploidy 3.06；diplosim 的驗證目標，不當輸入 | 現行 |
| `hcc1395/2026-10-25_seqc2_hcc1395_measured_purity` | `tX_nY` 是 tumor DNA 比例；實測細胞 purity 較低（例：t20 0.32） | 現行（`docs/tumor_sample.md` 引用） |
| `hp_snv_ratio/2026-10-25_hcc1395_hp_split` | 92.2% 的 somatic SNV 的 alt read 集中在同一條 HP | 現行 |
| `hg008_tree/2026-10-25_hg008_truth_tree_plausibility` | HG008 有 haplotype-specific gain 與 CN timing 的真實實例 | 現行（證據） |

## 樹重建方法（PhyClone／haploclone 的依據）

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `haploclone_reconstruction/2026-10-25_hp_a1a2_vs_base` | A2（loss-aware emission）解決突變遺失 P3 | 現行（A1／A2 依據） |
| `haploclone_reconstruction/2026-10-27_v4_evaluator` | 評估程式重現論文 2,832 列中的 2,830 列 | 現行（haploclone V4） |

## 模擬器選擇

| 目錄 | 結論 | 狀態 |
|---|---|---|
| `simulator_choice/2026-10-22_pairtree_conipher_sim_rerun` | CONIPHER 的生成程式可逐 byte 重現 benchmark；Pairtree 沒存 seed | 現行（diplosim 以 CONIPHER 為起點的依據） |

## 已刪除的實驗

2026-12-14 刪除了舊模擬器時期已整理、被取代、只剩原始輸出或依賴已刪的 37 個實驗目錄：HCC1395 purity holdout 的 9 個逐步實驗（總結 `2026-11-01_diplosim_purity_summary` 保留）、HCC1395 PPC 調參的 25 個逐參數實驗（採用的參數在 `../diplosim/DECISIONS.md`）、`2026-10-26_c4_pair_score/` 整個資料夾。另外刪除 `2026-10-24_hp_truth_tree_phyclone`（舊 PhyClone 多樣本基線，已被 haploclone 單樣本結果取代）與 `2026-10-25_typical_truth_tree`（舊模擬器的典型樹參數）。可用 `git show 6e812a7b:lab_report/<目錄>/README.md` 取回。

2026-11-04 刪除了已排除路線（PCDH、FS-CRP 重跑、TRACERx／PCAWG 統計等）和舊模擬器的實驗。有進 git 的可用 `git show db9fa20:lab_report/<目錄>/README.md` 取回（2026-10-25 的 c4、random_tree 系列），其餘沒進 git，無法取回。

## HG008 定序資料性質

| 實驗 | 一句結論 | 狀態 |
|---|---|---|
| `hg008_data/2026-12-03_ont_vs_ul_read_length/` | ONT ultra-long 的 read 約長 3 倍（全基因體 N50 35.5 vs 118.7 kb）；同一段 400 kb 的真實 reads 給簡報畫 IGV 堆疊 | 現行 |
| `hg008_tree/2026-12-03_clone_tree_in_p23_bulk/` | 8 株樹在 Liss p23 bulk：main、A、D、E 有訊號且逐層下降；C、F、private 測不到（不存在或太少）；B 證據太少 | 現行 |
| `hg008_tree/2026-12-03_phyclone_input/` | PhyClone 單一 bulk 輸入檔（PacBio DeepSomatic-TO 11,532、ONT ClairS-TO 8,795 個 SNV），還沒跑；SNV 來源、CN 空白區待週會決定 | 現行 |
| `hg008_tree/2026-12-22_hg008_loss_signal/` | HG008 bulk：丟失的 HP 上看得到祖先突變嗎。chr7 62.9–74.2 Mb（7 株丟 hap2，3E4 沒丟）：約 5% 細胞仍有 hap2，主幹突變在 hap2 read 上 48/60（PacBio）；丟失細胞 0.945，對 A 支系 CCF 0.951 | 看得到訊號；三個判準中 S2 差一個位點（9 個，門檻 10）沒完全通過。bulk caller 只找到 27 個位點中的 7 個；沒有跑 haploclone |
| `hg008_tree/2026-12-22_hg008_bulk_loss_run/` | HG008 bulk 小規模（每組約 800–1000 SNV，3 組）跑 haploclone，開／不開 `--joint-loss`，看主幹和 A 支系（CCF 0.95）能否分開 | 沒有改善：36 次都沒達到判準。PacBio 116× 不靠丟失就找到 CCF 0.92–0.93 的群，但只裝到約四成 A 的 SNV；40× 和 ONT 沒有。父群是主幹時，丟失證據最多加 LR 約 10，和看到幾個突變無關（方法缺口） |

## autoexp 自主實驗

全部 16 次（20261208–20261221）的題目、一句結論、報告、branch 與 main_work 外資料夾的位置，見 [`autoexp/README.md`](autoexp/README.md)。
