# autoexp 自主實驗總索引

每次 autoexp 的**紀錄**、**程式碼 branch**、**main_work 外的資料夾**都從這裡找。結論以各次 `REVIEW.md` 為準，依研究問題的整理在 [`research/findings.md`](../../research/findings.md)。

建立於 2026-12-17。main_work 外的 autoexp 資料已在 2026-12-17 全部刪除（使用者要求；摘要與分數都在 `autoexp/<日期>/`），下表保留原本的路徑、大小與內容，方便對照 LOG。

## 怎麼找

| 要找 | 位置 |
|---|---|
| 結論、採用／不採用、待決定的事 | `autoexp/<日期>/REVIEW.md`（白話現況看 `STATUS.md`） |
| 每個嘗試的假設、結果、**重跑指令** | `autoexp/<日期>/LOG.md`（搜尋子資料夾名或 `job run`） |
| 評估規則、保留組、門檻 | `autoexp/<日期>/PROTOCOL.md` |
| 分數摘要、腳本 | `autoexp/<日期>/` 下各子資料夾（`score/`、`*.txt`） |
| 模擬資料、逐 seed 輸出、log、diplosim／haploclone worktree | 下面「main_work 外的資料」 |
| 正式整理過的報告 | 下表「lab_report 報告」欄 |

`autoexp/<日期>/` 指 `main_work/autoexp/<日期>/`。20261208–20261213b 已在 main；20261214、20261215 只在各自的 branch（`git checkout autoexp/<日期>`，或 `git show autoexp/<日期>:autoexp/<日期>/REVIEW.md`）。每次的起點都有 tag `autoexp-start-<日期>`。

## 已更正的錯誤（引用舊結論或沿用舊設定前先看）

| 錯誤 | 正確 | 受影響 | 更正日期與依據 |
|---|---|---|---|
| ONT 壞位點約 1%（1.3%） | 真 1+1 是 0.40%；模擬用 `--site-error-disp 0.9 --site-error-outlier-frac 0.0045 --site-error-outlier-rate 0.48` | 20261215 全部「真實型雜訊」結果；20261218 的 `ntune`、`nfix`、`nhold`；20261221 的 ONT 樹；`2026-12-22_cn_fix` 的 ONT 樹；`2026-12-22_proof_split` 除 `hg8r` 外 | 12-19，`autoexp/20261218/REVIEW.md` |
| 轉檔把平均拷貝數捨去成整數 | 已修正（commit 3d12a48d）；`--legacy-cn` 只供重現 | 20261221 全部成績（基線 7、最佳 9／90） | 12-22，`lab_report/haploclone_reconstruction/2026-12-22_cn_fix/` |
| 20261221 LOG A12b「被併的群之間根本沒有可用的證明」 | 最相近那對 11／90 次有證明 | 20261221 的 A12b | 12-22，`lab_report/haploclone_reconstruction/2026-12-22_autoexp_retro/` |
| 把兩次模擬（`--read-seed` 不同或深度不同）的 read 接在一起當成同一份資料 | 每次抽 read 都會重抽 SNV 位置，兩份的 read pair 互相矛盾、幾乎全被拆掉。要分兩段定序，從同一份深的資料把 read 分開（`autoexp/20261224/exp/src/bin/deal.rs`） | 20261224 的 G4、G6（已作廢） | 12-25，`autoexp/20261224/LOG.md`「hold3 判定；G4、G6 作廢」 |
| 20261224 的評分把尾巴突變算進真 clone | 看 `truth.tsv` 第 5 欄排除；正確數字在 `verify_3/REPORT.md` | 20261224 所有「有尾巴」的分數（差 1–6 棵，判定不變） | 12-25，同上 |
| 似然以「至少 N 條突變 read」為條件（`--min-seen 3`、`--side 3`），卻把群大小直接放在「看得到的突變」上 | 加 `--raw-share`（群大小放在被看到之前）。否則 CCF 接近 0 的假群會把剛好 3 條的突變全吸走 | 20261224 的 hold3（有尾巴 152 → 145，p 0.008 → 0.048；沒有尾巴 150 → 154）、`rv.m3`、H1；判定不變 | 12-25，`autoexp/20261224/verify_4/REPORT.md`、`score/near_zero.txt` |
| 用 `snv2000` 這種設定比較「SNV 加倍有沒有幫助」 | 只改 `--n-snv` 會連樹與 CCF 一起換掉，同編號也不是同一棵樹，不能逐棵配對。要用 `--design` 固定樹與 CCF，只改 SNV 數（做法見 `haploclone_reconstruction/2026-12-24_clone5_undersplit/`） | 20261224 的 300×「突變加倍」比較（263 對 265，原寫 p 0.89 作廢；各組自己的成績不變） | 12-25，`autoexp/20261224/REVIEW.md`「保留組」 |
| `--noise-profile ont` 的假 SNV（5%、VAF 0.1、75% 跨兩條 HP） | HG008：約 15%，大多只在一條 HP；用 `--artifact-frac 0.153 --artifact-from` | 20261221 的 ONT 樹；`2026-12-22_cn_fix` 的 ONT 樹；`2026-12-22_proof_split` 第一輪 | 12-13 校準，`autoexp/20261213/REVIEW.md` |

## 每次的題目與結論

| 日期 | 題目 | 一句結論 | lab_report 報告 | 程式碼 branch（diplosim／haploclone） |
|---|---|---|---|---|
| 20261208 | HP 預先分群＋haploclone `-c` | 3 clone 完整重建和 A1 打平（9 vs 9／20）、快約 100 倍；5 clone 群數只對 3／20 | — | — |
| 20261208b | 預先分群選群數、ρ、共現；diplosim 逼真度 | 5 clone 保留組群對關係錯誤 36 → 15 對；有 CNA 時 3 clone 0–1 → 15–17／20 | — | `clone-alpha`、`precluster-boot` |
| 20261209 | subclonal 拷貝數、位點過度離散 ρ、TRACERx 樹深 | 拷貝數取整選 ceil；外部固定 ρ＋閘門救回 3 clone；真實 ρ 定不出單一值 | — | `site-overdispersion` |
| 20261210 | diplosim 跨癌種逼真度（樹＋bulk） | 樹的差距多來自各資料的觀測方式；新 opt-in 旗標讓保留株主幹 hVAF KS 0.219 → 約 0.06–0.09 | [`sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/`](../sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/README.md) | `realism-20261210` |
| 20261210b | 雜訊逐項消融、`--noise-profile ont` | 只有攜帶 HP 上的 ref 讀數與 ρ 改變建樹；HP 讓高 CCF 子克隆 1 → 18／60 | [`sim_vs_real/2026-12-10b_noise_ablation/`](../sim_vs_real/2026-12-10b_noise_ablation/README.md) | `noise-profile-20261210`、`gain-timing-20261210` |
| 20261211 | 拷貝數 × 純度下的 long read 特徵 | 1+1／增加流失／LOH 下 HP 多分對 8–30% 的樹；全基因組加倍全部失敗 | [`haploclone_reconstruction/2026-12-11_cn_purity_longread/`](../haploclone_reconstruction/2026-12-11_cn_purity_longread/README.md) | `cn-pairs-20261211` |
| 20261211b | subclone 拷貝數、設計樹、共現 | subclone CN 下 HP 仍有用；HP ≈ 多 25–50% 深度；主幹加倍靠多重性模型 | [`haploclone_reconstruction/2026-12-11b_subclonal_cn_design_cooc/`](../haploclone_reconstruction/2026-12-11b_subclonal_cn_design_cooc/README.md) | `design-tree-20261211b`、`pairs-realism-20261211b` |
| 20261211c | 哪些 long read 特徵勝過加深 | 同讀數配對讓群已知時樹形 26 → 48／80；300× 不行；分群是資訊極限 | [`haploclone_reconstruction/2026-12-12_longread_features_vs_depth/`](../haploclone_reconstruction/2026-12-12_longread_features_vs_depth/README.md) | `precluster-segstate-20261211c`、`sv-20261211c`、`sv-cn-20261211c` |
| 20261212 | 單樣本分群還能改善多少 | VAF 資訊極限；signature 0；讀數甲基化是支系標記但增益不顯著；φ 錨定誤差 0.03 就反轉 | [`haploclone_reconstruction/2026-12-12b_clustering_information/`](../haploclone_reconstruction/2026-12-12b_clustering_information/README.md) | — |
| 20261212b | 1+1 固定參數下失敗的樹 | 分群錯 13＋排樹錯 12／50；高密度 M4／M9 群數對 47 → 66／120（已併入 haploclone main） | [`haploclone_reconstruction/2026-12-12g_1plus1_failures/`](../haploclone_reconstruction/2026-12-12g_1plus1_failures/README.md) | `precluster-pairs-20261212b` |
| 20261213 | 1+1＋真實假 SNV；HP 過濾 vs read 層過濾 | 假 SNV 讓全對 18 → 7／120；HP 過濾無用（8 vs 8／240）；read 末端過濾 8 → 17／240 | 只有 [`REVIEW.md`](../../autoexp/20261213/REVIEW.md) | `artifact-from-20261213` |
| 20261213b | 多 SNV read、甲基化、SV、配對可辨識性 | 配對讓可辨識樹 46 → 64–79／120；SC7 PacBio 型保留組 22 → 32 | 只有 [`REVIEW.md`](../../autoexp/20261213b/REVIEW.md) | `read-error-20261214`、`sv-link-20261213b`、`cis-shared-reads-20261213b` |
| 20261214 | 接近真實的 ONT 錯誤下超過 SC7 | 舊模擬偏樂觀（同 read 算兩次）；A7 第三保留組 10 → 25／120 | 只有 REVIEW（branch `autoexp/20261214`） | `badreads-20261214`、`sitedisp-20261214`、`readseed-20261214` |
| 20261215 | HG008 讀數統計；A7 群數檢定；位點錯誤 | A7 假群 13／20 → 0；校準後配對 19 → 37／120；真實位點錯誤＝約 1% 離群〔已更正 2026-12-22：真 1+1 只有 0.40%〕，M2b 13 → 22、17 → 25 | 只有 REVIEW（branch `autoexp/20261215`） | `siteout-20261215` |
| 20261218 | 1+1 只有 SNV：固定 50 棵的群數能不能穩定全對 | 沒做到：真實讀錯下固定 50 棵群數對 42–44（原做法 12），7 棵每份 read 都分不開；全新混合 1–5 群的樹 80／120（原做法 42／119），分得開的 76／81 沒過 95%；2% 假 SNV 讓 1 群的樹全部多切 | 只有 [`REVIEW.md`](../../autoexp/20261218/REVIEW.md)（branch `autoexp/20261218`，tag `autoexp-start-20261218`） | —（diplosim 沿用 `siteout-20261215`） |
| 20261221 | CCF 相近（差 < 0.1）的 clone；每組 10 棵、參數隨機（拷貝數、purity、ONT／HiFi） | 沒解掉：真實條件下沒有做法贏過基線（D1–D3 基線 7、最佳 9／90；保留組 20 棵新樹 2 vs 3／60）〔已更正 2026-12-22：模擬輸入有錯，待重驗〕；給真值分群時排樹 53／90；相近對主要是資訊上限〔已更正 2026-12-22：待重驗〕；真實 long read 是 copy 連鎖（HG008＋4 株 ONT），模擬器已補 | 只有 [`REVIEW.md`](../../autoexp/20261221/REVIEW.md)（branch `autoexp/20261221`，tag `autoexp-start-20261221`） | haploclone `joint-cn-20261221`；diplosim `copylinked-reads-20261221` |
| 20261224 | CCF 相近的 clone：哪種做法、哪種資料能讓混合 3–5 群的群數對到 95%（1+1、無讀錯） | 沒到 95%：沒看過的 300 棵樹，只有 40× 是 142（47%）；＋1000× short read 229；100 kb＋3000× short read 257；40× 找突變再用 100 kb 加深到 300× 263（88%，84–92%）；加深到 1000× 在調整用的樹上 281／298（94.3%），沒有用新樹驗證。剩下的錯集中在親子、CCF 差 < 0.02（29／49）。40× 的新方法（把每個群數的可能全部加總）贏現有做法（hold1 123 → 154／300；至少 3 條 read 才收 115 → 150／298），但現有做法加「至少答 3 群」就追平；尾巴突變多時沒有優勢。最後試的「用第二段的 read 重新找突變」：連第一段漏掉的 clone 一起算，187 → 230／298，只在調整用的樹、沒有尾巴時成立（有尾巴 13 → 2／42） | 只有 [`REVIEW.md`](../../autoexp/20261224/REVIEW.md)（branch `autoexp/20261224`，tag `autoexp-start-20261224`） | 沒有改 haploclone／diplosim；程式在 `autoexp/20261224/exp/` |

## main_work 外的資料

**2026-12-22 起集中在 `/bip8_disk/boyu114/autoexp_runs/`**（`data/` 資料、`src/` 程式碼工作目錄；兩次 autoexp 之間的後續實驗也在，對照表見該處 `README.md`），舊路徑留連結。以下 12-17 前的都在 `/bip8_disk/boyu114/`。內容是模擬資料、逐 seed 的建樹輸出、log、凍結的執行檔（`bin/`）與 git worktree（`src/`）。**2026-12-17 全部刪除**；要重看逐 seed 結果就照 `LOG.md` 的重跑指令重產（模擬由 seed 決定）。worktree 移除時 branch 都保留。子資料夾的用途在該次 `LOG.md` 搜尋子資料夾名。

| 日期 | 資料夾 | 大小（刪除前） | 主要子資料夾（刪除前） |
|---|---|---|---|
| 20261208 | `autoexp_20261208_holdout/`；另有 `main_work/autoexp/20261208/run_*` 被 `.gitignore` 忽略的中間檔（約 5.3 G，同日刪除；已 commit 的 80 M 保留） | 154 M | `work*`（3／5 clone 保留組、depth 120／240）、`vaf_p*`（純度 0.97／1.0 VAF 比較） |
| 20261208b | `autoexp_20261208b_data/` | 662 M | `work5_hold`（5 clone 保留組 seed 401–440）、`alpha`、`topo`、`cn`、`subcn*`、`depth`、`pairs`、`noisy*`、`hg008_real`、`hcc1395_real`、`vaf_p*`、`bin` |
| 20261209 | `autoexp_20261209_data/` | 461 M | `calib_*`（ρ／leak 校準）、`siterho_*`、`hprho_*`、`leak_*`、`noise_r*`、`subcn_*`（floor／ceil／round）、HG008／HCC1395 生殖系雜合位點表（`*_het*.tsv`）、`bin` |
| 20261210 | `autoexp_20261210_data/` | 2.0 G | `real`（6 株真實 bulk 表）、`sim`、`simbulk`、`simbulk2`、`simcn`、`hc_check`、`bin` |
| 20261210b | `autoexp_20261210b_data/` | 133 M | `simbulk`、`real`、`real_split`、`abl`、`bold_*`（大膽試探）、`tree`、`context.tsv`、`bin` |
| 20261211 | `autoexp_20261211_data/` | 1.1 G | `grid`、`grid2`、`gridF`（拷貝數 × 純度格點）、`explore_1`、`copyprobe`、`eda`、`venv_pyclone`（PyClone-VI 環境 492 M）、`bin` |
| 20261211b | `autoexp_20261211b_data/` | 1.6 G | `grid`、`design`（設計樹）、`t3`–`t17`（試探）、`explore_1`、`explore_2`（HCC1937 去重表）、`cooc`、`bin` |
| 20261211c | `autoexp_20261211c_data/` | 已刪 | 使用者 2026-12-12 手動刪除（REVIEW 有記） |
| 20261212 | `autoexp_20261212_data/` | 已刪 | 使用者 2026-12-12 手動刪除（REVIEW 有記） |
| 20261212b | `autoexp_20261212b_data/` | 已刪 | 2026-12-17 已不存在 |
| 20261213 | `autoexp_20261213_data/` | 12 G | `tune`（9.0 G，調參組）、`hold`（2.4 G，保留組）、`src`（diplosim `artifact-from-20261213` worktree）、`calib`、`pilot`、`explore`、`verify_*`、`bin` |
| 20261213b | `autoexp_20261213b_data/` | 已刪 | 2026-12-17 已不存在（原約 16 G） |
| 20261214 | `autoexp_20261214_data/` | 已刪 | 2026-12-17 已不存在（原約 14 G） |
| 20261215 | `autoexp_20261215_data/` | 6.7 G | `sets`（6.1 G：tune／hold／hold2／h3 等各組模擬與 A7／M2／M2b 輸出）、`audit`（乾淨 worktree 重現）、`eda`（HG008 逐 read 掃描）、`indel`、`meth`、`real`（HG008 抽樣）、`src`（diplosim `siteout-20261215` worktree）、`tmp_cal`、`tmp_cmp`、`scratch`、`bin` |
| 20261218 | `autoexp_20261218_data/` | 15 G（12-22 刪除 1 Gb 模擬 `sets/g1`、`g5`、`g15`） | `sets`（模擬與各方法答案：固定 50 棵 fix／nfix／cfix／cfs1–4、新樹 hold／nhold／chold／alt／mhold、審查 v_*）、`audit`（乾淨 worktree 重現）、`hg008_reads`（HG008 主幹 SNV 的逐 read 表）、`b1_out`、`verify_agent`、`dir2_agent`、`scratch_agent`、`src`（diplosim worktree）、`bin` |
| 20261221 | `autoexp_20261221_data/` | 6.7 G（12-22 刪除 `sets`、`sets_var`；`protected.sha256` 中這部分不再能核對） | `sets`（0.9 G，評估資料 D1–D3、H1–H3、G）、`sets_cl`（0.9 G，copy 連鎖 read）、`sets_var`（3.5 G：rl3、dp2、dp4、seg、den4、art1 變體）、`runs`（4.1 G，各做法輸出）、`bin`（凍結執行檔）、`audit_wt`（重現用 worktree）、`scratch_*`（subagent 試探，約 0.9 G）；另有 worktree `/bip8_disk/boyu114/haploclone_jointcn`、`/bip8_disk/boyu114/diplosim_cl` |
| 20261224 | `autoexp_runs/data/autoexp_20261224/` | 23 G（12-25 已刪暫存 12 G；其中加深的資料約 10 G，使用者 12-25 決定先保留，清單在 `autoexp/20261224/clean_2_deep.txt`） | `dev.*`（調整用的 300 棵與各種資料組合）、`hold1.*`、`hold2.*`、`hold3.*`（保留組，已用完）、`rv.*`（審查用）、`tail*`（尾巴突變）、`dealt.a`／`r`／`v`（集中加深，還沒跑）、`dev.side300*`（重新找突變）、`tailr.*`（同上，有尾巴）、`hg008`（HG008 讀數表）、`bin`（各版執行檔）、`verify_1`；worktree 在 `autoexp_runs/src/audit_1224` |

數字仍可從 `autoexp/<日期>/` 的摘要讀到；要重跑照 `LOG.md` 的重跑指令（模擬由 seed 決定，可重產）。

## 維護

autoexp 收尾時（skill 收尾步驟）在上面兩張表各加一列，並在 `research/findings.md` 對應問題加一段連回這次的 REVIEW；main_work 外的新資料放 `autoexp_runs/data/`、worktree 放 `autoexp_runs/src/`，並在該處 `README.md` 加一列；刪除或搬走時改「大小」欄。
