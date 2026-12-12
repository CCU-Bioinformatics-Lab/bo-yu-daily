# autoexp 20261211c 總結

期間：2026-12-11 21:13～2026-12-12 08:00（截止 13:00；提早收尾的理由見 LOG 07:55）。branch `autoexp/20261211c`，起點 tag `autoexp-start-20261211c`。

## 結果（主問題：long read 哪些特徵比加深更有用）

1. **同讀數 SNV 配對：在樹形層級勝過加深。**（verify_2、verify_5）
   - 群已知時，haploclone 加配對項讓樹形全對約翻倍：
     - 保留組 26 → 48／80（每 Mb 5 個 SNV，約 HG008）、26 → 63／80（每 Mb 20 個）。
     - 40×、60× 也成立。
   - 加深不能取代：不加配對時 100× → 300× 樹形全對 16 → 13／40。
   - 打亂配對後增益消失；對讀數錯誤、ρ 0.01、2–20% 相位切換錯誤都穩健。
   - 推論群端到端（可辨識真值計分，事先寫定）：新 40 設計 14–16 → 24–30／80，以設計 16:0。
   - **保留**：
     - 增益主要是修正 haploclone 在 CCF 歧義時偏好直鏈的預設。
     - 直鏈／分岔各半的兩批新設計上，配對和固定的「盡量分岔」規則打平（20:16、19:14）：直鏈勝、分岔輸。
     - 輸的原因（外圈 4）：每 Mb 5 個 SNV 時 52% 的兄弟 clone 對沒有任何同讀數配對。
2. **讀長**（T12）：
   - 固定 40× 時，80 kb 讀長比 20 kb 顯著好（13:0）。
   - 37 kb（約 HG008 ONT 的等效讀長）40× ≈ 20 kb 100×。
   - 80 kb 40× 對 20 kb 100× 只 7:3，事先判準沒過。
3. **CCF 相同的兄弟 clone**（C2、verify_3）：
   - CCF 差 ≤ 0.03 時，加深到 1000× 也分不開（理論指派上限約 69%）。
   - 配對在 100× 就偵測得到「有第二個 clone」：不用真值標籤時每 Mb 20 個 SNV 97%、5 個 53%。
   - 偽陽性：模擬 0／158；HG008 真實資料加四個過濾後 0／1154。
   - 但配對不能指派 SNV（連結塊 ≤ 5%）。「偵測到就群數 +1」在新 seed 上偽陽性 17–40%，不成立。
4. **拷貝移除推得的祖先約束**（verify_4）：
   - 群已知、真值片段邊界時，比同流程不加約束多約 +10／80。
   - long read 對 short read 10:2（p 0.04），但 10–20% SNV 分錯片段時優勢消失。
   - 設計樹 E 組的 40／40 是洩漏（verify_1），已作廢。
5. **負面結果。**
   - 拷貝數準確度：模擬 L9 ≈ S9；CASTLE 5 株同工具 short vs long 4.7%，不比 ONT vs HiFi 的 6.6% 大。
   - 甲基化：HCC1395 subclonal 與 clonal 位點都約 30% 有小差異，分不出 clone。
   - SV：點標記等於多幾個 SNV；斷點 CCF 認事件 clone 71% < 片段 φ 95%。
   - HP 在分群層級約 1.5–2 倍深度。
6. **瓶頸：分群是資訊極限。**
   - 真參數也只有 23／80（HP）、12／80（無 HP）一對一（D3）。
   - 推論群在 40× 時一對一約 1–3／40。
   - 所以樹形增益在完整流程裡大多到不了終點。

## 有用與沒用的做法
- **有用**：
  - 同讀數配對進 haploclone 建樹。
  - 多起點 EM（mclust8s）。
  - haploclone `--precluster-segstate`（加倍設計 38／80 vs 預設 0）。
  - 片段層級隨機設計（RD，`gen_design.py`）。
  - 可辨識真值計分。
  - 事前寫定的判準加上新 seed 確認。
  - 每個主要結論都派了不帶 context 的驗證（verify_1–5）：verify_1 推翻 E 組；verify_4、verify_5 修正基準與措辭。
- **沒用**：
  - 配對拆群、配對 LR 選群數、手足旗標＋1（新 seed 不重現）。
  - 分群模型加 ρ。
  - SNV 層級聯合 MCMC（塌成 1 節點）。
  - PyClone-VI 吃 HP（多切）。
  - 配對閘控樹形規則。
  - 配對權重 2、4；改 haploclone 樹先驗。
  - SV 斷點 CCF。
  - 甲基化。

## 限制
- 全部樹形結論只在模擬中成立。
- 配對讀數和 VAF 讀數是獨立抽樣；沒有 STR 與 segdup 錯配。真實資料要加四個過濾：同 HP、該 HP 拷貝數 1、距離 > 10 bp、不在難區。
- 讀長是固定值，沒有分布。
- 祖先約束與 sibflag 用到真值片段／cn_hp。
- 確認組的密度 5 與 20 格共用同一份 VAF 資料；純度 0.7 與 0.9 共用設計。檢定都以設計為單位。
- HG008 只能驗偽陽性，驗不了敏感度（p23 沒有兄弟分支）。

## 需要使用者決定的事
- **haploclone**：
  1. 要不要合併 branch `precluster-segstate-20261211c`（`--precluster-segstate`，預設關）。
  2. 要不要授權改 haploclone 的樹似然或輸出。目的是處理「歧義時偏好直鏈」（改進清單 #11），例如輸出多個相容樹形，或檢查 Occam 效應。這超出這次的授權（只授權改預先分群）。
- **diplosim**：branch `sv-20261211c`（`--n-sv`）、`sv-cn-20261211c`（`--sv-cn-events`）要不要合併。兩者都預設關、逐位元不變、cargo test 過；但這次的評估顯示用處小。
- **評估**：之後是否改用「可辨識真值」計分（CCF 差 < δ 的親子 clone 併成一個）當主指標之一。
- **刪除中間檔**：已處理（2026-12-12，使用者手動刪除資料夾、移除 haploclone_wt 工作副本；branch 保留）。原紀錄：這個 session 不能刪檔，腳本也照規則不刪。資料夾 `/bip8_disk/boyu114/autoexp_20261211c_data/` 共 23 G：
  - rdp 11 G、x1 2.8 G、np 1.9 G、verify_5 1.8 G、verify_2 1.5 G、haploclone_wt 766 M（git worktree，要用 `git worktree remove`）、m2 719 M，其他較小。
  - 每個子資料夾裡的 `sim/`、`raw/`、`*/run/`、`t3d_work/`、`t3f_work/`、`unph_work/` 都是中間檔。
  - 摘要已存在 `autoexp/20261211c/` 與 `score_*.txt`。
- **下一輪**：要不要把「讀長分布」（N50 等）加進 diplosim（目前是固定讀長），並在真實 ONT（HG008 以外、有兄弟 subclone 的資料）驗證配對偵測的敏感度。

## 沒處理的意外
- 意外 5（E1 subclone 增加時 PyClone-VI 的指派比片段狀態 EM 好）：部分處理。差在指派、不在群數；PyClone-VI 吃 HP 只在 E1 好。剩下要比對兩者似然的細節，影響只限一種設計，所以沒做完。
- 其他（1、2、3、4、6、7）都已處理。

## 大膽但沒做的點子
- SV–SNV 同讀數連結：sv-cn branch 再加 SV–SNV 配對輸出，看 SV 能否補足沒有 SNV 配對的兄弟對。
- Pore-C／Hi-C 式的同細胞遠距共現：補足讀長以外的連結。
- 配對進 segstate EM：只期待少量 SNV 改變歸屬。
- 多拷貝 HP 的配對，用多重性判讀資格：上限 +2–4／80。
- 讀長分布與真實 ONT 的配對產量校準。
- haploclone 輸出「CCF 相容的多個樹形＋各自配對證據」，而不是單一 MAP。

## 方向分布（不帶 context 的子代理，`review_dist/REPORT.md`）
- 依機制：
  - 同讀數配對用在樹形 13 次；拷貝移除祖先約束 11 次；配對用在分群 7 次。
  - HP 分群 vs 加深 6 次；分群器搜尋與模型 6 次；獨立驗證 6 次。
  - 模擬器設計 4 次；真實資料 3 次；計分改變 3 次；拷貝數準確度 2 次。
  - 之後再加：T11 樹先驗、B3 SV-CN、s6、外圈 4、T12 讀長。
- 外圈 4 次：
  1. 深入＋換表示（帶來配對樹形）。
  2. 換表示（配對判群數，帶來 C2）。
  3. 換評估目標（可辨識真值）。
  4. 診斷＋新機制（讀長）。
  - 沒有選「換方向」。

## 探索指標
- 新機制試探約 16 次：開場 4、之後 12，另加 T11、B3、T12。最長空檔約 2 小時（04:39–06:44，都是配對樹形的延伸）。
- 升級 5 次。被試探結果擋下 7 次；只靠估算擋下 4 次。
- 意外 7 條，改變方向的 3 條（1、2、4）。

## 這次新增的產物與回溯
- main_work：
  - `autoexp/20261211c/`
  - `lab_report/haploclone_reconstruction/2026-12-12_longread_features_vs_depth/`
  - `research/findings.md` Q5 更新
  - `lab_report/INDEX.md` 一列
  - `research/haploclone_improvements_2026-12-11.md` #10–#13
- haploclone：
  - branch `precluster-segstate-20261211c`（worktree 在 `/bip8_disk/boyu114/autoexp_20261211c_data/haploclone_wt`）
  - `exp/float-variants` 上的 commit `1f10471`（使用者指示）
- diplosim：branch `sv-20261211c`（`2de33af`）、`sv-cn-20261211c`（`1358d2e`）。
- 資料：`/bip8_disk/boyu114/autoexp_20261211c_data/`（23 G）。
- 不要這次的成果：
  1. `git checkout main`。
  2. `git branch -D autoexp/20261211c`；`git tag -d autoexp-start-20261211c`。
  3. 刪掉上面的資料夾；還原 findings／INDEX／improvements 的修改。
  4. haploclone `git worktree remove`，再刪 branch。
  5. diplosim 刪兩個 branch。

## 這次的規則
- **派上用場的**：
  - 獨立驗證。5 次裡 3 次推翻或大幅修正結論：E 組洩漏、基準選錯、DUMB 對照。
  - 事前寫定判準再用新 seed 確認：擋下了手足旗標、讀長的過度主張。
  - 外圈 4 次：配對樹形、C2、讀長都來自外圈。
  - 限制直接放開：mutation loss、片段層級事件、逼真配對、相位錯誤壓力測試。
- **沒用到的**：沒有。
- **缺少的**：
  - 「不准刪檔」時中間檔怎麼處理：這次累積 23 G，第一次 C2 啟動還因腳本內的 `rm` 被擋。
  - 「不看讀數的強基準」要在開場就列進 PROTOCOL：DUMB 和 NOCONS 都是驗證時才補。
  - 同一 seed 在不同密度、純度下是同一設計：PROTOCOL 要預先說明以設計為檢定單位。
