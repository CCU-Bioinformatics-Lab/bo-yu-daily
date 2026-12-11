# LOG autoexp 20261211c

### 21:13 開場完成（branch autoexp/20261211c，tag autoexp-start-20261211c，截止 2026-12-12 13:00）
- haploclone exp/float-variants 的未 commit 修改照使用者指示 commit（1f10471）。
- 凍結：autoexp/20261211/eval_grid.py、autoexp/20261211b/strict.py（chmod a-w）。bin：/bip8_disk/boyu114/autoexp_20261211c_data/bin（haploclone_base、diplosim_main 0260625）。

### 21:13 假設卡：主線 M1 cncall.py（SR vs LR 拷貝數估計 → 重建）
- 預期：每片段數千個雜合位點時，兩種模式的整數狀態大多估對；差異集中在 (a) 鏡像的 subclone 等位不平衡（a=(2,1)、b=(1,2)：SR 的對摺 BAF 看不出換邊）、(b) φ 小、深度低的片段、(c) LR 的等位身分和 SNV HP 一致。所以重建差異預期只出現在 subclone LOH／換邊類情境（E2、E3、subloh），隨機增加流失格接近 0。
- 其他解釋：差異可能來自我設定的片段長度與雜合位點密度，而不是平台本身 → 掃片段長度（0.5／5／50 Mb）。
- 放棄條件：陽性對照（高深度、長片段）SR、LR 都估不回真值 → 先修 cncall；全部情境 SR-CN＋mclust9 與真值 CN 差 < 2／20 → 記為「抽樣層面沒差」，改測探索線給的模型錯誤版本。
- 掃描範圍：片段長度 0.5／5／50 Mb，雜合位點 1／1.5 kb，深度 40／100／200，純度 0.5／0.7／0.9，phase block N50 1 Mb（LR）。

### 21:13 假設卡：第二線 H1（mclust8 進 haploclone，subagent，worktree branch precluster-segstate-20261211c）
- 預期：新旗標在 E5 200× 調參 seed 上一對一和 mclust8.py 相差 ≤ 2／20；E0、E3 不變差。
- 放棄條件：實作後與 mclust8 差 > 5／20 且找不到原因 → 保留 mclust8.py 外部程式，記限制。

### 21:13 假設卡：探索線 X1（CASTLE ilmn／ont／hifi 拷貝數 profile 差異，subagent）
- 預期：平台間差異集中在短片段、subclone 片段、LOH 邊界；ilmn 的等位身分在片段之間任意。
- 放棄條件：三平台 profile 幾乎相同（不同 caller 的差異大於平台差異）→ 只回報、不回饋誤差模型。

### 21:13 假設卡：大膽 B1（diplosim SV，subagent，新 branch sv-20261211c，預設關）
- 預期：做得出「每個 SV 屬於一個 clone、有 hVAF 讀數、可和附近 SNV 同讀數」的輸出；之後測 SNV＋SV 分群。
- 放棄條件：到 03:00 還沒有能用的輸出 → 改成外部程式在模擬結果上加 SV。

### 21:18 T1 結果：讀數推得的「誰是 CN 事件 clone 的祖先」約束，上界（`t1_order.py`，真值；重跑見下）
- 做法：subclone 的拷貝移除事件（loss、cnLOH）落在帶 SNV 的那條 HP 上時，SNV 所屬 clone X 是否為事件 clone E 的祖先，會直接表現在 hVAF（祖先 → 少掉）。每對 (X, E) 至少 3 個 SNV 才算可觀測。計算符合 CCF 加總規則的樹形數，加上約束前後比較。
- 設計樹 E2、E3、E5（各 3 seed）：3 → 1（都留住真樹）；E1（只有增加）0 個約束，3 → 3。
- 隨機樹（seed 101–120，預設）：**0 個約束**。原因：diplosim 隨機模式照 CONIPHER，`--prop-mutloss-positions` 預設 0，移除事件從不落在帶祖先 SNV 的 HP 上。→ SURPRISES 1。
- 隨機樹加 mutation loss（20 棵／組，平均樹形數 → 加約束後；唯一樹形數）：0.02：7.2 → 5.2，5 → 9；0.05：5.6 → 2.9，6 → 10；0.1：7.0 → 3.1，5 → 10。真樹一律保留。
- 決定：值得做成方法（T3：用資料推約束、選樹形），並在主線加 mutation loss 格。無 HP 時：祖先 clone 的 SNV 在 E 區會分成兩個 VAF 層（A 上的少、B 上的不變），總讀數也看得到但較弱 → T3 要同時比 HP 與無 HP。
- 重跑：`D=/bip8_disk/boyu114/autoexp_20261211c_data/t1`；模擬指令見本條上方的 bash 歷史（diplosim_main 隨機旗標＋`--prop-mutloss-positions {0.02,0.05,0.1}`、設計 E1/E2/E3/E5 seed 101–103），`python3 t1_order.py $D/<prefix>_* > t1_*.tsv`。

### 21:25 B1 完成（diplosim SV，子代理；摘要 `b1/REPORT.md`）
- branch sv-20261211c `2de33af`，`--n-sv N`，預設逐位元不變，cargo test 36 過；SV VAF 落在同 clone 的 SNV 群上。binary `bin/diplosim_sv`。
- 下一步（B2）：SNV＋SV 分群 vs 只用 SNV；SV–SNV 同讀數的先後。預期：SV 只是多幾個標記，價值約等於多幾個 SNV；同讀數先後才可能是新訊號。

### 21:25 T3 初步（E2 40×，`t3_tree.py`）
- 40× 的群很混（例如 C3＋C4 併成一群），約束會跟著錯群走；HP 版 2／20 唯一且對，NOHP 版的群數較少、反而較常選對。修正：主幹群不當 X、一對一改用 strict.py 規則。改在 100× 的 mutation loss 格評估（job t3_randml100p9）。

### 21:25 M1 中途（40×／100× 部分格，`summ.py`）
- 拷貝數狀態正確率（以 SNV 加權、不計方向）：LR 0.955–1.00，SR 0.89–0.96。
- 重建差異小：純找到 T8／L8／S8 在同一格大多相差 ≤ 3；HP（\*8）vs 無 HP（\*9）的差比 CN 來源的差大。一對一在 40×／100× 都很低（0–7／20），檢定力不足 → 等全格與 200×。

### 21:30 X1 完成（CASTLE 5 株，`x1/REPORT.md` 子代理原文）
- 同一工具（PURPLE）short vs long 的等位狀態不一致只有 4.7%，不比 ONT vs HiFi（6.6%）大；斷點、LOH、主要 HP 方向都相同（給定同一份分相 VCF，Illumina 的主要 HP 和 long read 一致 ≥ 99.5%）。
- 最大誤差是工具與倍性解：約 22% 的執行選到不同倍性解（Wakhan 0／8 最好）；Illumina 工具彼此差約 20%。subclone／非整數狀態幾乎不能重現（Wakhan ONT vs HiFi 重疊 0.14–0.50）。
- 對主線的含意：「long read 拷貝數比較準」在真實資料不成立（同工具時）；long read 的優勢只剩「分相本身」（short read 要靠參考面板分相，CASTLE 沒測）與 Wakhan 的倍性解較穩。→ SURPRISES 2。主線 M1 的 SR 模式（不分相）比真實有分相 VCF 的 Illumina 悲觀，記為限制。
