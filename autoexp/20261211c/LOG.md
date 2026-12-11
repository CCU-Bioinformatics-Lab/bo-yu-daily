# LOG autoexp 20261211c

### 21:16 開場完成（branch autoexp/20261211c，tag autoexp-start-20261211c，截止 2026-12-12 13:00）
- haploclone exp/float-variants 的未 commit 修改照使用者指示 commit（1f10471）。
- 凍結：autoexp/20261211/eval_grid.py、autoexp/20261211b/strict.py（chmod a-w）。bin：/bip8_disk/boyu114/autoexp_20261211c_data/bin（haploclone_base、diplosim_main 0260625）。

### 21:16 假設卡：主線 M1 cncall.py（SR vs LR 拷貝數估計 → 重建）
- 預期：每片段數千個雜合位點時，兩種模式的整數狀態大多估對；差異集中在 (a) 鏡像的 subclone 等位不平衡（a=(2,1)、b=(1,2)：SR 的對摺 BAF 看不出換邊）、(b) φ 小、深度低的片段、(c) LR 的等位身分和 SNV HP 一致。所以重建差異預期只出現在 subclone LOH／換邊類情境（E2、E3、subloh），隨機增加流失格接近 0。
- 其他解釋：差異可能來自我設定的片段長度與雜合位點密度，而不是平台本身 → 掃片段長度（0.5／5／50 Mb）。
- 放棄條件：陽性對照（高深度、長片段）SR、LR 都估不回真值 → 先修 cncall；全部情境 SR-CN＋mclust9 與真值 CN 差 < 2／20 → 記為「抽樣層面沒差」，改測探索線給的模型錯誤版本。
- 掃描範圍：片段長度 0.5／5／50 Mb，雜合位點 1／1.5 kb，深度 40／100／200，純度 0.5／0.7／0.9，phase block N50 1 Mb（LR）。

### 21:16 假設卡：第二線 H1（mclust8 進 haploclone，subagent，worktree branch precluster-segstate-20261211c）
- 預期：新旗標在 E5 200× 調參 seed 上一對一和 mclust8.py 相差 ≤ 2／20；E0、E3 不變差。
- 放棄條件：實作後與 mclust8 差 > 5／20 且找不到原因 → 保留 mclust8.py 外部程式，記限制。

### 21:16 假設卡：探索線 X1（CASTLE ilmn／ont／hifi 拷貝數 profile 差異，subagent）
- 預期：平台間差異集中在短片段、subclone 片段、LOH 邊界；ilmn 的等位身分在片段之間任意。
- 放棄條件：三平台 profile 幾乎相同（不同 caller 的差異大於平台差異）→ 只回報、不回饋誤差模型。

### 21:16 假設卡：大膽 B1（diplosim SV，subagent，新 branch sv-20261211c，預設關）
- 預期：做得出「每個 SV 屬於一個 clone、有 hVAF 讀數、可和附近 SNV 同讀數」的輸出；之後測 SNV＋SV 分群。
- 放棄條件：到 03:00 還沒有能用的輸出 → 改成外部程式在模擬結果上加 SV。
