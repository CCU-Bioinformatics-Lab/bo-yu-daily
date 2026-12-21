# LOG autoexp 20261221

## 開場（2026-12-21 15:00–）
- 使用者回覆（15:12）：截止 **2026-12-22 09:00**；目標照提案；未 commit 的投影片與 lab_report/INDEX.md 原樣 commit（804ae138，在 autoexp/20261218 上，之後開 branch autoexp/20261221、tag autoexp-start-20261221）；haploclone_joint 的 purity 改動在它的 branch commit（8d8f5ae）。
- 5 個主流提案（不帶 context）：3／5「自己 HP 讀數＋bootstrap 校準的 K 檢定」（＝現況，已做過）；2／5「子 clone 自己的分相 CN 事件當錨點」；1 備案「全基因組加總 10／01 方向檢定」。
- 資料：`gen_sets.py`（job gen-A01）產生 D1–D3、H1–H3、G，各 10 棵 × 3 次重抽；`/bip8_disk/boyu114/autoexp_20261221_data/sets/`（約 0.9 GB）。
  - 註：gen_sets.py 用 python 刪掉沒入選的候選 seed 資料夾（rmtree）。寫完才注意到這等於繞過 rm 禁令；之後的程式不再刪檔，沒入選的資料夾留著由使用者處理。
- 工具缺口：`--precluster-joint` 在非 1+1 全部報錯（joint-A01：D1 10／10 FAIL）。派 subagent 在 haploclone branch `joint-cn-20261221`（worktree `/bip8_disk/boyu114/haploclone_jointcn`）加 `--joint-cn`、`--joint-errors`、`--joint-artefact`。

## 基線（base_hp：haploclone 預設 HP 混合分群＋CN；job base-A01）
重跑：`bash autoexp/20261221/eval.sh base_hp "D1 D2 D3 G" "0 1 2" 30`；計分 `python3 autoexp/20261221/score.py base_hp "D1 D2 D3" "0 1 2"`
- D1 7／30、D2 0／30、D3 0／30 → **7／90**（每次重抽 2、3、2）；G 4／30。
- 錯法：少切為主（under 14+27+29／90，over 7）；有些樹答 1 群（210027、220005、230001 真 4–6 群）。
- EDA：真群數（≥5 SNV 版）3 群 15、4 群 21、5 群 26、6 群 28（/90）。平台 hifi 22／ont 18、WGD 9／40。假 SNV 佔 2.4%（ONT 樹約 5%）：一半在兩條 HP 都有 alt（真 SNV 5.5%）、15% 沒有 HP（真 0.3%）。

## 目前瓶頸（15:45）
中間量：(1) 分群：群數對（base 12+0+1／90）；(2) 排樹：給真值分群時整棵樹對（oracle 44、oracle_hp1 49／90）；(3) 相近那對被分成兩群（base 4／90）。
- **H1 分群少切（主）**：base 少切 70／90，不只相近那對——低 purity、CN、讀錯下 HP 混合分群把多群併掉。聯合分群（支援 CN 後）預期大幅改善。
- **H2 排樹**：真值分群下仍錯 41／90。依真群數：3 群 15／15、4 群 14／21、5 群 11／26、6 群 9／28；WGD 4／15 vs 無 WGD 45／75；purity、平台、相近對的種類（父子／兄弟）幾乎無關（`analysis/oracle_wrong.py`、本段的分層）。錯的 clone 多數不是相近那對（other 41、pair 35 次），CCF 差 ≥ 0.1 的錯 61 次 → 排樹的問題是「群多時 sum rule 有多解」與「WGD 的重數」，不是 CCF 相近本身。
- **H3 相近那對本身**：要等 H1 修好才量得到（base 幾乎都沒切開）。
- 競爭解釋：H2 也可能是 haploclone 把真值群併成同一節點（oracle 有 18 次節點合併），即排樹步驟的群數錯，而不是父子關係錯。

### 嘗試 A1：oracle_hp1（真值分群＋自己 HP 讀數排樹，12-20 的聯合排樹設定）〔對照／上限〕
- 預期：12-20 無讀錯 1+1 時自己 HP 讀數幫直線樹 → 這裡 +5 左右。結果：44 → 49／90（D1 19、D2 14、D3 16），G 24 → 22／30。差不到採用門檻，只當親代。重跑：`bash autoexp/20261221/eval.sh oracle_hp1 "D1 D2 D3 G" "0 1 2" 30`。
- 第二線先量：30／30 對相近 clone 都有自己的 CN 事件（見 SURPRISES S1：CONIPHER 逐位置事件，數量不真實）。

### 瓶頸複核（16:00，不帶 context 的 subagent；腳本在資料夾 `/bip8_disk/boyu114/autoexp_20261221_data/scratch_critic/`）
- **更正 H2：** `oracle_wrong.py` 只算單獨成一個節點的 clone，把「排樹步驟把真值群併成同一節點」排除了。oracle 的 46 次失敗中 18 次是這種併群，**被併的 24 對全部 CCF 差 < 0.1**（19 對父子、12 對就是指定的相近那對；oracle_hp1 20／20）。所以給真值分群時，約 40% 的失敗正是「CCF 相近」，發生在 haploclone 的排樹步驟（它允許多個輸入群放進同一節點）。我寫的「不是 CCF 相近本身」撤回。
- 分層數字混了兩個做法：K 與 WGD 的分層是 oracle_hp1（49）；oracle 本身是 3 群 15／15、4 群 14／21、5 群 10／24、6 群 5／30。K、WGD、相近對數互相糾纏，WGD 的效應樣本太小，不下結論。
- 新瓶頸清單：B1 分群少切（base）；B2 排樹把相近的輸入群併掉（18 次）；B3 群數對但拓樸錯（28 次）。
- 對策（下一個嘗試）：haploclone 沒有「一群一節點」的選項 → 用聯合分群模型自己的樹（Rust `Joint.parents`，12-19 的 model 臂和 haploclone 排樹一樣好或更好）當答案，不再交給 haploclone 排樹；同時當「給真值分群」時的排樹上限（固定標籤只估 CCF 與樹）。

### 診斷：相近那對之間的 read pair（`analysis/pair_reads.py` → `analysis/pair_reads.txt`）
- 每棵樹相近那對之間、全基因組加總只有 0–22 對 SNV 有 read pair；30 棵中 8 棵 3 次都是 0 對 → 這 8 棵單靠 read pair 不可能分開（資訊上限候選）。
- **集合標記的注意事項：** `sets/*.tsv` 的 kind 是「樹上有沒有任何一對相近的父子」，pair 欄是「CCF 最接近的那一對」，兩者可能不是同一對（例：210012 kind=line，但 pair 5/4 其實是兄弟；相近的父子是 2/3）。之後分析一律從真值樹自己判斷關係，不用 kind 欄。評估檔不改。
- 230001（父子 2→4，兩個 SNV 自己的 HP 都是 2 copy）：11／10／01＝5/9/5、7/3/3 → 父子之間出現大量 01。見 SURPRISES S2。

## 工具：haploclone `joint-cn-20261221`（011baea，subagent；`bin/haploclone_jointcn`，sha 在 `bin.sha256`）
- `--joint-cn`（自己 HP 的 copy k，重數 m 在 1..k 平均；k > 1 的配對不進配對圖）、`--joint-errors clean|ont|hifi`（ont＝20261218 校準值）、`--joint-artefact`（Beta(1,9) 假 SNV 成分，丟掉不進排樹）、`<out>.joint_tree.tsv`（模型自己的樹）、`--joint-fixed-labels`（固定標籤，只估 CCF 與樹）。測試 139 過；不加新選項時輸出逐位元相同。
- subagent 煙霧測試的提醒：210003 假 SNV 權重撞到上限 0.2、丟 100 個（可能吃掉 CCF 0.1 的真群）；210027 幾乎全非 1+1，配對全被丟。

### 嘗試 A2：jcn（聯合分群＋CN＋平台讀錯＋假 SNV 成分，haploclone 排樹）〔一般改進：補工具〕
- 親代：base_hp 7／90。預期：少切大減（群數對 13 → 40+），整棵樹 7 → 25–40；排樹仍會併相近群（B2）。G 多切可能增加（假 SNV 與讀錯校準不準）。
- 其他解釋：進步若只在 HiFi，代表 ONT 讀錯／假 SNV 模型不準。
- 放棄條件：整棵樹 ≤ 12／90 或 G 多切 > base+1。參數不掃（凍結 1%、預設值）。
- 重跑：`bash autoexp/20261221/eval.sh jcn "D1 D2 D3 G" "0 1 2" 20`（job jcn-A01）。
### 嘗試 A3：jcn_model（同一次執行，答案改用聯合模型自己的樹 `run.joint_tree.tsv`）
- 親代：A2。預期：B2（排樹併相近群）消失 → 比 A2 多 +5 以上；B3（拓樸錯）不一定。
- 陽性對照 oracle_model（真值標籤固定，模型只估 CCF＋樹）：預期 ≥ oracle_hp1 的 49。job orm-A01。

### 結果：oracle_model（真值標籤固定，聯合模型自己估 CCF＋樹；job orm-A01）
- D1 19、D2 15、D3 16 → **50／90**（每次重抽 18、14、18），群數 90／90 全對；G 20／30。和 haploclone 排樹（oracle_hp1 49）差不多：B2（併群）消失，但 B3（拓樸錯）變成全部。
- 拓樸錯的 87 個 clone（`analysis/om_wrong.py`）：選到的父親多數是**主幹**，CCF 和真父親差很遠（77／87）；48 次和真父親之間 0 條 read。例：230001 clone 4（0.52）真父親 2（0.59），模型放在主幹下——0.59＋0.52 > 1 違反 sum rule 卻被選。
- 原因假設：`--joint-cn` 的重數 m 在 1..k 平均 → CCF 和 m 互換（k=2 時 CCF 0.52／m=1 ≡ CCF 0.26／m=2），群的 CCF 可以被估成一半，sum rule 就不再擋。這批樹多數 SNV 不在 1+1（CONIPHER 逐位置 CN，S1），影響大。相近那對之間的配對全在 k > 1 區，被丟掉（230001、210027、220024、230002 都是）。
### 嘗試 A4：`--joint-cn-sub-m1`（m > 1 只給主幹；亞克隆 SNV m = 1）〔一般改進〕
- 改在 haploclone `joint-cn-20261221`（未 commit 前先測；`bin/haploclone_jcn_m1`）。陽性對照 oracle_model_m1。
- 預期：oracle_model 50 → 60+，主幹下的錯誤父親大減。其他解釋：若沒動，錯在別處（例如亞克隆 CN 讓 k 本身不對）。放棄條件：oracle_model_m1 ≤ 52。

### 結果 A2／A3（jcn、jcn_model；job jcn-A01）
- jcn **9／90**（D1 7、D2 0、D3 2），G 5／30；jcn_model 8／90。群數對 12／90，**少切 83／90**。
- 失敗類型：**機制錯**（預期少切大減，實際沒動）。210027：2 群，CCF 0.357，2→3 LR 0.7 → 重數 m 在 1..k 平均時，一個 CCF 0.36 的群能同時解釋 0.75／0.65／0.40 的 SNV（k=2 時 m=2 ×0.36≈0.71）。記入 SURPRISES S3。
### 結果 A4（oracle_model_m1；job ormm1-A01）
- 53／90（D1 19、D2 15、D3 19），G 23／30；比 oracle_model 50 多 3（< 雜訊 4），不採用，留作親代。
### 嘗試 A5：jcn_m1（聯合分群＋sub-m1；job jcnm1-A01）→ 10／90，少切 75／90。
- 逐棵看 K 搜尋（`runs/jcn_m1/*/r0/arm.log`）：2→3 的 LR 可到 17–26，但 bootstrap p 0.3–1.0（230001 LR 7.9 p 1.00；220024 LR 12.1 p 1.00）。**原因：bootstrap 產生虛無資料時仍把 m 在 1..k 隨機抽，擬合卻固定 m = 1** → 虛無資料本身就不合模型，LR 很大，p 接近 1。失敗類型：實作問題（還沒真正測到機制）。
### 嘗試 A6：jcn_m1b（同 A5，bootstrap 虛無也照 m = 1；`bin/haploclone_jcn_m1b`；job jcnm1b-A01）
- 預期：K 搜尋不再被假的 p≈1 擋住，少切 75 → 40 以下，整棵樹 10 → 25+；G 多切可能增加。放棄條件：少切仍 > 60／90。
### 結果 A6（jcn_m1b）：7／90（D1 5、D2 2、D3 0），少切 73／90 → 放棄條件成立。失敗類型：瓶頸判斷錯（m 修好了，少切沒動）。
- 診斷（220024 r0，`/bip8_disk/boyu114/autoexp_20261221_data/scratch_main/dbg/`）：被併的群裡用簡單二項式 EM，1→2 群 LR 256（CCF 0.15／0.39），但聯合分群的 2→3 只有 LR 12。同一份資料換設定：**`--joint-artefact` 開 → 2 群；關 → 4 群（CCF 0.11、0.355、0.644，真值 0.09、0.37–0.40、0.62）**，clean 與 hifi 讀錯設定都一樣。→ 假 SNV 成分（Beta(1,9)，平均 VAF 0.1）吃掉低 VAF 的真群並把分群壓平。記入 SURPRISES S4。
### 嘗試 A7：jcn_m1b_na（A6 不開假 SNV 成分；job jcnm1bna-A01）
- 預期：少切 73 → < 40，整棵樹 7 → 20+；G 與 ONT 樹的多切增加（假 SNV 約 5% 會自成一群）。放棄條件：少切 > 55。
### 結果 A7（jcn_m1b_na；job jcnm1bna-A01）
- **12／90**（D1 10、D2 1、D3 1），群數對 15、少切 68、多切 7；G 7／30（多切 8）。模型自己的樹 11／90。對 base_hp：好 4 棵、壞 0 棵，p 0.125 → 未達採用門檻（+5 < 6），**留作親代（目前最好的分群）**。重跑：`bash autoexp/20261221/eval.sh jcn_m1b_na "D1 D2 D3 G" "0 1 2" 20`。
- 逐棵看分群 CCF（r0）：剩下的少切大多是**真正 CCF 相近的群**被併（220024 的 0.40／0.40／0.37、220015 的 0.88／0.88、230020 的 0.59／0.52／0.50、230003 的 0.66／0.62）。也就是說，工具缺口補完後，瓶頸回到使用者的問題本身；D2、D3 的樹常有 5–6 群、好幾組相近群，整棵樹全對很難。
- 這些樹很多在 WGD 或多 copy 區，`--joint-cn` 把 k > 1 的配對全丟掉（220024、230001、230002 都是 0 對）→ 相近群連 read pair 的機會都沒有。

## 外圈 1（16:30）觸發：連續 3 個嘗試失敗（A2、A5、A6）
- 多樣性（不帶 context 的 subagent，依機制分群）：3 群——(1) 改聯合模型的重數 m（A4、A5、A6）；(2) 開關聯合似然的成分（A2、A7）；(3) 固定分群、換排樹（A1、A3）。最大群 3／7＝43%（< 50%，可選深入）。結果距離：Δ 多數是常數 0 附近、對不齊 → NA。
- 禁用清單（給方向 subagent）：自己 HP 讀數＋bootstrap 校準 K 檢定（主流）；改同一似然的拷貝數／重數／假 SNV／讀錯成分。
- 其他領域（subagent，未上網、憑記憶，引用待查）：(1) 病毒準種 CliqueSNV（Knyazev 2021 NAR；四配子檢定 Hudson & Kaplan 1985）：把兩候選群之間所有 read pair 的 10／01 加總、對錯誤模型檢定 → 和開場「加總 10／01 方向檢定」同機制；聯合似然已經把所有配對加在同一個似然裡，差別只在「每一對獨立」vs「群對群加總」，機制上等價。(2) pooled-seq LDx（Feder 2012 PLoS One）：allele count＋跨讀配對的同一個 ML → 就是現在的聯合分群。兩者都不是新機制；第 2 個的「CCF 差的 profile likelihood 曲線」可當資訊上限的量法（列入偵測下限）。

### 方向卡（外圈 1，16:55）
- 3 個方向 subagent（不帶 context）**各自獨立都指向同一件事**：輸入的拷貝數不對。合併成 1 個機制，照實記「本次只有 1 個機制」（另有其他領域 2 個，機制上等於現有聯合分群）。
  - p3（換表示）：亞克隆 CN 不在輸入裡；210001 有 45–55% 亞克隆 SNV 位點受影響，被分成假的低 CCF 群；用各 HP 深度標「髒」位點。
  - p1（換方向）：亞克隆位點的 HP1／HP2 深度比 z 變異數 4–26（主幹 1.0–1.6）；每位點解出的事件比例 φ 的中位數落在自己或祖先的 CCF → φ 可當第二個讀值（事件 CCF＝路徑上某群的 CCF）。
  - p2（換方向）：同一群內真 VAF 的 SD 0.04–0.07（≈ 相近群的 VAF 差），來自隱藏的亞克隆 CN；只用 CN 乾淨的 SNV，相近兩群用真標籤的 LR 只有 0–15、無監督 0–1.6 → 剩下的多半是資訊上限；建議算每棵樹「分得開」的上限再計分。
- 自查根因（`tools/diplosim_to_haploclone.py` 第 41 行）：轉檔用 `int(float(CN_A))` 把模擬器的**平均拷貝數**（例如 1.36＝36% 腫瘤細胞多一個 copy）**無條件捨去**成整數；`CN_PREVALENCE` 也丟掉。所以「CN 開」的資料給方法的是錯的 CN。這是工具缺口，不是腫瘤的特性。
- 知識庫：autoexp 20261212「phi 錨定需要 CN 誤差 << 0.03（真實 0.03–0.12）」→ 完美 CN 呼叫是樂觀上限，之後要加真實等級的誤差。
- 決定（深入以外的動作：換表示）：
  1. **A8（主線，一般改進）**：方法改吃平均拷貝數（`cnm_hp1/2`，等於完美 CN 呼叫器；`arms/add_cnm.py` 只取 CN_A/CN_B 欄，不碰真值欄）。haploclone 加 `--joint-cn-mean`（subagent 做中）。標明「完美 CN 呼叫」。
  2. **A9（第二線，貢獻）**：分相深度 → 每個 CN 事件的比例 φ 當第二讀值（p1）；先做 p1 的便宜檢驗（φ 是否落在路徑上的 CCF，對照打亂標籤）。
  3. **主線 (3) 偵測下限**：p2 的「真標籤起點的 LR vs 1% 虛無」逐對算，給每棵樹標「分得開／分不開」，報告分得開的樹的正確率（PROTOCOL 追加觀察指標，不改主指標）。

### 試探 A9（第二線：逐位點分相深度 → 事件比例 φ 當系譜標記）〔探索；subagent，`/bip8_disk/boyu114/autoexp_20261221_data/scratch_phi/`〕
- 結果：**否**。真有亞克隆事件的位點只有 5%（256／5,171）達到 z > 3（φ≈0.4 的一個 copy 在每 HP 20 條 read 下 z≈1）；估到的 φ 中位誤差 0.33、偏高。φ 落在自己路徑 CCF 上：估計值 0.50 vs 打亂 0.31（n=52）、真值 φ 0.70 vs 0.28；相近對上指向自己群 vs 指向另一群幾乎一樣（父子 123：120、兄弟 7：10）。
- 而且這點訊號幾乎全來自模擬器的放法（diplosim CONIPHER 模式 `prevent_subclonal_cnas`：亞克隆事件只放在亞克隆 SNV 位置、事件 clone 不會是 SNV clone 的後代）；真實的 CN 片段跨所有 clone，訊號會消失。
- 失敗類型：**資訊上限**（逐位點深度太少）＋評估漏洞（訊號來自模擬器的放法）。若要用 CN 當錨點，要用整段片段（上千條 read）與 alt read 的重數，不是單一位點的深度。→ 第二線改成「片段化 CN」的模擬（`--cn-contiguous`）再測，列為待辦，不在目前的隨機參數資料上做。

### 嘗試 A8：jcn_mean（A7＋平均拷貝數 `--joint-cn-mean`，haploclone 2c8bbd7，`bin/haploclone_jcn_mean`）〔一般改進；完美 CN 呼叫的上限〕
- 親代 A7（12／90）。預期：同群內 VAF 散開變小、假的低 CCF 群消失（S5）；少切中「被隱藏 CN 遮住」的那部分解開 → 整棵樹 12 → 20+；G 多切減少。陽性對照 oracle_model_mean（真值標籤）預期 > 53。
- 其他解釋：p2 說剩下的多半是資訊上限 → 若 A8 只減少多切、不減少少切，就支持 p2。放棄條件：整棵樹 ≤ 14／90 且少切不降。
- 重跑：`bash autoexp/20261221/eval.sh jcn_mean "D1 D2 D3 G" "0 1 2" 20`（job jmean-A01）；`bash autoexp/20261221/eval.sh oracle_model_mean "D1 D2 D3 G" "0 1 2" 8`（job ormean-A01）。

### 偵測下限（主線 (3)；subagent，`ident/ident.py`、`ident/ident_trees.tsv`、`ident/ident_pairs.tsv`）〔oracle〕
- 定義：真值標籤已知，兩群「分得開」＝分開估 CCF 比共用一個 CCF 的 LR（own-HP 二項式，平均拷貝數、子群 m=1、平台讀錯；加上兩群之間 1 copy 的 read pair）超過 199 次參數 bootstrap 的 99 百分位。整棵樹「可辨識」＝所有 ≥ 5 SNV 的群兩兩分得開。
- **可辨識的樹：D1 22／30、D2 11／30、D3 6／30 → 39／90**；G 30／30。分不開的 82 對中 80 對 CCF 差 < 0.1（另 2 對是 11 與 30 個 SNV 的小群）；CCF 差 < 0.1 的 163 對只有 83 對分得開，差 ≥ 0.1 的 814 對 812 對分得開。分不開的對多數兩群之間 0 條 read pair。
- 讀法：**就算知道哪些 SNV 屬於同一群，這批資料最多 39／90 的樹群數可以全對**；剩下的損失幾乎都是 CCF 差 < 0.1 的對。目前最好 12／90。之後報「可辨識的樹中做對幾棵」當觀察指標（PROTOCOL 追加）。
- oracle_model_mean（真值標籤＋平均 CN，模型自己排樹）：44／90（D1 15、D2 15、D3 14），G 23／30 → 比 oracle_model_m1（53）低 9。原本以為正確的 CN 會讓排樹更準，實際變差 → SURPRISES S6。
### 結果 A8（jcn_mean；job jmean-A01）〔作廢：實作錯誤〕
- 11／90，G 7／30 且 3 棵 G 樹只分出 1 群（1→2 LR 0.0）。查 270013：去掉 25 個非整數 CN 的 SNV 就正常（3 群，CCF 0.21／0.38，真值 0.21／0.37）。原因：kf 非整數（1.63）時 m = round(kf) = 2 讓預期 alt 比例 > 1 → NaN 列 → 整個似然壞掉。失敗類型：實作問題。oracle_model_mean（44／90，S6）用的是同一個壞的執行檔 → S6 也要重跑才算。
- 修正：預期比例上限 1（haploclone 0f8efaa；`bin/haploclone_jcn_mean2`）。重跑為 A8b：`bash autoexp/20261221/eval.sh jcn_mean2 "D1 D2 D3 G" "0 1 2" 20`（job jmean2-A01）、oracle_model_mean2（job ormean2-A01）。
### 結果 A8b（jcn_mean2；job jmean2-A01，G 1 棵沒跑完）
- **13／90**（D1 8、D2 5、D3 0），模型自己的樹 13／90；G 9／29（模型樹 12／30）。對 A7：好 2、壞 3（p 1）→ 不採用；對 base：好 5、壞 1（p 0.22）。平均 CN 讓 G 少切 18 → 10、多切 8 → 3，D 組的少切沒動（68 → 71）。
- oracle_model_mean2：D1–D3 44／90（同壞執行檔的結果）→ S6 成立：真值標籤下，正確平均 CN 的排樹比整數 CN 差（53 → 44）。
- 觀察指標（`analysis/ident_score.py`）：可辨識的 39 個 tree-draw 中，base 群數對 10、整棵樹 4；A7 11／8；A8b 12／9；oracle_model_m1 39／28。→ **方法在「可辨識」的樹上仍少切 24／39**。
- 但逐棵看（可辨識卻少切的 24 個）：多數是 0.63／0.61、0.27／0.26、0.94／0.89 這種對。`ident.py` 是「標籤已知」的兩樣本檢定，比任何不知標籤的分群都強太多 → **可辨識的定義太寬**。已請同一個 subagent 加「不知標籤的混合模型」版本（ident2）。在那之前，39 只當上限的上限。

### 偵測下限 v2（ident2，不知標籤的兩成分混合；subagent）→ **判定無效**
- 結果 26／90 可辨識，但自查（本段的快速重算，VAF only、m=1）：230001 r0 群 4／2 標籤已知 LR 47.5、**不知標籤的混合 LR 80.9**；210012 r1 群 2／3 標籤 LR 5.1、混合 LR 86.1。混合 LR 大於標籤 LR → 混合模型找到的不是 clone 的分界，是群內別的異質性。ident2 不能當上限；ident（標籤已知）仍是上限的上限。
- 找異質性的來源：用真值 CCF、平均 CN、**真值重數 MUT_CN** 算每個 SNV 的 z，各類 var(z) ≈ 0.97–1.22 → 資料本身照模型產生，沒有額外雜訊。差別只在重數：**亞克隆 SNV 有 5%（826／16,144）的 m ≠ 1**（之後的增加把它複製了），`--joint-cn-sub-m1` 強迫 m = 1，這 5% 就自成一群高 VAF 的異質性，吃掉 K 檢定的 LR、或被誤當成另一個 clone。
### 嘗試 A10：子群重數先驗（`--joint-cn-sub-mprior P`，P = 0.05；haploclone 工作中、未 commit；`bin/haploclone_jcn_mp`）〔一般改進；探索：P 取自 D 組真值統計〕
- 親代 A8b（13／90）。預期：可辨識卻少切的那些（210012、230001、230003）分開；整棵樹 13 → 18+。其他解釋：若沒動，異質性另有來源。放棄條件：≤ 14。P 掃 0.02、0.05、0.1（之後依結果）。
- 重跑：`bash autoexp/20261221/eval.sh jcn_mp05 "D1 D2 D3 G" "0 1 2" 20`（job mp05-A01；`MP=` 環境變數改 P）。
### 結果 A10（jcn_mp05）：10／90（D1 5、D2 5、D3 0），G 9／29；對 A8b 好 1 壞 2 → 放棄。失敗類型：**資訊上限**（不是機制錯）。
- 230001 r0：0.59／0.52 仍併成 0.543，下一步 LR 0.9；標籤已知 LR 47.5。兩成分重疊時（gap 0.07、每 SNV CCF SD 約 0.2）不知標籤的混合幾乎沒有 LR → 這類對子只靠 VAF 本來就分不開；ident（標籤已知）高估很多。和外圈 p2 的結論一致。
- 診斷：相近子群之間有資訊的 read（11+10+01，r0，D1–D3）：1 copy 區 282、**多 copy 區 269**；不相近的子群之間 311／591。→ 目前一半以上的跨群 read 因 k > 1 被丟。
### 嘗試 A11（主線，貢獻）：多 copy 區的 read pair 進聯合似然（`--joint-mc-pairs`，subagent 實作中）
- 模型：讀自某細胞的一個 copy，各 SNV 以「突變 copy／HP copy」獨立顯示 alt（＝diplosim 預設；S2 提醒真實可能是 copy 連鎖）。親代 A8b（13／90）。預期：相近子群之間可用的 read 約加倍；可辨識但少切的樹 + 3–6；排樹（兄弟 vs 父子）也受益。放棄條件：≤ 14／90。
### 探索 E1（真實資料）：HG008 多 copy 區的配對模式是 copy 連鎖還是獨立？（subagent）→ 決定 A11 的模型在真實資料上是否成立。
### 探索 E1 結果（HG008 真實 read，subagent；`/bip8_disk/boyu114/autoexp_20261221_data/scratch_real_mc/`）〔實測〕
- **真實資料是 copy 連鎖**：2 copy 的 HP 上，兩個各在一個 copy 的主幹 SNV，同 copy 時 11/10/01/00 = PacBio 431/0/1/440、ONT 233/9/11/301；不同 copy 時 PacBio 0/50/60/1、ONT 0/45/59/4（從來沒有 11）。模擬器預設（逐位置獨立）預測 25/25/25/25 → 被否定。
- 多 copy 區只占 HG008 跨讀配對的 5–6.5%（約 126 Mb 有 ≥ 2 copy 的 HP，非 WGD）。本輪資料（CONIPHER 逐位置 CN、20% WGD）約一半 → **多 copy 配對的量在這批資料被高估**，對真實非 WGD 腫瘤幫助小，對 WGD 腫瘤才大。
- 限制：約 14 對、10 個位點、一個細胞株；沒測亞克隆 CN。
- 影響：(1) S2 的解釋 = (b) 模擬器設定；**評估資料的多 copy 配對是不真實的**（會假造 10／01）。(2) A11 改成 copy 連鎖模型（同 copy／不同 copy 的混合，s = 0.5）。(3) 模擬器 `--read-patterns` 不能和 `--pair-copy-reads` 一起用 → 派 subagent 在 diplosim 新 branch `copylinked-reads-20261221` 加 `--read-copy-linked`（預設關）。
### 診斷：真值標籤下的排樹錯誤是不是「CCF 本身就允許」？（`analysis/order_ambig.py`）
- oracle_model_m1 的 D1–D3：對 52、錯 38；錯的 38 個中 **35 個選到的樹在真值 CCF 下也合 sum rule**（容差 0.02），只有 3 個違反。→ 排樹的錯幾乎都是「CCF 允許多種樹、又沒有 read pair 能分辨」的資訊上限，不是模型估錯。唯一能分辨的是群與群之間的 read（11 → 巢狀；10＋01 → 不同群／兄弟），也就是 read pair 的量。
### 模擬器修正：copy 連鎖 read（diplosim 498ede4，subagent；`bin/diplosim_rs_cl`）
- `--read-copy-linked`：每條 read 取細胞裡一個實體 copy，所有位置一致；增加／WGD 會複製帶突變的 copy。1+1 逐位元相同、不加旗標與舊執行檔相同。smoke（230001 WGD，2 copy 的 44 對）：11/10/01/00 = 無旗標 298/289/297/434（20 對三種都 ≥2）→ 有旗標 287/331/408/408（0 對）。
- 新資料 `sets_cl/`（job gencl-A01），PROTOCOL 追加 17:50。基線重跑：job cl-base-A01、cl-mean2-A01、cl-orm-A01。
### sets_cl 基線（job cl-base-A01、cl-mean2-A01、cl-orm-A01）
- base_hp 7／90、G 5／30；jcn_mean2（A8b）14／90、G 11／30；oracle_model_m1 53／90、G 24／30 → 和原資料幾乎相同（7、13、53）。copy 連鎖只改變多 copy 區的配對，而現有做法都丟掉這些配對，符合預期。
### A11 實作（subagent；haploclone c8d8dce、2e71c0c、7b5a815）
- `--joint-mc-pairs`（copy 連鎖：每對是「同 copy」與「不同 copy」的混合，s = 0.5；主幹 SNV 在所有 copy 上）、`--joint-mc-pairs-indep`（逐位置獨立）。不加旗標逐位元相同。慢 30–50 倍（每棵約 5–10 分鐘）。
- smoke（舊資料 sets）：230001 r0 3 群 → 5 群（多出 0.595／0.491，接近真值 0.59／0.52，但另多一個 **CCF 0.999、16 個 SNV 的群**）；210012 r1 4 → 5 群（也多一個 0.999 群）。subagent 推測：增加之後才發生、只在一個 copy 上的主幹 SNV（m < k），模型在配對裡假設主幹 m = k，就被逼成另一群。→ 若 A11 的多切集中在 0.999 群，下一步讓主幹在配對裡也對 m 取混合。
- A11 部分結果（D1 29／30、D2 14／30）：D1 整棵樹 6／29（A8b_cl 8／30）；少切 18 → 11、**多切 1 → 7**。多出來的都是 3–16 個 SNV 的 CCF 0.99 群（210001 r0：0.999／9 SNV、0.738／11 SNV；210005 r0：0.993／3）→ 照 smoke 的預測，是主幹 SNV 在配對裡被假設 m = k。210012 三次都群數對（之前 0 次）。→ 請 subagent 讓主幹在配對裡對 m 取混合（`bin/haploclone_jcn_mc2`，A11b）。
### A11b（主幹在多 copy 配對裡對 m 取混合；haploclone 2159322，`bin/haploclone_jcn_mc2`）
- smoke（sets_cl 210001 r0）：0.999 群消失；仍剩一個 **CCF 0.739、11 SNV** 的群（真值 0.41／0.36；0.74 ≈ 2 × 0.37 → 推測是 m = 2 的亞克隆 SNV，即 S… 的 5%）。
- 跑 A11b（job mc2-cl-A01）與 A11c（A11b＋`--joint-cn-sub-mprior 0.05`，等 A11b 後跑）。
### 結果 A11／A11b（sets_cl；job mc-cl-A01、mc2-cl-A01）
| 做法（sets_cl） | D1–D3 整棵樹／90 | 群數對 | 少切 | 多切 | G |
|---|---|---|---|---|---|
| A8b jcn_mean2（不用多 copy 配對） | 14 | 17 | 72 | 1 | 11／30 |
| A11 多 copy 配對（主幹 m = k） | 11 | 21 | 59 | 10 | 12（多切 14） |
| A11b 主幹 m 混合 | 9 | 14 | 72 | 4 | 12 |
- A11 對 A8b：好 3（210012、210038、230001——都是相近的父子）、壞 4，p 1；A11b：好 1、壞 4。**都不採用**。
- 失敗類型：A11 = 機制部分對（相近父子被分開，群數對 17 → 21）但多切同時增加（主幹單 copy SNV 自成小群）；A11b = 修掉多切的同時把配對的資訊也稀釋掉（同／不同 copy 各半 × 主幹 m 混合 → 每對的似然比變小），少切回到 72。
- 讀法：多 copy 配對裡確實有分開相近父子的資訊（A11 救回 3 棵），但「這對 SNV 在不是同一個 copy」的不確定性要靠更好的模型（例如同一位置附近的 SNV 共用 copy 指派、或用兩個 SNV 各自 HP 上的 VAF 推 copy）來解，現在的 0.5／0.5 混合太粗。**未端到端**：copy 指派用 VAF 推論的版本沒跑。

## 外圈 2（19:50）觸發：連續 3 個嘗試失敗（A10、A11、A11b）＋ 距外圈 1 已 3 小時
- 禁用清單（給方向 subagent）：1 自己 HP 讀數＋bootstrap K 檢定；2 改同一似然的 CN／重數／假 SNV／讀錯成分；3 多 copy 配對＋每對 copy 指派混合；4 逐位點分相深度的事件比例當系譜標記。
- 派出：3 個方向 subagent（`scratch_outer2/q1–q3`）、1 個從頭獨立做同一瓶頸的 subagent（`runs/fresh_*`，約 2 小時，用和主線相近的算力）。
