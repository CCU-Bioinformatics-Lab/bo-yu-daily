# autoexp 過程紀錄

每個嘗試先登記假設卡再跑（預期、其他解釋、放棄條件、要掃的參數範圍；看過資料才想到的標「探索」），跑完補結果與決定。
外圈寫方向卡：動作（深入／換表示／相鄰問題／換方向）、候選與取捨理由、連回哪幾條意外、知識庫查到什麼（附路徑，沒有寫「知識庫無」）、多樣性（群數、最大一群佔比、禁用清單）、走哪一軌。
新機制試探：0 個；試探時間 0；升級後時間 0

## 目前瓶頸（診斷改變時更新，舊的劃掉留著；留 2～3 個競爭假設）
- 卡住指標的資料：pilot（暫定雜訊）全對 12 → 8／20；9 棵有假 SNV 自成的 clone；假 SNV 全進 clone。
- 競爭假設：(H1) 假 SNV 自成低 CCF clone → 群數多 1（HP 可救的前提是假 SNV 的 alt 跨 HP）；(H2) 假 SNV 混進真 clone、拉偏 CCF → 排樹錯；(H3) 真實假 SNV 大多單一 HP、VAF 中等（意外 1、2）→ HP 幾乎沒有可救的。
- 中間量：每棵樹假 SNV 自成 clone 的次數（spur）、假 SNV 進 clone 數、真 SNV 被判離群數（`score_noise.py`）。
- 對症但被擋住的做法：無（haploclone、diplosim 可開 branch）。

## 2026-12-13

### 12:52 開始
- branch `autoexp/20261213`，tag `autoexp-start-20261213`（起點 ef30eabf）。機器 112 核、負載約 9。
- bin：diplosim main d3e4d2c（c62f6ee9）、haploclone main 4f85f67（df081303），在 `/bip8_disk/boyu114/autoexp_20261213_data/bin/`。
- 刪檔：含 `rm -rf` 的 job 指令被安全檢查擋 → 中間檔不刪（每個 haploclone run 約 1 MB），收尾時列給使用者。
- 基線雜訊 job：`job run base -- bash -c 'bash autoexp/20261213/base/run.sh clean; bash autoexp/20261213/base/run.sh ont --noise-profile ont'`（調參組 120 單位 × clean／暫定 ont × seed 1 4 5）。
- 校準第一步（`calib/hg008_tn.py`，既有 HG008 每 HP 讀數表）：見意外 1、2。HG008 ClairS T/N 1+1 區：假／真 0.153；假 SNV 有分相 alt 的 466 個中 alt 跨兩 HP 92（20%）；VAF < 0.2 的假 SNV 104 個（有分相 alt 35 個，跨 HP 2）。

### 13:20 嘗試 M1：分群前逐 SNV 過濾（主流 HP 似然比 vs 只看總讀數）
- 假設卡：預期在暫定雜訊（假 SNV 75% 跨 HP）上，hplr 濾掉約一半假 SNV（alt 2–3 條的分不出），spur（假 SNV 自成 clone）0.27 → 約 0.1，全對 10 → 13–15；hphard 類似但略少；只看總讀數的 alt3 誤刪低 CCF clone 的真 SNV，全對下降；vafmix 抓不到（s1 試跑 0 個）。oracle 為上限。其他解釋：全對變化也可能來自少了 SNV 讓預先分群改變（看 clean 上的護欄）。放棄條件：hplr 在暫定雜訊上對 hpp 不顯著 → HP 在最有利的設定下都沒用，校準後更不會有。參數：不掃（規則凍結：hphard p 0.001、ε 0.002；alt3 門檻 3；hplr／vafmix 用 EM）。親代：基線 hpp（ont 10／120，clean 18／120）。
- 指令：`job run m1 -- bash -c 'bash autoexp/20261213/m1/run.sh tune/ont oracle hplr hphard alt3 vafmix; bash autoexp/20261213/m1/run.sh tune/clean hplr hphard alt3'`；評分 `python3 autoexp/20261213/agg.py <set> hpp <arm>`。
- **13:33 結果（暫定 ont，調參組 120，多數決全對；`agg.py tune/ont hpp <arm>`）：** hpp 10；oracle 16（7:1，p 0.07）；hplr 11（2:1，p 1；濾掉假 SNV 28.2／50、真 SNV 0.7）；hphard 12（2:0）；alt3 10（5:5；誤刪真 SNV 87.5）；vafmix 10（EM 塌成 0 個假 SNV）。spur：hpp 0.27 → hplr 0.16、oracle 0。
- 中間量照預期動（假 SNV 進 clone 50 → 22），但指標幾乎不動 → 剩下 22 個（alt 少、碰巧單 HP）仍足以弄壞樹；真值上限也只有 +6。
- **決定：** 碰到放棄條件（hplr 在對 HP 最有利的設定下對 hpp 不顯著）。主流做法（HP 似然比 → 逐 SNV 離群）不採用。校準雜訊（cal_tn）的同組比較在 q1 照跑，當作真實情境下的數字。
- 13:25 探索線完成（`explore/REPORT.md`）→ 意外 5、6。SURPRISES 累積 6 條未處理 → 觸發外圈 1。

### 13:40 外圈 1 方向卡
- 觸發：SURPRISES 7 條未處理（≥ 3）。
- 主動找意外：極端單位 = 留在 clone 的假 SNV（意外 7：91% 混進真 clone、alt 2–10 都有）；殘差 = 真值過濾上限 16 vs 無雜訊 18（過濾本身也動了樹）；沒用到的資料 = read 層特徵、位置成簇（意外 5、6）；對比探勘 = `explore/REPORT.md`。
- 多樣性：目前只有 1 個嘗試（M1，5 個比較組同一機制：逐 SNV 過濾）→ 1 群、佔 100%；禁用清單 = 1. 逐 SNV 單倍型一致性分數。地形：筆數不足，不估。從頭重做的 subagent：本輪還沒做（之後做）。
- 方向 subagent（`outer_1/direction.md`）：動作 = 換表示。候選 1 read 層非 HP 特徵（意外 6、1）；候選 2 用共現把成簇的假 SNV 收成一個單位（意外 5、7、3）；候選 3 逐 SNV 離群移到分群前（意外 3）。
- 跨領域（`outer_1/borrow.md`）：區段共用好／壞標籤的混合模型（Hogg 2010）；real/bogus 分類器當先驗（ZTF braai、HDplot）。
- 知識庫：cis 聚集（真 SNV 成簇）diplosim 已有 `--cis-cluster-frac`，12-10 消融對建樹沒有可重現影響（`research/findings.md` Q4 12-11）；成簇假 SNV、旁系同源 → 知識庫無；共現 → Q7（配對只改樹形、不改分群）。
- 取捨：候選 2 排第一（直接是 long read 特徵：同 read 共現，正是研究問題；和跨領域做法一同構＝區段共用標籤）；候選 1 第二（read 末端、錯配率是 long read 的 read 層特徵，但要模擬器輸出新欄位，成本高）；候選 3 排最後（和 M1 的 vafmix 同類：只看深度的背景成分已失敗，條件沒變）。
- 評估漏洞（寫在前面）：模擬裡真 SNV 均勻散布（每 Mb 5 個），「成簇」在模擬上會白拿分；要先量真實的真 SNV 成簇程度（HG008 真 SNV 19% 在 10 kb 內有鄰居），模擬時真 SNV 用 `--cis-cluster-frac` 對上。
- 走探索軌：試探 P1（HG008，候選 2 的前提）：相鄰 call 配對的 alt–alt 共現，假–假 vs 真–真 vs 假–真。

### 13:58 試探 P1 結果（候選 2 的前提）
- `outer_1/cooc_probe.py` → HG008 1+1 相鄰 call（≤ 20 kb）配對：假–假 618、真–真 596、假–真 7；alt–alt Jaccard 中位 1.0／1.0，≥ 0.8 的比例 0.95／0.69。真 SNV 鄰居也高度連鎖（同 HP 的克隆突變）→ 共現收區塊會誤收真 SNV（放棄條件「誤收 > 5%」成立）。候選 2 不做；有用的是「成簇」本身（假–真幾乎不相鄰）。

### 13:58 嘗試 M2（探索軌，新機制：真實資料上的過濾效果轉移到模擬）
- 做法：五條凍結規則（`m2/real_filters.py` 開頭，看樹前定）在 HG008 真實位點量「假 SNV 留下多少、真 SNV 誤刪多少」（`m2/real_filters.txt`）；每條規則留下的假 SNV 做成抽樣表（數量 = 0.153 × 留下比例），真 SNV 依誤刪率隨機丟掉，重跑調參組。
- 真實結果（已出）：HP 規則只濾 5% 假 SNV（VAF < 0.2 的 0%）；read 末端 78%、錯配 57%、成簇 96%、正常樣本 68%；long read read 層組合（HP 或末端或錯配）83%（97%），誤刪真 8%。
- 假設卡：預期 hp ≈ cal_tn 基線 7；dens 接近 oracle；lr、end 介於中間（剩 25–34 個假 SNV／1000）。其他解釋：真 SNV 隨機丟 4–8% 本身可能改變樹（低 SNV clone 掉光）；用 oracle（cal_tn m1）與無雜訊 18 夾住。放棄條件：無（量測）。參數：規則凍結，不掃。親代：cal_tn hpp 7／120。
- 限制：真實假 SNV 表只來自 HG008 的約 42 個區；真 SNV 誤刪率用 HG008 真 SNV 的 VAF 分層加權、在模擬中當隨機丟。
- 指令：`job run m2 -- bash autoexp/20261213/queue3.sh`（依序 hp end div dens norm lr all）。

### 14:25 獨立驗證 1（`verify_1/REPORT.md`）
- 數字重算一致（HP 5.0%、end 77.8%、dens 95.9%，誤刪真 0.5%／4.1%／4.1%）。**措辭修正**：HP 濾得少，原因是檢定力與分相失效，不是 HP 本質沒用：29% 假 SNV 沒有分相 alt；VAF < 0.2 的 104 個中 69 個沒有分相 alt、89 個分相 alt < 5（「0%」是檢定力為零）；旁系同源區 HP 標籤等於 alt 所在那份序列。以 42 個區為單位：HP 17%、end 60%、dens 50%（dens 的 96% 由最大幾區撐起）；HP 5% 的區 bootstrap 95% CI 1.9–13%。順序 HP < end、dens 不變。
- 影響 M2：M2 用位點層的留下比例（dens 0.6% 假 SNV），以區為單位時 dens 只濾一半 → M2 的 dens 臂是樂觀上限；結論改以 end（區層 60%）為較穩的代表，並報這個差距。
- 另：區內有 449 個不在 HP 表（拷貝數不明）的假 SNV → 校準的假／真 0.153 可能偏低。

### 14:45 結果：校準雜訊 cal_tn 上的 M1 與 M2（調參組 120，多數決全對）
- M1（模擬端逐 SNV 過濾）：hpp 7；oracle 16（9:0，p 0.004）；hplr 6（0:1）；hphard 5（0:2）；alt3 7；vafmix 7。HP 過濾在校準雜訊上濾不到假 SNV（進 clone 153 → 151／147）——和真實資料一致（真實的假 SNV 大多單一 HP）。
- M2（真實濾除率套回模擬，對 cal_tn 配對）：m2_hp 8（3:2）；m2_end 10（6:3，p 0.51；p0.7／K3 2 → 0）；m2_lr 13（7:1，p 0.07）；m2_dens 13（7:1，p 0.07；spur 0.54 → 0.09）。都達到「多 ≥ 3 棵」但 p 未 < 0.05；離 oracle 16 還有 3 棵。
- 解讀：真實情境下，HP 對假 SNV 幾乎沒用；read 層／位置特徵能救回約一半的差距（7 → 13 vs 上限 16）。剩下 25–34 個／1000 的假 SNV 仍讓約 30% 的樹多出假 clone（m2_end spur 0.29）。
- 決定：保留組照 14:28 追加判定（m2_end、m2_hp vs cal_tn）；lr、dens 不在保留組判定（調參組也未過 p），結論只寫「調參組方向一致」。

### 14:47 從頭做（skill 要求的每次一次；`scratch/REPORT.md`）
- 不帶 context 的 subagent 在 HG008 逐位點表上自己設計過濾器（區為單位的巢狀 CV、誤刪真 ≤ 5% 加權）：全部特徵 99%（區平均 91%）；只用 read 層 87–92%（80%）；只用 nb10k 96%（50%）；**只用 HP 欄位 40–45%（62–67%）**。贏過主線凍結的 HP 規則（5%）——主線的 HP 規則只看「跨兩條 HP」，漏了「alt 沒被分相」這個訊號（意外 8）。
- 警告（子代理自己指出）：模型以 VAF 為主，低 VAF 真 SNV 被刪 50–80%（只有 10 個，加權佔 0.2%）；TP 區和 FP 區幾乎不重疊（1016 個 TP 區只有 8 個有 FP），區層特徵可能在認區。
- 主線卡在局部：HP 的價值被定義成「跨 HP」太窄。下一步若有時間：把「未分相 alt 比例」當 HP 特徵；但模擬端沒有未分相 read（使用者 11-06 決定移除）→ 列為需要使用者決定。

### 14:52 嘗試 M3（探索軌，意外 8：分相失敗當 HP 特徵；M2 的轉移法）
- 規則（看樹前凍結，`m2/real_filters.py` unph）：alt ≥ 2 且 ≥ 一半的 alt read 未分相 → 濾掉；hpu = HP 跨相 或 unph。真實 HG008：unph 濾 36% 假 SNV（VAF < 0.2：80%），誤刪真 17.6%；hpu 41%（80%），誤刪 18.1%。
- 假設卡：預期 unph 比 m2_hp（8）好，但真 SNV 隨機丟 18% 會傷低 SNV 數 clone，整體 ≈ 9–11；若 ≥ m2_end（10）代表「分相失敗」是和 read 末端同級的 long read 訊號。其他解釋：真 SNV 在模擬是隨機丟，真實裡未分相的真 SNV 偏低深度區，不一定隨機。放棄條件：≤ cal_tn 7。親代：m2_hp 8。
- 指令：`job run q5 -- bash autoexp/20261213/queue5.sh`。

### 15:15 相容集合評分（使用者的評分；`compat_noise.py`、`compat_tune.txt`）
- 調參組 120：cal_tn 42、clean 39、m2_hp 39、m2_end 47、m2_lr 47、m2_dens 41（都 p > 0.5）。這個評分在這裡對雜訊不敏感（無雜訊反而較低）：假 SNV 自成的 clone 補上 K = 4／5 本來就少切的群數 → 群數「對」得矇。結論以整棵全對為準，相容集合並列。
- 方向分布（不帶 context 的 subagent 讀 LOG）：2 群；A「分群前逐 SNV 過濾」M1、M2、M3、從頭做 = 4（80%）；B「共現收區塊」P1 = 1（前提被推翻）。外圈 1 選換表示，但 P1 否掉後退回 A → 沒帶來新機制。地形：全是基線直接衍生的一代，算不出相關。

### 15:24 保留組結果（14:28 追加判定；`hold/score.txt`；240 單位，只用一次）
- cal_tn 8／240（spur 0.57）；m2_hp 8（3:3，p 1）；**m2_end 17（11:2，p 0.023）**，各格都不減（p1.0/K3 3 → 10）。→ 依判定成立：「真實 read 末端過濾的濾除率下，樹變好」；HP 規則沒有效果。
- 相容集合：cal_tn 68、m2_hp 58（21:31）、m2_end 74（34:28），都不顯著（這個評分在雜訊下會因假 clone 矇對群數，見 15:15）。
- 下一步：獨立驗證保留組數字；等 M3（分相失敗過濾）。

### 15:27 獨立驗證 2（`verify_2/REPORT.md`）：保留組數字成立
- 自寫評分重算一致（8／8／17；m2_end vs cal_tn 11:2 p 0.0225；m2_end vs m2_hp 10:1 p 0.012）；三組同一批樹、真 SNV 讀數逐列相同；增益來自假 clone 減少（11 棵翻正中 9 棵原本多 1–2 群），不是樹變簡單；8／11 在 p1.0／K3；K5 全 0。限制：結論以「HG008 濾除率能搬到其他資料」為前提。

### 15:42 M3 結果（調參組 120；`agg.py`）
- m2_unph 7（vs cal_tn 3:3，vs m2_hp 1:2）；spur 0.54 → 0.36，但真 SNV 隨機誤刪 17.6% 抵掉增益。碰到放棄條件（≤ 7）。「未分相」訊號在真實資料上能分低 VAF 假 SNV，但凍結規則的誤刪太高；若要用，要和其他特徵合用（從頭做的分類器在誤刪 5% 下 HP 欄位 40–45%）。
- 停掉 q5（hpu ≈ unph、div 次要）與 q6，改跑 q7 = tumor-only（cal_to）基線＋oracle＋hphard，不等待。

### 16:27 tumor-only（cal_to，假／真 1.81，HG008 ClairS-TO 讀數率表）
- 調參組 120：hpp 0（spur 1.92）；oracle 16（16:0，p 3e-5）；hphard 0（假 SNV 進 clone 1810 → 1764）。HP 對 tumor-only 的假 SNV 也無效（88% 單一 HP、多像生殖系）。

### 16:28 收尾
- 考慮過但不做（時間 < 35 分）：m2 的 div／norm／all／hpu 臂（同機制、次要）；tumor-only 的 read 層轉移（要先在 ClairS-TO 假 SNV 上量 read 特徵）；模擬器成簇假 SNV（大膽點子，要新程式）。
