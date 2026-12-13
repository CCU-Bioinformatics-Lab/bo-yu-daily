# 評估規則（2026-12-13 13:15 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 模擬：diplosim（`<資料夾>/bin/diplosim_main`，校準後換成雜訊 branch 的凍結 bin，追加記 md5）`--n-clones K --n-snv 1000 --coverage 40 --min/max-tumour-purity P --read-length 20000 --snvs-per-mb 5 --seed s`＋雜訊設定；轉檔 `tools/diplosim_to_haploclone.py`。
- 重建：haploclone main `4f85f67` `--hp-mode base --pairs --hp-data --segments run -d binomial -b 1000 -n 3000 --num-chains 4 --seed {1,4,5}` → `map`。
- 評分：`score_noise.py` 的 `score()`：離群 SNV 不計；多數為假 SNV 的推論 clone 算多出來的 clone；群數對、一對一、整棵樹全對；另報假 SNV 進入 clone 的數目、真 SNV 被判離群的數目。相容集合評分沿用 `autoexp/20261212b/compat.py` 的做法（只用真 SNV 與非假的群算 CCF）。

## 怎麼判斷一個做法有用
- 主指標：整棵樹全對（每棵樹以 seed 1／4／5 中 ≥ 2 個全對算對）；相容集合並列報告，結論分開寫。
- 雜訊（`base/run.sh`、`agg.py`）：調參組 120 單位基線 hpp，seed 1／4／5 全對：無雜訊 17／18／17（多數決 18）；暫定 ont 10／10／10（多數決 10）。群數對 39／39／39、46／46／47。seed 間全距 ≤ 1。
- **基線天花板**：無雜訊時 K = 4／5 幾乎全錯（全對 p1.0：K3 12、K4 2、K5 0；p0.7：4、0、0），所以差異主要出現在 K = 3；結論分 K 報。
- 採用門檻：調參組多數決全對比對照組多 ≥ 3 棵（> 雜訊全距 1 的兩倍），且配對 McNemar p < 0.05；再到保留組確認（方向相同、p < 0.05）。HP 做法的對照組是「只看總讀數」中最好的一組（不是「不處理」）。
- 護欄：K = 3／4／5、purity 1.0／0.7 分格報；任一格全對減少 > 2 棵不採用；無雜訊資料上不能比不處理差 > 2 棵（做法不能傷乾淨資料）。
- 比較用的切分：
  - 調參組：K = 3、4、5 各 20 棵（seed 1–20、21–40、41–60），purity 1.0 與 0.7 各一份（共 120 單位）。pilot 看過 seed 1–20（K = 3、purity 1.0、暫定雜訊）。
  - 保留組：K = 3、4、5 各 40 棵（seed 1001–1040、1041–1080、1081–1120），purity 1.0 與 0.7；看結果前不用來選做法或參數，只用一次。

## 探索軌（門檻見 skill 的 outer.md）
- 現有分數：主線最佳做法的每棵多數決全對（0／1）與每個 SNV 的離群後驗。
- 調參資料：調參組；真實資料的探勘用 HG008（不和模擬評分混用）。
- 容忍差距 T：3 棵／120（seed 全距 1；一次典型改動（加暫定雜訊）造成 8 棵變化，T 取其約 1／3）。

## EDA 檢查（開場時跑，寫結果）
- 評估單位與切分：以 diplosim seed 為單位；調參與保留 seed 不重疊；同一棵樹的 purity 1.0／0.7 與有無雜訊是配對單位。
- 缺值：模擬的 SNV 全部分相（真實約 10% 未分相）→ 結論標「全分相」。配對表不含假 SNV（diplosim 限制）→ 用配對判斷假 SNV 的做法是評估漏洞，見下。
- 表面差異：假 SNV 的數量與 VAF 由校準決定；暫定值（5%、VAF 0.1）只用在試探。
- 單筆敏感度：基線多數決與單 seed 最多差 1 棵；被 seed 決定的樹在多數決下固定。
- 離群模型（意外 3）：haploclone 預先分群後，一個資料點是一整群，離群先驗 = 每 SNV 先驗的乘積（`src/data.rs` `outlier_log_prior`：`ln(p) × size`），整群假 SNV 不可能被判離群 → 「均一離群先驗」對照組要在分群之前逐 SNV 做。

## 資料與參數來源
- 校準只用真實資料（HG008 NIST benchmark、Google 5 株 benchmark）；模擬資料不用來定雜訊參數。
- 凍結規則（例如總讀數過濾的 alt 門檻、HP 硬過濾的錯標期望）在調參組上定一次，之後不改。

## 已知的評估漏洞
- **假 SNV 沒有配對、不在任何 read pair 裡**（diplosim 限制）：用「有沒有配對」辨認假 SNV 的做法會虛高；不允許這類特徵，或先讓 diplosim 把假 SNV 放進配對。
- **假 SNV 的 HP 模式由模擬設定決定**（alt 兩條 HP 的比例）：HP 做法的增益直接受這個值控制 → 一律用校準值，並報這個值換成真實範圍上下限時的結果。
- 真值過濾是上限，不是方法。

## 追加 2026-12-13 13:40：校準後的雜訊（階段 1 的產物）
- 有正常樣本（T/N）情境 `cal_tn`：diplosim branch `artifact-from-20261213`（1866dfd，bin `diplosim_af` md5 8a7bbcac；預設和 main 逐位元相同）`--noise-profile ont --artifact-frac 0.153 --artifact-from calib/fp_rates_clairs_tn.tsv`。來源：HG008 ClairS T/N PASS、NIST CNV 1+1、smvar v0.4 bed 內，假／真 = 658／4306 = 0.153（`calib/hg008_tn.txt`）；逐位點讀數率表 470 個位點（兩條 HP 各 ≥ 10 條分相 read）。錯標維持 0.002（5 株）。
- tumor-only 情境 `cal_to`：ClairS-TO 跑完後同法產生（追加記錄）。
- 這兩個情境是主要評估；暫定 `ont`（75% 跨 HP）只當「對 HP 最有利」的上限情境。

## 追加 2026-12-13 14:28：M2 的保留組判定（看保留組結果前寫定）
- M2 不是重建端的新方法，而是「真實資料上的過濾規則」：規則在 HG008 上凍結（`m2/real_filters.py`），它留下的假 SNV 與誤刪的真 SNV 套回模擬。調參組比較 = 同一棵樹（同 diplosim seed、同真 SNV 讀數）在不同的假 SNV 集合下重建；配對單位仍是樹。
- 保留組（`hold/run.sh`，seed 1001–1120 × purity 1.0／0.7 = 240 單位，只用一次）：cal_tn（不過濾）、m2_hp（HP 規則）、m2_end（read 末端規則，以區為單位仍濾 60%，比 dens 穩）。
- 判定：m2_end 比 cal_tn 多數決全對多 ≥ 3 棵且 McNemar p < 0.05 → 「read 末端過濾讓樹變好」成立；m2_hp 對 cal_tn 同樣標準報告。各格（K × purity）減少 > 2 棵另記。
- 注意：dens、end 的真實濾除率在位點層與區層差很大（96% vs 50%、78% vs 60%；`verify_1/REPORT.md`），M2 用位點層的數字 → 結論要標「位點層濾除率下」。
