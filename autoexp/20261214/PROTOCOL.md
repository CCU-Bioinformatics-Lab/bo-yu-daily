# 評估規則（2026-12-14 14:00 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 模擬：diplosim `read-error-20261214` d058c8d（`/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_err`）：`--n-clones K --n-snv 1000 --coverage 40 --min/max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref A --read-ref-to-alt B --seed s`，轉檔 `tools/diplosim_to_haploclone.py`。
  - ONT 型：A 0.026、B 0.006；PacBio 型：A 0.004、B 0.0016。兩者都加 HP 錯標 0.002（`--noise-profile ont`）。和上一輪 H3 相同。
  - 新特徵（逐 read 型樣、SV–SNV 連結）都是新 branch 的選用旗標。同一棵樹有沒有特徵，都用同一個 seed；預設輸出必須逐位元不變（用 cmp 檢查）。
- 基線 1：SC7，執行 `autoexp/20261213b/r3/sc7_na.py`（呼叫凍結的 `r3/sc7.py`，md5 ad6ed5b3）；`bin/sc7.py`、`bin/sc7_na.py` 是相同的備份。指令 `base/run.sh <tune|hold>`。SC7_E = A + 0.002，eps = A。
- 基線 2：hpp，haploclone main 4f85f67（md5 c392a6ba）`--hp-mode base --pairs --hp-data --segments run -d binomial -b 1000 -n 3000 --seed {1,4,5}` → `map`，三個 seed 多數決。
- 評分：`bin/score.py`（`lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/score.py` 的複本）、`bin/feasible_trees.py`（相容集合）、`bin/score_set.py`（由上一輪 `h3/score.py` 改成可指定資料夾與 arm）。

## 怎麼判斷一個做法有用
- **主指標：** 整棵樹全對（score.py 的 exact）。
- **觀察指標：** 群數對、一對一、相容集合。相容集合退步超過 3 棵就不採用。主指標和觀察指標衝突時以主指標為準，兩者都寫進 REVIEW。
- **雜訊：** SC7 是確定性的，同一份資料沒有 seed 雜訊。雜訊來自資料切分：開場把調參組切成 3 份（各 40 棵，K 各 1／3），量 SC7 全對的份間差異。hpp 另外量 seed 1／4／5 的全距。結果追加在檔尾。
- **採用門檻：** 調參組上比 SC7 全對多 ≥ max(4, 雜訊 + 1) 棵，且配對 McNemar p < 0.05；K = 3／4／5 任一子集全對減少 ≤ 2 棵。
- **讀錯護欄：** 判 ONT 型，報 PacBio 型；PacBio 型全對減少 > 2 棵就不採用。
- **貢獻 vs 一般改進：**
  - 貢獻：新的 long read 資訊或用法，例如完整 read 型樣、SV–SNV 連結、讀數層錯誤結構。
  - 一般改進：調參、改錯誤率、加速、搜尋範圍、改先驗。
  - 消融時兩類分開報。
- **保留組：** 1 份，seed 9001–9120（K 3／4／5 各 40），ONT 型與 PacBio 型。只做 1 次最終判定，規則同調參組（主判 ONT 型）。看結果前不用來選做法或參數。要開第二份，在檔尾追加理由。
- **受保護檔案：** `bin/` 的評分腳本、`bin/sc7*.py`、diplosim 與 haploclone 執行檔。雜湊存在 `protected.sha256`。
- **護欄怎麼判：** 調參組 120 棵合併判，另報 K 子集。被單一 hpp seed 翻轉的樹在多數決下固定。

## 調參組與切分
- 調參組：seed 3001–3120（3001–3040 K=3、3041–3080 K=4、3081–3120 K=5），ONT 型與 PacBio 型兩套。和保留組同分布、不重疊。
- 雜訊切分：seed 尾數 mod 3，各 40 棵。

## 探索軌（門檻見 skill 的 outer.md）
- 現有分數：SC7 的逐棵全對（0／1）與 MAP 樹對數似然。
- 調參資料：調參組 ONT 型。
- 容忍差距 T：開場在調參組上，從 SC7 的 2–3 個典型改動（E ± 50%、KMAX 改變）量全對的變化，取中位數。

## EDA 檢查（開場跑，寫結果）
- 評估單位與切分：以 diplosim seed 為單位；調參組（3001–3120）與保留組（9001–9120）不重疊；上一輪用過的 seed（1–77、2001–2120、4001–4120、7001–7120）不用來判定。
- 缺值：配對表沒列的 SNV 對代表沒有共同 read，不是 0。模擬沒有假 SNV，結論標「無假 SNV」。
- 表面差異：diplosim 讀長固定、位置均勻、錯誤逐位點獨立；真實資料讀長分布很寬、SNV 成簇（約均勻的 4 倍）、錯誤可能相關。依賴 ≥ 3 SNV read 或錯誤獨立的結論，要分「模擬」與「真實」報。
- 單筆敏感度：報拿掉 hpp 會翻轉的樹之後的版本。

## 資料與參數來源
- 真實校準只用 HG008（共用副本）。錯誤率 A、B 來自上一輪 G1（生殖系雜合 SNP），不在本輪重新調。
- 調參只用調參組。

## 已知的評估漏洞
- **循環：** 讀數層似然的錯誤模型和 diplosim 的產生模型相同（獨立、不對稱）。方法在模擬上的增益可能來自模型完全對上。採用前要在探索線量到的真實錯誤結構下做壓力測試；探索線還沒結果的話，至少要加上「同一條 read 錯誤相關」的變體。
- **真值錯誤率：** 方法拿到的 ε 是模擬的真值。採用前加一格把 ε 錯設 ± 50% 的壓力測試。
- **SV：** 只有真實數量那一格能判採用；10 倍只算上限。

## 追加 2026-12-14 14:10：開場雜訊（看任何新做法結果前）
- 調參組 ONT 型（`tune/ont/scores_base_sc7.tsv`）：SC7 全對 25／120（K=3 17、K=4 8、K=5 0），hpp 多數決 22。
- 切分雜訊：seed mod 3 三份各 40 棵，SC7 全對 5／10／10 → 全距 5。hpp seed 1／4／5 全對 23／24／22 → 全距 2。
- **採用門檻：** 調參組 ONT 型比 SC7 全對多 ≥ 6 棵（= max(4, 5+1)），且 McNemar p < 0.05；其他照原文。
- SC7 失敗分類：群數對 60（一對一錯 28、一對一對但樹形錯 7）；群數錯 60（真 K=5 32、K=4 19、K=3 9）。

## 追加 2026-12-14 16:20：容忍差距 T
- 依原文規則（典型改動造成的全對變化中位數）：A1 +2、A2 +2、E×1.5 +1（E×0.5 −22 是破壞性改動，不算典型）→ **T = 2**。

## 追加 2026-12-14 15:00：時間更正
- 上一節標題「16:20」實際寫於約 14:58（用 `date` 更正）；內容不變。

## 追加 2026-12-14 15:20：主評估設定改成「完整 read＋壞 read 混合」（看任何 A3b 結果前）
- 理由：E3 顯示舊的 diplosim 產生方式（VAF 計數與配對分開抽樣）對所有「VAF × 配對」相乘的方法偏樂觀（同樣錯誤下 SC7 全對 32 vs 23，多切 4 vs 17）。真實資料的 VAF 與配對來自同一批 read。另外 x_err 顯示 ONT 讀錯集中在約 7% 的壞 read。
- **主評估資料**：ontbad = diplosim badreads-20261214（9dd931a，md5 2d6b667b）`--read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --noise-profile ont --artifact-frac 0`，36 kb、5.3／Mb、40×、purity 1；調參組 seed 3001–3120（`e2/run.sh`）。
- 方法可以選擇「丟掉壞 read」當前處理：ontbadf（`--drop-bad-reads`）就是 ontbad 去掉壞 read 後的同一批資料，所以「方法＋過濾」在 ontbadf 上評。
- **基線**：SC7 在 ontbad 上全對 16（不過濾）。比較時用「SC7 不過濾」與「SC7＋過濾（18）」兩個參照；採用門檻相對「SC7＋過濾」（較強者），門檻、觀察指標、K 子集規則照原文（≥ 6 棵、p < 0.05、相容集合退步 ≤ 3）。過濾本身相對 SC7 不過濾的增益（+2）另報，算貢獻（read 層級品質）。
- 雜訊：沿用全距 5（ont 舊設定量的；完整 read 設定下沒重量，標明）。
- PacBio 型護欄：完整 read 方式的 PacBio 設定（好 read 0.004／0.0016、無壞 read）之後補做；在補做前，PacBio 護欄用舊設定 pb。
- 保留組（seed 9001–9120）改用同樣的完整 read 壞 read 混合設定（主判），另跑 PacBio 型完整 read 設定。
- 受保護：diplosim_bad 執行檔加入 protected.sha256。

## 追加 2026-12-14 16:26：保留組 H（只用一次；看任何保留組結果前寫定）
- 資料：seed 9001–9120（9001–9040 K=3、9041–9080 K=4、9081–9120 K=5），完整 read 產生方式（diplosim badreads-20261214，同調參組）：
  - hbad = ONT 壞 read 混合（同 ontbad）；hbadf = 同一批資料丟掉壞 read（同 ontbadf）；hpb = PacBio 型完整 read（同 pbfull）。
  - 指令 `hold/run.sh <setting>`（由 e2/run.sh、e2/run_pb.sh 改 seed 與資料夾，其他不變）。
- 受檢：A5（`a5/sc7cbsz.py`，A4 一致 bootstrap＋保持大小標籤），凍結 md5 寫進 protected.sha256。參照：SC7＋過濾（hbadf 上的 SC7）、SC7 不過濾（hbad）。另報 A4。
- 判定（主判 hbadf）：A5 對「SC7＋過濾」全對多 ≥ 6 且 McNemar p < 0.05；相容集合退步 ≤ 3；K=3／4／5 任一子集全對減少 ≤ 2；PacBio 護欄 hpb 上 A5 全對不比 SC7 少 > 2。全部成立才採用。
- 另報（描述，不判定）：A5 在 hbad（不過濾）；SC7 在 hpb 與舊產生方式的差異（重驗上一輪 H3 的 PacBio 結論）。
- 只用這一次；不論結果都不再據此調整 A5。

## 追加 2026-12-14 18:57：第二保留組 H2（真實程度過度分散；看任何 H2 結果前寫定）
- 理由：x_pair 顯示真實 HG008 的位點層級過度分散（VAF 分散度 2.75、深度 變異數／平均 4.0）是現有模擬沒有的；X3 在校準的過度分散下 SC7 全對只剩 5。第一保留組（hbadf）沒有這個雜訊。A7g 是看過調參組 ontsdf 才定的做法（探索），要在沒看過的資料上驗證。
- 資料：seed 9001–9120（K 3／4／5 各 40），同 ontsdf：diplosim sitedisp-20261214（0368d4b，md5 ba24cd0c）`--site-error-disp 6 --depth-disp 0.2` 加 ontbadf 的全部設定（丟壞 read）。指令 `hold2/run.sh`。
- 受檢：A7g（`a7/sc7od.py`，A7_RV=6 = 模擬設定 = 真實資料可由生殖系雜合 SNP 量到的值；凍結 md5 寫進 protected.sha256）。參照：SC7（主）、A5。
- 判定：A7g 對 SC7 全對多 ≥ 6 且 McNemar p < 0.05；相容集合退步 ≤ 3；K=3／4／5 任一子集全對減少 ≤ 2。全部成立才採用。另報 A7g 對 A5。
- PacBio 護欄：PacBio 的過度分散（12.3 倍）沒有校準 → 不做 PacBio 型 H2；限制寫進 REVIEW。
- 只用一次。這是第 2 份保留組（第 1 份 H 已用於 A5）。

## 追加 2026-12-14 22:54：第三保留組 H3（Rv 不用模擬真值；看任何 H3 結果前寫定）
- 理由：消融分類子代理指出 H2 的 A7g 用 A7_RV = 6 = 模擬器設定（oracle）。要確認「用參考樣本校準的 Rv」也成立。
- Rv 規則（看 H3 前定死）：參考校準值 = 調參組 ontsdf 上「有標籤 truncal 動差估計」的中位數 **4.72**（`LOG` 22:55；30 棵）。這對應真實流程「在一個有標籤的參考樣本上量一次」。
- 資料：seed 9121–9240（9121–9160 K=3、9161–9200 K=4、9201–9240 K=5），同 hsdf 設定（diplosim_sd，`--site-error-disp 6 --depth-disp 0.2`，丟壞 read）。指令 `hold3/run.sh`。
- 受檢：A7（凍結 `a7/sc7od.py`，A7_RV=4.72，arm a7c）。參照 SC7。判定規則同 H2（全對 ≥ +6 且 p < 0.05；相容集合退步 ≤ 3；K 子集全對減少 ≤ 2）。另報 A5。
- 只用一次。這是第 3 份保留組。
