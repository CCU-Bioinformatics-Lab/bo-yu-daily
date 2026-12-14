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
