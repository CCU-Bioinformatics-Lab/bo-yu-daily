# 評估規則（2026-12-09 15:30 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 分群評分：`python3 autoexp/20261208b/score_clusters.py IN_DIR CLUSTER_DIR SEED_FROM SEED_TO OUT.tsv`（上一輪的評分程式，原樣使用；單拷貝判斷 |cn−1| ≤ 0.05）。輸出每棵樹 count_ok、compat_ok、k_pre、k_true、k_oracle。
- haploclone 用開場凍結的 binary（`/bip8_disk/boyu114/autoexp_20261209_data/bin/haploclone_main`＝GitHub main a4fb55f 編譯）當基線。

## 目標 A：subclonal 拷貝數
- 調參：subclonal CNA 組 seed 851–870（3 clone、5 clone 各 20 棵；上一輪產生，`autoexp_20261208b_data/subcn`，深度 60、purity 1）。
- 保留：同參數 seed 871–890（3／5 clone 各 20 棵），開場產生、在採用前不看。
- 主指標：compat_ok（clone 數對且真值樹形在 sum rule 相容集合內）；並列多切、少切棵數。
- 轉檔取整（使用者要求）：floor（現行 `int()`）、ceil、round 三版轉檔各跑一次基線；判定「有差」＝任一組 compat_ok 差 ≥ 3 棵（20 棵的二項標準誤約 ±2）。有差就在 floor 與 ceil 中選 compat_ok 合計高者；兩者差 < 3 棵維持 floor。round 只當參考。
- 採用門檻：調參 3＋5 clone 合計淨贏 ≥ 3 棵，保留集合計淨增 ≥ 0。
- 護欄（每組各自判，任一組掉 ≥ 3 棵即不採用）：clonal CNA 的 HG008 類與 HCC1395 類 3 clone（`autoexp_20261208b_data/cn`，20 棵）、1+1 的 3 clone 保留（20 棵）、5 clone 保留（`work5_hold`，40 棵）。

## 目標 B：ρ 自己估
- 陽性對照：上一輪雜訊模擬 `autoexp_20261208b_data/noisy2`（alt ~ BetaBinomial(depth, 真值 CCF, ρ＝0.006)）；開場另產生 ρ＝0.003／0.01／0.02 三組（3 clone 20 棵、5 clone 20 棵、seed 951–970）。
- 指標：(1) 估出的 ρ 與真值的比（0.5–2 倍算對）；(2) 不給外部 ρ 時 compat_ok，和「給真值 ρ」比，差 ≤ 2 棵算成功；(3) ρ＝0 的 1+1 組 compat_ok 不得掉 ≥ 3 棵。
- 真實資料（無真值，分開報告）：HG008、HCC1395 不給外部 ρ 時，CCF > 0.9 的群數＝1（主幹不被切開）；估出的 ρ 與 germline 雜合位點值（0.0086–0.0109）相比。
- 放棄條件（觸發就改用 germline 雜合位點並在 REVIEW 說明）：兩個以上候選都達不到 (1) 或 (2)，或 (3) 失敗。

## 目標 C：TRACERx 淺樹
- 資料：TRACERx 真實樹（`/big8_disk/boyu114/benchmark_data/TRACERx/Frankell2023_zenodo7822002/extracted/figurecode/data/` 的 401 棵）、同框架作者模擬樹（500 棵）、diplosim（CONIPHER 拓樸，同 clone 數，每層 300 棵）。
- 深度定義（三組共用）：去掉正常根後，主幹 clone 到最深葉子的邊數；另報葉子數、最大子節點數。依腫瘤 clone 數分層（5、6–8、9–15、16–30），每層 TVD 與置換檢定 p 值。
- 這是解釋型目標，沒有採用門檻；結論要能回答「淺是來自框架（作者模擬也淺）、移植（只有 diplosim 深）、還是真實資料的重建或偵測（兩種模擬都深）」。

## 雜訊
- 預先分群是固定起點的確定性演算法，bootstrap 用固定 seed；雜訊來自樹的抽樣。開場在調參 20 棵上用 3 個 bootstrap seed 跑基線，記錄 compat_ok 的變動，採用門檻（≥ 3）若小於該變動就提高到變動＋1。

## 探索軌
- 現有分數：compat_ok；調參資料：上面各組的調參 seed。

## EDA 檢查（開場時跑，寫結果）
- 評估單位與切分：每棵樹由獨立 seed 產生；調參與保留 seed 不重疊（851–870 vs 871–890；951–970 只在 B）。
- 缺值：自己那條 HP 上 alt＝0 的 SNV 不參與擬合（零截斷），只分派；評分只用真值歸屬。
- 表面差異：subclonal CNA 組 49% 的 SNV 帶小數 CN（3、5 clone 都是 9,740／20,000，同 seed 的 CN 相同）→ 3 與 5 clone 不是獨立的兩組，合計時要記得這點。
- 單筆敏感度：<開場跑完基線後填：拿掉 compat 差最大的 1～3 棵，結論變不變>

## 資料與參數來源
- 只有調參 seed 可以用來選做法與參數；保留 seed 只在採用前看一次。真實資料無真值，不用來調參，只報告。

## 已知的評估漏洞
- 模擬的拷貝數是真值（只取整），真實資料的 CN 是估的；在模擬上變好不等於真實資料變好。
- 雜訊模擬的 ρ 是全域常數，真實資料的雜訊可能因位點而異；ρ 估計在模擬上對，不代表真實資料對。

## 追加（2026-12-09 15:58）：目標 B 的 5 clone 只當護欄
- 理由：基線顯示 depth 40 的 5 clone 在 ρ 0–0.02、自動或給真值 ρ 都只有 0–6／20 compat，沒有鑑別力。目標 B 的成功判定改看 3 clone；5 clone 只要求「不比自動模式少 ≥ 3 棵」。這是看過基線（還沒看任何新方法）後決定的。

## 追加（2026-12-09 15:58）：取整的判定
- floor／ceil 依原規則判為「有差」，選 ceil（合計 15 vs 11）。因為 5 clone 方向相反（8 → 1），採用前在保留集 871–890 看一次；保留集上 ceil 合計若少於 floor，改回 floor 並在 REVIEW 交使用者。

## 追加（2026-12-09 18:45）：並列報告 detect_ok
- 理由：驗證 3 指出 compat_ok 會獎勵碰巧多切——5 clone 樹的可偵測群數（k_detect）最多 4，compat 成功只能來自多切湊到 5；3 clone 也有 7／20 棵 k_detect < 真值。主指標仍是 compat_ok（使用者 12-08 決定），但所有比較並列 detect_ok（群數＝k_detect，評分程式原本就輸出），結論兩者衝突時寫明。這是在看過結果後追加的，LOG 18:45 已用兩個指標重算既有比較。
