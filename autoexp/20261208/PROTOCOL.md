# 評估規則（2026-12-08 16:55 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 調參集：`/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work/in1`–`in20`（diplosim seed 1–20，3 clones、1000 SNV、depth 60、purity 1）。
- 保留集：新產生 diplosim seed 101–120（同設定），開場只產生、不看結果；只在「採用一個做法」時跑一次。這次時間短，保留集只跑預先分群＋base `-c`，不跑 A1 全程。
- A1／base 基線：直接用 11-20 基準已有的結果（`/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/results.tsv` 與 lab_report `2026-11-20_pure_tumor_baseline/per_tree.tsv`），不重跑。
- 預先分群做法：分群腳本輸出 cluster file → `haploclone run -i data.tsv -c <cluster file> -d binomial -b 1000 -n 3000 --num-chains 4 --seed {1,2}`。
- 原本的每個做法：`haploclone --hp-mode <mode> run -d binomial -b 1000 -n 3000 --num-chains 4 --seed {1,2}`（加做法自己的旗標），輸出比照 `tools/run_diplosim_haploclone_batch.py` 的判定。

## 怎麼判斷一個做法有用
- 主指標（預先分群工具）：完整重建樹數不少於 A1（9/20），且單次 run 時間中位數 ≤ A1 的 1/5。
- 原本的主指標：**完整重建樹數**（以樹為單位：兩個 haploclone seed 的 MAP 都是 clone 數 3 且樹形對）。副指標：clone 數對的樹數；分支樹完整重建數。
- 雜訊：11-20 兩個 seed 40 對中 37 對相同；這次時間不夠重跑 A1 基線，以 37/40 推估換 seed 的樹數變動約 ±2 棵。
- 採用門檻：在調參集上，配對比較（同樹同 seed）贏的樹 − 輸的樹 ≥ 3，且輸的樹 ≤ 1；再到保留集上淨增 ≥ 0 才採用。
- 護欄：直線樹的完整重建數不得少於基線（避免用「全猜分支」換分支樹）；也報「全猜直線」基準。

## 探索軌
- 現有分數：A1 的 MAP log_p 與 clone 數。
- 調參資料：調參集 20 棵。

## EDA 檢查（開場跑）
- 評估單位與切分：每棵樹獨立模擬（不同 diplosim seed），調參集與保留集 seed 不重疊。
- 缺值：<待跑>
- 表面差異：clone 的 SNV 數差很大（樹 8 有 1 個 SNV 的 clone）；先列每棵樹「可偵測」與否（SNV 數 ≥ 10 且 CCF 間距），可偵測的才算進主指標分母，另報全部。
- 單筆敏感度：<待跑>

## 已知的評估漏洞
- 3 個 clone 只有兩種樹形，偏好直線就能拿到直線樹的分數；用護欄與「全猜直線」基準看。
- 模擬與 haploclone 都用 binomial，模型一致，結果不能直接推到真實資料。

## 追加（2026-12-08 16:52）：並列指標「樹形與資料相容」
- 理由：試探 A 顯示，單一 sample、3 clone 時，兩個子 clone CCF 和 ≤ 主幹就同時允許直線與分支，likelihood 無法區分；原主指標在這類樹上量到的是 prior 偏好，不是重建能力。
- 新增並列指標（不取代原主指標）：clone 數對，且推得的樹形在真值 CCF 下滿足 sum rule（真值樹形在可行集合內即可）。原主指標照樣報。

## 使用者決定（2026-12-08 17:50）
- 之後重建評分採「相容集合」：clone 數對，且真值樹形在所有與資料相容（sum rule）的樹形集合內，就算對。同時並列原本的「建出的單一樹形對」與平均集合大小。
- 預先分群工具放進 haploclone，預設先執行再建樹。
- 5 clone 分不開的問題繼續查。
