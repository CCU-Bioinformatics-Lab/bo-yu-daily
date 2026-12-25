# 打開沒看過的東西

（主代理：每一類派 1 個 subagent，只給它分到的那幾行。）

你沒有看過這個專案先前的紀錄，這是刻意的。不要讀 `autoexp/` 底下的 LOG、REVIEW、PROTOCOL，也不要讀 `research/findings.md`。程式一律用 Rust。不要寫報告檔，把答案當最後回覆的文字交回。

## 目標（一句話；不必只找和它有關的）
- 單一 bulk long read 樣本，把 SNV 分成 clone 群：**群數分對的樹要到 95%**；沒分對的樹，**群數最多差一群**。重點是 CCF 相近（差 < 0.10）的 clone 常被併成一群。
- 起點是目前最新的「HP＋read pair 聯合分群」與「聯合排樹」；可以改它們、組合別的特徵，或從原始資料取出還沒用過的資訊。
- 達不到 95% 時，要說清楚差在哪裡：是方法沒用到證據，還是資料裡沒有證據；以及要多少、哪一種資料才到得了。
- 使用者選的兩段目標：先在 40× 做到最好並量出上限；再找哪種資料組合（加深、更長 read、甲基化等）能到 95%；兩段都要求最多差一群。
- 評估單位：一棵模擬樹的一次 read 抽樣（混合 3、4、5 個 clone 與不同參數）。整棵樹的樹形完全一致是觀察指標，SNV 混群不計。

## 硬限制
- 方法的輸入只用單一 bulk 樣本的 read；單細胞與選殖株只能當驗證，不能當輸入
- 只讀 `/bip8_disk/boyu114/`、`/big8_disk/boyu114/`，以及使用者另外同意的 `/big8_disk/yungjen114/data/HG008/`（ONT／HiFi read）；原始資料唯讀，不下載大型公開資料
- 模擬不開假 SNV、讀錯、HP 錯標（使用者 2026-12-22），結果當上限報
- 評估只看群數與樹形，和真值完全相同才算對；真值檔只能用來評分
- `validation_20261223` 是凍結的驗證資料，不拿來調方法；看過的樹不當保留組
- 不 push、不發布、不合併回主線、不刪檔

## 分到的來源
data	用過 0 次	/big8_disk/Google_somatic_data/bams/HCC1954	HCC1954_Normal_ONT.GRCh38.sorted.cram、HCC1954_Normal_ONT.GRCh38.sorted.cram.crai、HCC1954_Tumor_ONT.GRCh38.sort
data	用過 0 次	/big8_disk/boyu114/benchmark_data/T2T_Q100	GIAB_v5.0q、ONT_giab_2025.01
experiment	用過 0 次	lab_report/haploclone_reconstruction/2026-11-15_close_ccf_oracle	CCF 相近的群：只看 read 計數，最多能找回幾群（天花板）（2026-11-15）
experiment	用過 0 次	lab_report/haploclone_reconstruction/2026-12-23_cnloh_clean	子群的 copy-neutral LOH（1+1 → 0+2），沒有雜訊（2026-12-23）
paper	用過 0 次	research/literature/papers/A02_sprinter_2025	A02 — SPRINTER：病人單細胞樹、細胞週期與轉移
paper	用過 0 次	research/literature/papers/S04_adhikari_wes_vs_scdna_aml_2025	S04 Adhikari 2025 CSBJ：6 位 AML，同一樣本比 WES（bulk）與 Tapestri scDNA 的 clone 數
survey	用過 0 次	research/literature/surveys/truncal_vs_subclones_sc_2026-11-28	truncal 比例 vs clone 數：單細胞方向調查總結（2026-11-28）
survey	用過 0 次	research/literature/surveys/truncal_vs_subclones_longread_2026-11-30	laneD_longread.md

## 要做的
- 資料：打開原始檔（大檔只取一小段或前幾萬列），列出欄位，挑 2 個沒人算過的量用 Rust 實際算出來，和模擬或另一份資料比。
- 論文、調查：讀全文的方法與限制（只有摘要就照實寫）。它用了哪個別人沒用的訊號或假設？自己承認解不了什麼？手上哪份資料可以直接測？
- 舊實驗：找當時沒解釋的數字、「限制」裡寫著沒測的條件、前提後來改變而該重測的結論。

## 交回
每個來源：至少 2 個帶數字的觀察（檔案、行或欄）、最讓人意外的一個、可以試什麼（沒有就寫「無」）。外部資料唯讀，只寫摘要數字。
