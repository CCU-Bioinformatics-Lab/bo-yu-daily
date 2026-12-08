# 新章節寫作規則（2026-12-01，給每個章節 subagent）

網站：`research/literature/surveys/tumor_evolution_history_2026-11-05/site/`，一本給使用者自學腫瘤演化的圖畫書。
建置：`python3 build_site.py`（在 site 目錄內執行）。讀者是使用者本人（研究生），不是專家。

## 你要交的檔案（只能寫這些，不要改別人的檔）

1. `site/ch_<模組名>.py`：定義 `build(bk)`。裡面呼叫 `bk.chapter(cid, title, lead)` 一次或多次，然後用 `bk.fig(...)` 畫圖。
   章節位置已由主 agent 排進 `build_site.py` 的 `STORY`（`"@ch_<模組名>"`），你不必改 `build_site.py`。
   cid 用小寫英文，不要和現有章節撞名（現有：story dna normal start events compete after patterns cancers seeing parents vafrate mtime rules pipeline sim map）。
2. `site/src_<模組名>.md`：你引用的論文表，一列一篇，格式和 `../source.md` 一樣：
   `| ID | 作者 年, 期刊 | 全文／摘要／網頁片段 | https://doi.org/... |`
   `bk.fig(..., src=("ID",...))` 用到的每個 ID 都要出現在這張表或 `../source.md`，否則建置會報 `citation not in paper table`。
   ID 盡量沿用 repo 既有編號（`research/index.md` 的 T01…、S01…、L01… 或 surveys 裡的編號）。
3. `site/verify_<模組名>.md`：每張圖每個生物事實或數字的原文引句與位置（論文第幾節／表／圖），以及「怎麼知道的」（直接比較、單一腫瘤樹、跨病人排序、模型、再分析）。

## 怎麼畫（照抄現有風格）

- 先讀 `lib.py`（`S` 畫布與 `Book.fig` 參數）和至少兩個現有章節（`ch_a.py`、`ch_c.py`），照它們的視覺語言：細胞是圓、突變是紅星、clone 是綠／紫／金、染色體是長條。
- 一張圖一個想法。具體畫面（細胞、腫瘤、樹、可數的 read），不要抽象折線圖堆文字。圖說 `plain` 一兩句白話。文字解釋放 `trap`／`real` 摺疊欄，不要塞成文字框（使用者說過「怎麼都是文字，我要圖像化」）。
- 每章 5–10 張圖。章節 lead 要接上前一章的故事。
- 繁體中文，ASD-STE100 風格：一句一件事、短句、主動語態。技術名詞（SNV、CCF、VAF、clone、truncal 等）保留英文。只用領域標準術語，不自創名詞。
- 數字寫單位與分母。教學用的假數字要標「示意」。

## 事實規則（最重要）

- 每個元素都要回原文核對：論文在 `research/literature/papers/<ID>/`（`summary.md` → `fulltext.md`，本機才有）；調查在 `research/literature/surveys/`。surveys 和 subagent 報告只是線索，不是證據；數字要回到論文原文或 `lab_report/` 的實際輸出檔。
- 原文沒有細節的就畫虛線或不畫。原文沒分析的事寫「原文沒有分析」，不要寫成「沒找到差異」。
- 本 repo 自己算的結果（`lab_report/`）標「再分析」，不寫成作者結論。
- 每個數字寫清楚範圍：哪個癌種、多少病人、什麼定序、什麼方法算的。short read 數字是生物知識，不是模擬器設定值。
- **不要放 HG008**（使用者 2026-12-01 移除）。不要放 diplosim、haploclone、本 repo 的模擬器設計或週會方案；網站只講知識。
- HP1／HP2 是分相區塊內的相對標籤，跨區塊、跨樣本不能直接當爸爸／媽媽。

## 檢查

- 用 `OUT=<你的暫存檔路徑> python3 build_site.py` 建置（不要寫到 `index.html`，別的 agent 同時在建）。`problems` 必須是 0。
- 用 Firefox 截圖看你每張圖，修掉重疊、出界、看不懂的地方：snap Firefox 只能讀 `~/snap/firefox/common` 底下，所以把 HTML 複製到 `~/snap/firefox/common/<你的資料夾>/`，再跑
  `firefox --headless --no-remote --profile ~/snap/firefox/common/<你的資料夾>/prof --window-size=1000,1400 --screenshot ~/snap/firefox/common/<你的資料夾>/shot.png file:///home/boyu114/snap/firefox/common/<你的資料夾>/page.html#<cid>`
  （先 `mkdir -p` profile 資料夾）。用 Read 看截圖。
- 不要 commit、不要發佈 artifact，主 agent 會整合。

## 回報（給主 agent，200 字內）

章節 cid 與標題、圖數、每張圖一句話、用到的來源 ID、哪些數字是再分析、哪些地方原文沒細節所以畫虛線、還沒解決的問題。
