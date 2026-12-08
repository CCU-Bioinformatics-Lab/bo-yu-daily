# 12-02 週報（BRIEF）

## 主軸與使用者原話（2026-11-25）

> 做成週報視覺化，並先在第一頁寫大綱，第二頁視覺化流程，不准寫任何文字描述，可以有數字和少數符號表示，說明上星期對hg008演化樹的snv phase的疑問，並附上這星期報告第17頁的演化樹

- 主問題：11-25 週會 Q1「八株各自分相，HP 編號不同，97.7% 一致從哪來？」
- 本簡報專屬規則：第 2 頁零文字，只用數字、符號（★ ● → ✓ ✗ ≠ =、%、|）、F-3 配色與 ICONS.md 圖示。
- 株號：1=2D6、2=2E6、3=3E4、4=SC14、5=SC24、6=SC28、7=SC6、8=SC9（使用者：不用英文編號）。
- 第 3 頁照搬 tree_recon_basics 第 17 頁 isa-evidence（`gen_isa_evidence.py`）。
- 資料：`lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/`（真實例子 chr10:48,025,289，株 1 = 1|0、株 5 = 0|1）。

## 草圖（使用者 11-25 同意；大綱不送 subagent 審，規則已刪）

### 第 1 頁 outline：大綱

```
標題：上週疑問：各株 HP 編號不同，97.7% 一致從哪來
┌──────────────────────────────────────────────┐
│ 11-25 週會三項                                 │
│ ✓ 1 回查八株分相與 HP 標記流程  → 第 2–3 頁      │
│ → 2 從演化角度重看模擬參數      （未開始）       │
│ → 3 探索驗證方式               （未開始）       │
│ 暫停：haploclone 新實驗（11-24）                │
└──────────────────────────────────────────────┘
```

### 第 2 頁 hp-flow：流程（零文字）

```
① 8 株              ② 每株各自分組               ③ 排樹（數字=SNV 數）
 (1)(2)(3)(4)        株1  ━━★━●━●━  1|0           ●7,969
 (5)(6)(7)(8)        株5  ━━━━━━━━              ├ 3
                          ━━★━●━●━  0|1           └●411 ─ 7 ...
                     1|0 ≠ 0|1                    （小樹＋各枝數字）

④ GIAB 錨點 ●=HP1 色                ⑤ 轉換後                 ⑥ 3,232 個
 株1  ━━★━●━●━●━  6/6 → 1|0 = ━HP1   株1 ━HP1━★━   ✓        ▇▇▇▇▇▇▇▇▇▇ 97.7%
 株5  ━━★━●━●━●━  6/6 → 0|1 = ━HP1   株5 ━HP1━★━   ✓        ▇▇▇▇▇      55.3%（原始）
                                    =                      ▇           6.6%（隨機）
```
- 「株1」「株5」改成圓圈內數字 ①⑤，不寫「株」字。
- ⑥ 三條長條用顏色區分：轉換後（綠）、原始編號（灰）、隨機（淺灰）。使用者 11-25：加一個最小的圖例（每色一個短詞：轉換後／原始／隨機）。

### 第 3 頁 isa-evidence：8 株後代都在 HP1（照搬第 17 頁）

## 製作與檢查紀錄（2026-11-25）

- 線上版：https://claude.ai/artifact/A24W35QCKrYBKcPboMzjRT（Slides type，Version 3，3 頁）。
- 三頁各由一個 subagent 製作（gen_outline.py、gen_hp_flow.py、gen_isa_evidence.py）；main agent 檢查：
  - W-2 標題順序：疑問 → 轉座標後 97.7% → 8 株後代都在 HP1，講得通。
  - 第 2 頁樹的葉序與數字對過 clades 表（7,969／411／20／59／22／145／44）；株號對照正確。
  - 第 3 頁講稿首句原為「上一頁的 ISA 假設」，改成接第 2 頁。
  - `check_slides.py`：3 頁 0 錯誤。
- 未解：E-1「全冊同一個例子」不完全成立：第 2 頁用 chr10:48,025,289（兩株原始編號相反），第 3 頁 SNV1 是 chr11:29,255,159（8 株原始編號都一樣，無法示範對調）。
- 第 2 頁零文字與 ICONS.md「旁邊一定要標」衝突，依使用者要求以零文字為準。
- 未 commit（CLAUDE.md：只在使用者要求時 commit）。
- 2026-11-25 使用者：「畫在報告最後一頁澄清，畫兩棵樹都能代表 hg008 樹，只是差單細胞有無驗證到分支」→ 新增第 4 頁 tree-clarify（subagent 製作，gen_tree_clarify.py）：左＝8 株完整樹（實線 ✓111／48／16 顆；虛線 ? 未測／0 顆），右＝只留單細胞驗證三層的直線樹，同色對應。右樹 3 號株用灰實線圓（本頁虛線＝未驗證），和第 3 頁的虛線圓不同。check 4 頁 0 錯誤；Version 4 發佈。

## 第 5–9 頁：truncal 比例（使用者 2026-11-27）

> 先把truncal比例給清楚簡單介紹到周報，從五頁開始，並且先說truncal比例的定義，代表甚麼，第六頁說明整個腫瘤癌化的過程，是怎麼讓truncal比例時高時低的，第七頁附上TRACERx和PCAWGP數據，但都要說明都是short read的資料，如果有long read資料，要開subagent去搜尋，第八頁畫出固定參數的演化樹，但只有turncal比例去調整參數0.37-0.90，其他不變，模擬10000次，並整理分類樹拓樸，第九頁帶到snv數量在main clone不會影響後代subclone太多，真正影響是driver mutation等其他因素。每一頁都用subagent去製作

- 對應 11-25 週會第 2 項（從演化角度重看模擬參數，Q2、Q4、Q5）。
- 資料：`research/literature/surveys/truncal_rate_timing_2026-11-26/`（第 2、3、6、7 節）、`truncal_fraction_2026-11-21/`、`truncal_fraction_sc_longread_2026-11-27/`；`lab_report/sim_vs_real/2026-11-27_pcawg_truncal_by_histology/`、`2026-11-27_truncal_sweep_topology/`。
- 全冊例子（E-1）：同一棵 3 clone 示意樹（main → A → B），第 5、6、8、9 頁共用。

### 第 5 頁 truncal-def：truncal 比例＝所有癌細胞共有的 SNV 占全部 SNV 的比例

```
┌ 示意 ─────────────────────────────────┐   ┌──────────────┐
│  ●main ★★★★★★（6 個）                  │   │ truncal 比例   │
│   └─●A ★★（2 個）                      │   │ = 6 / 10       │
│       └─●B ★★（2 個）                  │   │ = 0.6          │
│  每顆癌細胞都帶 main 的 6 個 ★          │   │ 代表：共同祖先 │
└───────────────────────────────────────┘   │ 之前累積多久   │
                                              └──────────────┘
```

### 第 6 頁 cancer-process：癌化過程的哪一段決定比例高低

```
受精卵 ──①老化──▶ 正常幹細胞 ──②driver──▶ 癌前 ──④瓶頸──▶ MRCA ──⑤之後生長──▶ subclone
        ★★★★           ★                ③signature★★         ★ ★ ★
        └──────── 算進 truncal（↑）────────┘                └── 算進 subclonal（↓）
右欄：比例變高 ↑：起始前很長、早期 signature（吸菸）、瓶頸／sweep（HG008 化療）
      比例變低 ↓：起始後速率變快（1–10 倍）、晚期 signature（APOBEC）、mutator
```

### 第 7 頁 real-data：兩份 short read 資料中位數都約 0.69

```
┌ TRACERx（肺癌 383 人，多區域 WES）┐  ┌ PCAWG（38 癌別 1,901 樣本，WGS）──────────┐
│ 中位數 0.69  IQR 0.49–0.83       │  │ 橫條：每個癌別 P10–P90，點＝中位數        │
│                                  │  │ PiloAstro 0.43 … Melanoma 0.94            │
└──────────────────────────────────┘  │ 全部 0.69，P10–P90 0.37–0.90              │
⚠ 兩份都是 short read，只當參數來源    └──────────────────────────────────────────┘
long read：小鼠黑色素瘤 ONT 每株 0.62、HG008 0.62–0.66（+ subagent 新搜尋結果）
```

### 第 8 頁 sweep-topology：只調 truncal 比例 0.37–0.90，樹形不變

```
固定：3 clone、1,000 SNV、40×、purity 1；只變 truncal 比例（10,000 次，實際結果）
  直線 ●→●→●   66.2%        分支 ●<●●   33.8%
  長條：5 個比例區間的直線 %（64–67%，幾乎一樣）
  另一條線：每個 subclone 的 SNV 數 285 → 72（只有這個變）
```

### 第 9 頁 driver-matters：main clone 的 SNV 數不決定後代，driver 才會

```
左：同一棵樹，main 的 ★ 數 6 vs 12（示意）→ 後代一樣
右：main 帶 driver ★(紅框) → subclone 長大；帶 mutator → subclone ★ 變多
證據：Roerink P1 MMR 缺失 72,398 vs P2 22,291；直線/分支和突變量無關 p = 0.594；
      diplosim 沒有 driver → 比例要落在證據範圍（0.37–0.90），不能亂調
```

### 第 5–9 頁製作與檢查紀錄（2026-11-27）

- 五頁各由一個 subagent 製作：gen_truncal_def.py、gen_cancer_process.py、gen_real_data.py、gen_sweep_topology.py、gen_driver_matters.py。第 7 頁 long read 結果由另一個 subagent 搜尋（`research/literature/surveys/truncal_fraction_sc_longread_2026-11-27/longread_search_2026-11-27.md`）。
- main agent 檢查 W-2：定義 → 什麼讓它高低 → 真實資料範圍 → diplosim 只改 SNV 數 → 真正影響後代的是 driver，講得通。`check_slides.py --titles`：9 頁 0 錯誤。
- 前 4 頁用線上版（使用者已把 isa-evidence 移到第 2 頁），只改頁尾為 n / 9；大綱第 2 項改成「→ 第 5–9 頁」，講稿同步。本地 gen_outline.py 等前 4 頁的產生器尚未同步這些線上改動。
- 發佈 Version 24。
- 第 9 頁的「加實線圈的星＝driver」「加虛線圈的星＝mutator」：使用者 2026-11-27 同意，已加進 ICONS.md。
- 未解：第 5 頁節點沒標 CCF（示意頁，只放 6／2／2／10）。第 8 頁兩種樹形沒分 HP1／HP2 畫（BIO_DRAWING_RULES C-1），因為這頁只比樹形。
- 2026-11-27 使用者問「第八頁的實驗是沒意義嗎」後要求改第 8、9 頁：第 8 頁標題改成「diplosim 的缺口：truncal 比例只改 SNV 數，不連動樹形」，結論列改「樹形不變是程式設計使然…；不代表真實腫瘤」；第 9 頁證據第 3 行換成 PCAWG subclone 數 0→3、比例 1.00→0.35〔再分析〕，結論框加「比例也不連動樹形」。依據 `research/literature/surveys/truncal_rate_timing_2026-11-26/summary.md` 第 9 節。截圖檢查無重疊；check 9 頁 0 錯誤；發佈 Version 25。
- 2026-11-27 使用者覺得「太早針對 truncal 比例做真實模擬，只要說明不是固定值」→ 精簡：正文只留第 5 頁 truncal-def（說明列改成「比例會因癌化前時間長短、有沒有經過瓶頸而高低不同，所以不該是固定值」）與第 6 頁 real-data（標題改「truncal 比例不該固定 0.5：真實資料中位數 0.69，多在 0.37–0.90」，底部加「→ 建議：0.5 沒有根據（CONIPHER 預設），改成每次在 0.37–0.90 隨機產生；下一步改看 clone 數」）。cancer-process、sweep-topology、driver-matters 移到第 7–9 頁附錄（眉標「附錄：truncal 比例」，deck.json 加 s5）。大綱第 2 項改「→ 第 5–6 頁」。check 9 頁 0 錯誤；發佈 Version 26。
- 2026-11-27 使用者：「第七頁的流程圖下面畫hg008的整套突變流程參考」→ subagent 改 gen_cancer_process.py：上方通用流程（示意）壓矮，下方加對齊的「HG008 實際例子」五欄（病人、driver、治療與瓶頸、建株、之後生長，各標論文／實測／推論）；舊 ↑／↓ 兩欄縮成一行，「速率固定時不改比例」註腳拿掉。main agent 修正「8 株樹 truncal 12,580 個 SNV」→「8 株樹共 12,580 個 SNV、truncal 占 62–66%」。check 9 頁 0 錯誤；發佈 Version 27。未放：藥名、2020-12 切除日期、培養中的 WGD（空間不夠）。
- 2026-11-27 使用者：「還是恢復到之前的樣貌」→ gen_cancer_process.py 換回加 HG008 軌道前的版本（subagent 留的備份），重新產生；check 9 頁 0 錯誤；發佈 Version 28。
- 2026-11-27 使用者：「第七頁的比例變高變低區域刪掉描述，都沒調查清楚給我看」→ 刪掉 ↑／↓ 兩欄與「速率固定時不改比例」註腳（全文核對見 `research/literature/surveys/truncal_rate_timing_2026-11-26/summary.md` 第 10 節：→ 比例高低的連結是推論）；標題改成定義句「癌化過程：共同祖先之前的突變都算 truncal，之後的算 subclonal」；講稿改寫，說明高低因素尚未核對。check 9 頁 0 錯誤；發佈 Version 29。
- 2026-11-27 使用者：「照表修改第五、七頁，改完直接發佈，並多開subagent來執行」→ 2 個 subagent 照 `research/literature/surveys/truncal_rate_timing_2026-11-26/truncal_flow_check.md` 第 6 節判定表改：第 5 頁分「真值（MRCA 帶的 SNV ÷ 全部）」與「觀測（單一 bulk clonal ÷ 全部，常偏高，LOH 時偏低）」，MRCA＝所測細胞的共同祖先，刪掉未核對的因果說明列；第 7 頁 ①②③ 改成重疊的三條帶、多個 driver、signature 全程、④ 改成「sweep／瓶頸／取樣定 MRCA 時間點」、MRCA 後可分支、兩個括號照表改寫。main agent 再把「matched normal 扣掉早期突變」標〔推論〕（依據是博士論文＋推論），Dentro 26% 補「前列腺 5 例」。改前備份：scratchpad `gen_truncal_def.before_verify.py`、`gen_cancer_process.before_verify.py`。check 9 頁 0 錯誤；發佈 Version 30。
- 2026-11-27 使用者：「重畫報告第七頁的癌化流程，之前的老化，化療，環境，signature怎麼沒有顯示出來，你應該是要畫成平行線才對啊」→ subagent 改 gen_cancer_process.py：上方三條帶子換成 5 條平行時間線（共用 MRCA 虛線，左欄寫名稱）：老化（clock-like SBS1／SBS5）全程均勻★；環境（吸菸、UV）早密、MRCA 後疏，註「多在早期 clonal〔論文〕」；化療（HG008：platinum）只在 MRCA 前一段治療期有★、其餘淡虛線，註「HG008 例：truncal 有、private 沒有〔實測〕；特例，非通則」；其他 signature（APOBEC）早稀晚密、延續到 MRCA 後，註「早→晚增加〔論文〕」；driver 三個實線圈星，含 MRCA 後一個，註「多個，散在各段〔論文〕」。頁首改「各突變來源同時進行，不是串聯〔論文〕」，加「時間 →」。譜系線、兩個括號、sweep／瓶頸／取樣註保留；拿掉 ①–⑤ 編號（帶子已不存在）。畫布 1200×516。講稿改配合平行線。改前備份：scratchpad `gen_cancer_process.before_parallel.py`。check 9 頁 0 錯誤；老化副標由 SBS1／SBS5 改成 CpG>TpG（Gerstung 原文用語）；發佈 Version 31。
- 2026-11-27 使用者：「改成突變特徵（signature）並發佈」→ 第 7 頁線名改「其他突變特徵／（signature）APOBEC」，講稿同步；check 9 頁 0 錯誤，截圖無重疊；發佈 Version 32。
- 2026-11-28 使用者：「重新設計第七頁，沒有美感，每一個突變因素累積在mrca(main clone)上的突變數量，都有個圖像icon來表示，現在目前頁面太混亂，並且先完全不要出現任何文字，除了突變特徵，mrca,subclone等以外」。選定草圖：左邊 2×2 四個來源（⌛老化大、☀🚬環境中、💊化療小、🧬突變特徵中）匯入中央 ◯MRCA，再分到 2 個 ●subclone；圖示大小＝多寡，無數字。→ gen_cancer_process.py 整頁重做：拿掉 5 條平行時間線、譜系線、括號、頁首句、〔論文〕標籤、「示意」tag、「時間 →」。四個 SVG 圖示（沙漏、太陽＋香菸、膠囊、DNA 雙螺旋），大小大／中／小／中；各送出 4／3／1／3 顆紅星沿線匯入 MRCA（外側兩個走中間直線通道，內側兩個走弧線）；MRCA 大白圓內 11 顆紅星；箭頭分到 c1、c2 兩個 subclone，各帶 2 顆自己的新星。圖上文字只剩 老化、環境、化療、突變特徵、MRCA、subclone。標題改「累積到 MRCA 的突變從哪裡來」；講稿改寫（示意、大小非實測、皆 somatic、老化與環境在癌化前就累積、HG008 化療 truncal 有 platinum／private 沒有〔實測〕特例、MRCA 後的算 subclonal）。四個新圖示加進 ICONS.md。改前備份：scratchpad `gen_cancer_process.before_icons.py`。check 9 頁 0 錯誤；截圖無重疊。發佈 Version 33。
- 2026-11-28 使用者：「刪掉突變特徵，並把圖片中的這些特徵，畫容易突變甚麼，老化你說是cpg變成tpg這樣，依樣都是用圖案表示」→ gen_cancer_process.py：刪掉突變特徵 DNA 圖示、標籤和它的 3 顆星；MRCA 星改 8 顆（4＋3＋1）。左邊改成縱向三列（老化沙漏大／環境太陽＋香菸中／化療膠囊小），每個圖示旁加鹼基改變小圖（鹼基方塊，突變格紅框 → 改變後的字母紅色）：老化 CG→TG、UV TC→TT、吸菸 CC→CA、platinum CC→CT；環境兩條線匯成一條帶 3 顆星。依據 COSMIC v3.2 簽名矩陣（MutationalPatterns 3.4.1 get_known_signatures：SBS1、SBS7a、SBS4、SBS31）。圖上文字只剩 老化、環境、化療、MRCA、subclone 與鹼基字母。講稿刪突變特徵／APOBEC 段，加各來源的鹼基改變樣式。ICONS.md：DNA 雙螺旋移到「不要用」，新增「鹼基改變」一列。改前備份：scratchpad `gen_cancer_process.before_bases.py`。check 0 錯誤；截圖無重疊。發佈 Version 34。
- 2026-11-28 使用者：「重新設計第六頁，太多沒用數字和文字，只要顯示不同癌腫的統計範圍就好，並簡單說明truncal比例最小範圍到最大範圍就好，而不是固定值」→ gen_real_data.py 整頁重做：只留 11 個癌別的範圍圖（每列一條 P10–P90 線＋中位數黑點，依中位數排序），PCAWG 全部 P10–P90 畫成淡黃背景帶，上方大字「0.37 – 0.90：是範圍，不是固定值」（數字從 tsv 讀），紅色細虛線「舊 0.5」；x 軸 0–1、軸名「truncal 比例」；底部一行圖例「＝P10–P90　●＝中位數」與右下「PCAWG，short read」。拿掉 TRACERx 列、IQR 粗條、n=、右側中位數、長圖例、⚠ 框、long read 說明框、建議列、「實際結果」tag、nrpcc／再分析說明字；這些細節移到講稿（再分析未校正、TRACERx 0.69、long read 約 0.6、隨機取值是週會方案未決定）。標題改「truncal 比例：每種癌都不一樣，是一個範圍」。改前備份：scratchpad `gen_real_data.before_simple.py`。check 9 頁 0 錯誤；截圖無重疊。發佈 Version 35。
- 2026-11-28 使用者：「第五頁也是重新設計，過多文字，留下圖片簡單表示就好」→ gen_truncal_def.py 整頁重做：上方 MRCA 大白圓（6 顆紅星）→ 箭頭 → subclone（c1 色，2 顆新星）→ 箭頭 → subclone（c2 色，2 顆新星），風格同第 7 頁；subclone 只畫新的星（淡紅星在 ICONS.md 是弱 call，所以不畫淡色的繼承星）。下方 10 顆星排一排，每顆星的底色方塊對應它來自哪個圓（白＝MRCA、c1、c2），括號標 truncal（6，紅）／subclonal（4），右邊大字「6 ÷ 10 = 0.6」。拿掉左右分欄、正常細胞、細胞列、說明框、真值／觀測框、「示意」tag、caption。圖上文字只剩 MRCA、subclone、truncal、subclonal、6 ÷ 10 = 0.6。標題改「truncal 比例：MRCA 帶的 SNV 占全部的比例」。原細節移到講稿（MRCA 定義〔論文〕、示意數字、真值定義、單一 bulk 常偏高 Dentro 2021 前列腺 5 例 26%〔論文〕、LOH 偏低、matched normal 扣掉〔推論〕、下一頁看範圍）。注意：使用者要求不放「示意」tag，和 report_rule E-1 不同，改由講稿說明是示意。改前備份：scratchpad `gen_truncal_def.before_simple.py`。check 9 頁 0 錯誤；截圖無重疊。發佈 Version 36。
- 2026-11-28 使用者：「第八頁幫我重新設計圖片，只留下相關數字和圖片，文字只有模擬固定參數，並簡單表示不同truncal比例，不同演化樹的比例」→ gen_sweep_topology.py 整頁重做：頂端一條「模擬固定參數：3 個 clone｜1,000 個 SNV｜深度 40×｜purity 1.0｜10,000 次」；左邊兩個樹圖示框（直線：MRCA 白圓 → c1 subclone → c2 subclone；分支：MRCA 分出 c1、c2），框底色＝長條顏色（直線 c5、分支 c3），框內大字全部 66%／34%（ALL 列），上方標 0.37–0.90；右邊 5 條 100% 堆疊長條（區間 0.37–0.48 … 0.80–0.90），長條上直接寫百分比（67%｜33% 等），軸標「truncal 比例」。數字全從 summary_by_bin.tsv 讀。拿掉 CCF 中位數、「M＝main」、次數分數、SNV 數折線、模擬次數列、結論列、「實際結果」tag。圖上文字只剩固定參數列、區間數字、百分比、truncal 比例、MRCA、subclone。標題改「只改 truncal 比例：演化樹比例幾乎不變」。講稿承接細節（真值樹沒重建 Q3、直線 64–67%、程式順序 topology.rs:109 → evolution.rs:273、SNV 數中位數 285 → 72、PCAWG subclone 越多 clonal 比例越低〔再分析〕見下一頁）。改前備份：scratchpad `gen_sweep_topology.before_simple.py`。check 9 頁 0 錯誤；截圖無重疊。發佈 Version 37。
- 2026-11-28 使用者：「先把第九頁的畫出turncal比例多，subclones數量少，turncal比例少，subclones數量多兩種示意圖，不要有文字，只能有main clone,subclone,和簡單數字就好，其他都不要畫」→ gen_driver_matters.py 整頁重做：左右兩格，中間細分隔線。左：main clone 大白圓 8 顆紅星 → 1 個 subclone（c1，2 顆新星），下方「8 ÷ 10 = 0.8」（8 紅色）。右：同尺寸 main clone 3 顆紅星 → 3 個 subclone（c1、c2、c3，各 2、2、3 顆新星），下方「3 ÷ 10 = 0.3」（3 紅色）。風格同第 5 頁。拿掉 driver／mutator 圖示、基準樹、證據列、結論框、「示意」tag。圖上文字只剩 main clone、subclone、兩個算式。標題改「truncal 比例 vs subclone 數」。講稿改寫：示意；4 個資料集（PCAWG、TCGA Raynaud、TRACERx421、Liu 2020）整體趨勢 ρ 約 −0.55 到 −0.80〔再分析〕；相關不是因果，重建方法、算術、sweep 分不開；例外：PCAWG 1 個 subclone 的比例 P10–P90 為 0.46–0.89（依據 `research/literature/surveys/truncal_vs_subclones_2026-11-28/summary.md`、`lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/`）。改前備份：scratchpad `gen_driver_matters.before_two.py`。check 9 頁 0 錯誤；截圖無重疊。發佈 Version 39（線上曾被刪除，使用者要求加回第 9 頁）。
- 2026-11-28 使用者：「照草圖做第十頁，先不加liu 2020」（草圖：truncal 比例 vs subclone 數，PCAWG／TCGA／TRACERx 三條線，旁標資料名、樣本數、ρ）→ 新頁 `subclone-evidence`（gen_subclone_evidence.py），眉標「附錄：truncal 比例」，標題「真實資料：subclone 越多，truncal 比例越低」。**形式：3 個並排小圖**，共用 y 軸 0–1，各自 x 軸用原本分組：PCAWG 0／1／2／3+；TCGA 0／1／2／3／4+；TRACERx 0–2／3–5／6–9／10–14／15+。理由：TRACERx 多區域的 subclone 數大很多，分組和 0／1／2／3+ 不相容，硬併會改掉原分組。點＝各組中位數，粗線；顏色 c5（PCAWG）、c6（TCGA）、ink（TRACERx），刻意不用藍／橘，因為本冊藍／橘＝HP1／HP2（F-3）。圖上文字只有軸名、刻度、資料名（樣本數）、ρ，右下最小字「short read，再分析」。數字全從檔案讀：PCAWG `lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/ratio_by_subclones.tsv`（A、all：1.00→0.75→0.53→0.36，n = 1,901）；**PCAWG 整體 ρ = −0.56 是產生器現算**（README 沒有整體 ρ）：用 `tools/pcawg_truncal_vs_subclones.py` 的 load（preferred、nrpcc ≥ 10）讀 PCAWG open 表，原始 num_subclones vs clonal 比例的 Spearman，沒算 permutation p。TCGA `2026-11-28_tcga_raynaud_truncal_vs_subclones/clonal_by_clones.tsv`（all：1.00→0.75→0.52→0.24→0.12，n = 5,056），ρ = −0.57（spearman.tsv）；**Raynaud 的 clone 數含 clonal 根，subclone 數＝clone 數 − 1**（1–5+ → 0–4+）。TRACERx `2026-11-28_tracerx_truncal_vs_subclones/truncal_by_subclones.tsv`（all：0.94→0.84→0.75→0.61→0.50，n = 401），ρ = −0.57。講稿：三資料趨勢；控制後仍在（PCAWG 21／21 癌別負；TCGA 偏 ρ −0.57、29／29 癌別負；TRACERx 控制區域數 −0.56、再加 purity、TMB −0.68）；相關非因果；Liu 2020 下次說明；short read 再分析。slidekit.py ORDER／SECTIONS 加這頁；本地 deck.json order 加在最後。**未解：前 9 頁 HTML 頁尾仍是「n / 9」，check 報 9 個 P-4 錯**（頁碼由 slidekit 依 ORDER 算，但前 4 頁是線上版、本地產生器未同步，不能直接重跑；本次未改其他頁）。截圖無重疊。發佈 Version 40（同時把前 9 頁頁尾改為 n / 10；以線上最新版為底，本地 project/ 已同步成線上版）。
- 2026-11-28 使用者：「Liu 的腫瘤間相關，ρ −0.55 也放上統計圖，放第十頁，代表這四種資料使用同個統計方法，都有這傾向」→ gen_subclone_evidence.py 加第 4 格「Liu 2020（278）」，ρ = −0.55，顏色 c2（紫，避開 HP1 藍／HP2 橘，也和 c5、c6、ink 不同）。**版面：一列 4 格**，共用 y 軸 0–1；格寬依類別數（至少 4 格單位）分配，避免 TRACERx 5 個刻度擠在一起。**Liu 腫瘤間**：沿用 `tools/liu2020_truncal_vs_subclones.py` 的 B（每腫瘤取有效 pipeline 平均，需 ≥ 10 條，實際 10–20 條），293 個腫瘤納入 278 個；產生器現算 ρ 並 assert 等於 `between_sample.tsv` 的 −0.554。x 軸＝平均 clone 數 − 1（PhyloWGS Subclones、n_clusters 都含 clonal 群）。**分組規則（看結果前寫定）**：四捨五入（0.5 進位）到整數，分 0／1／2／3+，n < 10 的組不畫；每組畫中位數。結果：0 組 n = 25、0.83；1 組 n = 194、0.69；2 組 n = 55、0.61；**3+ 組 n = 4（中位數 0.65）不畫**，x 軸只有 0／1／2。分組中位數另寫 `lab_report/sim_vs_real/2026-11-28_liu2020_truncal_vs_subclones/between_tumour_by_subclones.tsv`（新檔），README 末尾加「第 10 頁用的腫瘤間分組」。講稿：四份資料同一統計方法（Spearman，subclone 數 vs truncal 比例）都負相關；Liu 2020 是前列腺癌、278 個腫瘤、每腫瘤最多 20 種流程取平均的腫瘤間結果；同一腫瘤只換流程 ρ −0.80（讀 within_sample.tsv），方法本身也會產生這個趨勢，相關不等於因果；刪掉「Liu 2020 下次再說明」。其他講稿保留。改前備份：scratchpad `gen_subclone_evidence.before_liu.py`、`subclone-evidence.before_liu.html`。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 41。
- 2026-11-30 使用者：「把單細胞結果加到第十頁，只能有數字和圖片」→ gen_subclone_evidence.py 在右邊加 2 格，用灰色虛線和左邊 4 格 bulk 分開：**Morita（81）**ρ = −0.56（c1）。x 是單細胞樹的葉節點數 K2，y 是同一病人獨立的 bulk truncal 比例，分組 1／2／3+。3+ 是把原表的 3／4／5+ 合併（n = 9／2／1），理由是和 PCAWG 的 3+ 一致，合併後 n = 12，中位數 0.39；1 組 0.80、2 組 0.50。**Miles（111）**ρ = −0.45（c3）。x 是作者數的 clone 數 K，y 是單細胞 truncal 比例，用原表分組；照 Liu 的規則，n < 10 的組不畫，所以 1（n = 2）、2（n = 7）不畫，只畫 3–4／5–8／9+（0.33／0.00／0.00）。單細胞那組的 x 軸名是「clone 數」，旁邊放三個小細胞圓（ICONS.md：細胞＝圓）；bulk 組仍是「subclone 數」。每格標頭改成三行：名稱、樣本數、ρ，都放在圖框上方，避免線穿過文字。「short read，再分析」移到左下。講稿加單細胞段：clone 數由單細胞直接數，偏相關 −0.51／−0.29，只有 driver panel、血液腫瘤，數值只看方向。數字都從 `lab_report/sim_vs_real/2026-11-28_morita2020_sc_truncal_vs_clones/`、`2026-11-28_miles2020_sc_truncal_vs_clones/` 的檔案讀。改前備份：scratchpad `gen_subclone_evidence.before_sc.py`、`subclone-evidence.before_sc.html`。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 42。
- 2026-11-30 使用者：「你要改成subclones數一同比較」→ 單細胞兩格的 x 軸改成 subclone 數，不算 main clone；整頁只用一個軸名「subclone 數」，置中；三個小細胞圓留在單細胞組下方當標記。換算方式：
  - **Morita：** 照 lab report 的 def2（只有葉節點算 clone，第一個分岔前是主幹）。直線樹（K2 = 1）只有 main clone，算 0 個 subclone；有分岔時每個末端算 1 個 subclone，算 K2 個。分岔樹至少有 2 個末端，所以沒有 1 這組。分組 0／2／3+：n = 43／26／12，中位數 0.80／0.50／0.39。這個換算和 K2 單調一致，所以 ρ −0.56 不變。另一種換算是把非主幹的基因節點全部算成 subclone（n_mut − n_truncal2，ρ −0.51），沒有採用，原因是它和 def2 不一致。
  - **Miles：** K 含 main clone，和 Raynaud 一樣，subclone 數 = K − 1。原表分組整體減 1，變成 0／1／2–3／4–7／8+；n < 10 的 0、1 兩組不畫。ρ −0.45 不變。
  - 講稿同步。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 43。
- 2026-11-30 使用者：「這些數字都刪掉」（指各格名稱下的樣本數）→ 6 格的樣本數從圖上刪掉，講稿保留。標頭只剩名稱和 ρ；圖框頂端恢復到 y = 80。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 44。
- 2026-11-30 使用者：「幫我把第三頁的第三步去掉」→ 第 3 頁 hp-flow 刪掉第 3 步（參考樹格：main clone、3 號株、1、2、7／5、8／4、6 號株）和指向它的箭頭。上排剩 2 格，整組置中（平移 207.5）；轉彎箭頭改從第 2 格下方接到下排。原第 4–7 步改編號成 3–6，講稿刪掉第 3 步那句並同步改編號。**直接改線上版 HTML**，因為 gen_hp_flow.py 和線上版早已不同步（標題、格寬都不同），不能重跑。改前備份：scratchpad `hp-flow.before_drop3.html`。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 45。
- 2026-11-30 使用者：「報告第一頁大綱第三點去掉，因為進度還沒那個快可以驗證，還有最下面的暫停hapclone實驗」→ 第 1 頁大綱刪掉第 3 項「探索驗證方式（未開始）」和最下面的「暫停 haploclone 新實驗」列，svg 高度從 600 改成 314。講稿改成「三項待辦，這週報告前兩項」；「第 3 頁放上週那棵樹」改成「第 2、3 頁講這個流程」（第 3 頁的樹已刪）；刪掉第三項和 haploclone 兩句。直接改線上版 HTML，因為 gen_outline.py 不同步。改前備份：scratchpad `outline.before_trim.html`。check 10 頁 0 錯誤；截圖無重疊。發佈 Version 46。
- 2026-11-30 使用者：「第一頁報告中的第一項文字重改成hg008 8株演化樹中的hp對齊流程」→ 大綱第 1 項改成「HG008 8 株演化樹中的 HP 對齊流程」，講稿不變。check 10 頁 0 錯誤。發佈 Version 47。
- 2026-11-30 使用者：「第一頁中的第二項多加truncl比例對真實腫瘤演化的影響」→ 大綱第 2 項標題下面加一行副標「truncal 比例對真實腫瘤演化的影響」（20 px、ink2 色）。注意：證據只有相關，「影響」是使用者指定的用字。check 10 頁 0 錯誤。發佈 Version 48。
- 2026-11-30 使用者：「11頁標題大概寫diplosim的模擬改進，左邊畫truncl比例是有一定的範圍，不是固定值，右邊畫依照truncl比例，sublones數量也跟著調整，不該隨著clone數量固定了，一樣畫示意圖就好，不要有文字」→ 新頁 `sim-improve`（gen_sim_improve.py），眉標「附錄：truncal 比例」，標題「diplosim 的模擬改進」。
  - 左邊：上面一條 0–1 軸，0.5 一個點，打紅色 ✕（現在固定 0.5）。往下的箭頭接到下面一條軸：0.37–0.90 的淡黃帶（PCAWG P10–P90，和第 6 頁同一組數字），帶裡有 6 個點，代表每次隨機產生的值（示意）。
  - 右邊：三列 0.8／0.5／0.3。main clone 白圓裡分別畫 8／5／3 顆星，各分出 1／2／3 個 subclone（c1／c2／c3），右邊大字寫 1／2／3。
  - 圖上只有數字。講稿寫明：這是週會的候選改法，還沒決定、沒實作（M1）；數字是示意；clone 數變動、固定每個 subclone 突變數時，負相關會自然出現；bulk 觀測值偏高，要用同一套重建比較（Q3）；相關不等於因果。
  - slidekit ORDER／SECTIONS 加這頁。線上版 deck.json 的 order 加 sim-improve，前 10 頁頁尾 n / 10 → n / 11，本地 project/ 同步。check 11 頁 0 錯誤；截圖無重疊。發佈 Version 49。
- 2026-11-30 使用者：「右邊的圖不要畫箭頭，因為沒有證據說truncl比例會影響演化樹」、「畫幾個subclones就好」→ 第 11 頁右邊拿掉 main clone 到 subclone 的箭頭和連線，改成每列 main clone 旁邊並排 1／2／3 個 subclone 小圓。講稿改成「只畫兩者一起出現，沒有畫誰造成誰」。check 11 頁 0 錯誤；截圖無重疊。發佈 Version 50。
- 2026-11-30 使用者：「把大綱第二項的「影響」改成「關係」」→ 副標改成「truncal 比例與真實腫瘤演化的關係」。check 11 頁 0 錯誤。發佈 Version 51。（第一次發佈漏帶 url，另外產生了一個獨立 artifact UQY36s78sPhEstCbWQ8txh。）
- 2026-11-30 使用者：「把這個比較做成一頁投影片放進週報，放在第八頁後面，一樣數字和圖片就好，不要有文字」→ 新頁 `sweep-vs-real`（第 9 頁，subagent 製作，gen_sweep_vs_real.py）：上方圖例（直線樹、灰色 ?、分支樹圖示、n = 樣本數）；三組 100% 直立長條：diplosim 5 區間（64–67%）｜TCGA N=3 三分位（16／9／7%，n=375）｜TRACERx N=3 三分位（33／17／33%，n=6）；組名旁整體直線 %（66／11／28%）。灰色＝PhyloWGS 前 50 棵樹意見不一。資料 `lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/`。百分比取整數（TCGA 第三區間 7.47% 寫 7%）。slidekit ORDER 加這頁；其他頁頁尾改 n / 12（直接改 html）；deck.json order 加 sweep-vs-real；第 8 頁講稿「下一頁再講」改「第 10、11 頁再講」。check 12 頁 0 錯誤。發佈被權限檢查擋下，本地已改、線上未更新。
- 2026-11-30 使用者：「左邊不用diplosim比較，只留下其他資料集的樹」→ gen_sweep_vs_real.py 刪掉 diplosim 組，只留 TCGA、TRACERx 兩組（每條加寬、整組置中）；講稿改成「上一頁 diplosim 是 66%」帶過。check 12 頁 0 錯誤；截圖無重疊。發佈 Version 53（第 9 頁新增＋全冊頁尾 n / 12 一起上線）。
- 2026-11-30 使用者：「先把第九頁問號，給變成同時有直線和分支的演化樹類型，不分clone數量，簡單畫個先分支在直線的樹」→ 資料改用 N≥3 全部樹（class_by_truncal_tertile.tsv 的 N_set N>=3）；灰色段改為混合樹（Tree score r 0.25–0.75），圖例「?」換成先分支再直線的樹圖示（MRCA→c1、c2，c2→c6）；長條內加分支／混合 %；標題改「真實資料（≥3 個 clone）：各 truncal 區間直線樹都少」；講稿改寫。check 12 頁 0 錯誤；發佈 Version 54。
- 2026-11-30 使用者：「把 Morita 2020 也加進第九頁當第三組」→ 加第三組 Morita 2020（AML 單細胞 SCITE 樹，truncal 用 bulk VAF；資料 lab_report/sim_vs_real/2026-11-30_morita2020_truncal_vs_treeshape/，N≥3 三分位 13／55／90% 直線，n=15／20／21，整體 57%）；長條縮窄（STEP 120、BW 90、GG 50）；標題改「真實資料（≥3 個 clone）：bulk 重建直線樹少，單細胞樹直線多」；講稿加 sibling VAF 上限造成的循環限制。check 12 頁 0 錯誤；發佈 Version 55。
- 2026-11-30 使用者：「把morita從第九頁刪掉」→ 刪掉 Morita 組，回到 TCGA、TRACERx 兩組（STEP 150、BW 104、GG 70）；標題回到「真實資料（≥3 個 clone）：各 truncal 區間直線樹都少」；講稿刪掉 Morita 句。Morita 結果仍留在 lab_report。check 12 頁 0 錯誤；發佈 Version 56。
- 2026-11-30 使用者：「把資料集名稱旁的%刪掉」→ 刪掉組名旁的整體直線 %（TCGA 6%、TRACERx 3%），組名置中。check 12 頁 0 錯誤；發佈 Version 57。
- 2026-11-30 使用者：「刪掉第九頁的所有樣本數n關鍵字」→ 刪掉圖例「n = 樣本數」和每條長條下的 n=；軸標「truncal 比例」上移補空。check 12 頁 0 錯誤；發佈 Version 58。
- 2026-12-01 使用者：「報告第三頁的第五步中的第五株藍色的hp1和橘色的hp2對調上下」→ 第 3 頁 hp-flow 第 5 步 5 號株：藍（hp1）改到下、橘（hp2）改到上；紅星跟著藍條下移 22 px，維持「SNV1 在 hp1」，也和第 3、4 步 5 號株「下面那側＝hp1」一致。直接改 HTML（gen_hp_flow.py 不同步）。講稿不變。改前備份：scratchpad `hp-flow.before_swap5.html`。check 12 頁 0 錯誤；發佈 Version 66。
- 2026-12-01 使用者：「幫我把上面步驟寫在講稿裡面」→ 第 3 頁講稿改成 6 步白話說明（8 株細胞／每株各自分相／用錨點對齊／看 SNV1 在哪一側／轉換後比較，含 5 號株 hp1 畫在下面的意思／全部結果）；結尾 98.6% 分支 SNV 與「hp1 不是爸媽那條」保留。線上標題已由使用者在頁面改成「main clone SNV 傳到各8株，還在同一條 HP 嗎？」，保留。本地 project/ 已同步線上版。發佈 Version 70。
- 2026-12-01 使用者：「把資料名和癌腫放到講稿」→ 第 11 頁 subclone-evidence 講稿開頭加 6 個資料集的癌種：PCAWG 泛癌種 WGS（21 個癌別 n ≥ 30）、TCGA Raynaud 泛癌種 WES（29 個癌別）、TRACERx 非小細胞肺癌（LUAD 228／LUSC 128／其他 45）、Liu 2020 前列腺癌、Morita 2020 AML、Miles 2020 骨髓系混合（AML 60、sAML 14、MPN 11、CH 9、其他 5、對不到 12）。依據各 lab_report README 與癌別表。圖不變。發佈 Version 71。注意：gen_subclone_evidence.py 的講稿未同步，重跑會蓋掉這段。
