# 讓模擬更真實：腫瘤演化過程與觀測過程（2026-11-26）

**目的：** 讓 diplosim 描述一般腫瘤的演化過程，不過度配合單一癌別（HG008 胰臟癌細胞株）。這份文件只整理知識與候選方向，方案由週會決定（M1）。接續 `hg008_evolution_knowledge_2026-11-26.md`。

**結論：**
1. 真實的演化歷程多半是分支的；單一 bulk 樣本看到的樹多半是直線、truncal 偏高。兩者之間隔著一串觀測步驟。
2. clone 數、truncal 比例、直線或分支，都是「演化過程＋觀測過程」一起產生的**輸出**，應該拿來和真實資料比，不應該設成輸入。
3. diplosim 現在只有「依深度抽 read」這一步，沒有演化過程（生長、選擇、滅絕），也沒有其他觀測步驟。

**方法與證據等級：** 4 個 subagent 分頭查（演化過程模型、跨癌別分布、觀測過程、HG008 本機計算）。標〔核對〕的是 subagent 從全文逐句擷取，暫存在 scratchpad；標〔subagent 擷取〕的是網頁摘要工具轉述，引用前要回原文核對。文獻大多是 short read，只能當參數來源或機制說明，不能當驗證參考（需求表）。

## 1. HG008 新增的實測證據

- truncal SNV 有 platinum signature（SBS31 0.20、SBS35 0.15），private 沒有。8 株的共同祖先活在化療之後，表示化療後經過一次單細胞瓶頸或 sweep〔實測〕`lab_report/hg008_tree/2026-11-26_hg008_signature_batch/`。
- 樹形不照挑株批次（第 14、19 代）分；private 數和挑株後代數無關（Spearman ρ = −0.34，p = 0.41）〔實測〕同上。
- 這把 `hg008_evolution_knowledge_2026-11-26.md` 的解釋 A（瓶頸與選擇）從「中」提高為「有直接的突變證據」。但瓶頸是在病人體內還是在建株初期，分不出來。

## 2. 演化過程：模擬器該有哪些機制

| 過程 | 證據 | 對樹的影響 | 備註 |
|---|---|---|---|
| 生長與死亡（新 clone 隨機滅絕） | 分支過程的標準結果：新 clone 存活機率約 (b−d)/b〔推論〕；demon 分析排除「長不到 10 顆細胞就滅絕」的 clone〔程式說明，subagent 擷取〕 | 多數新 clone 消失，留下的樹比全部歷程簡單 | — |
| driver 選擇 | 每個 driver 優勢約 0.004（Bozic 2010, doi:10.1073/pnas.1010978107〔subagent 擷取〕）；可測到的受選 subclone 優勢 >20%、都出現得早（Williams 2018, doi:10.1038/s41588-018-0128-6） | 強選擇造成 sweep → 主幹長、樹偏直線 | 估計值相差約 50 倍，而且都受偵測力影響，應該設成範圍，不設單一值 |
| 中性 passenger 累積 | 擴張後沒有選擇時，產生 1/f 低頻尾巴（Williams 2016, doi:10.1038/ng.3489）；但用 VAF 形狀判斷中性不可靠（Tarabichi 2018, doi:10.1038/s41588-018-0258-x） | private 突變多、大多測不到 | 每次分裂的突變數牽涉突變速率，目前暫停，只當背景 |
| 空間結構（選配） | 不同空間結構可產生 4 種演化模式（Noble 2022, doi:10.1038/s41559-021-01615-9）；邊緣細胞分裂較快（Lewinsohn 2023〔subagent 擷取〕） | 混合均勻 → sweep 多、直線；邊界生長 → 早期分支多，但在 bulk 中 CCF 低 | 適合做成情境開關，不當預設 |
| 間斷事件 | 胰臟癌三分之二有複雜重排（Notta 2016, doi:10.1038/nature19823）；TNBC 的 CNA 在短期內爆發（Gao 2016, doi:10.1038/ng.3641） | 主幹很長 | 需要 CNA，現階段只做 SNV，不在範圍內 |
| 瓶頸（治療、轉移、建株） | HG008 的 platinum signature 在 truncal〔實測〕；NSCLC PDX 42 個中 28 個是單一 clone 植入（Hynds 2024, doi:10.1038/s41467-024-47547-3） | 把當時的多樣性壓成一個譜系，讓之前的突變全部變 truncal | — |

**現有模擬器的缺口〔程式〕：** 用 fitness 自己長出樹的工具（CHESS、demon、OncoSimulR）沒有 long read，大多也不輸出 clone tree；會輸出 clone tree 和計數的工具（Pairtree、CONIPHER、SMC-Het）沒有生長與選擇機制。diplosim 目前屬於後者。

## 3. 觀測過程：從真值歷程到觀測樹

| # | 步驟 | 效果 | 證據 | diplosim 現況 |
|---|---|---|---|---|
| 1 | 空間取樣（一個 biopsy） | clone 變少；沒有多區域時 76% 的 subclonal 突變看起來像 clonal（Jamal-Hanjani 2017, doi:10.1056/NEJMoa1616288〔核對〕）；可能出現假 cluster（Chkhaidze 2019, doi:10.1371/journal.pcbi.1007243〔核對〕） | 強 | 無 |
| 2 | 細胞株只抽 k 顆細胞、經過瓶頸 | 星狀加長主幹（Durrett 2013, doi:10.1214/11-AAP824〔核對〕） | 理論強 | 無 |
| 3 | 依深度、purity 抽 read，加偵測門檻（≥ 3 條 alt read） | 低 CCF 的 clone 消失；nrpcc 10 時只能偵測 CCF ≥ 30%（Dentro 2021, doi:10.1016/j.cell.2021.03.009〔核對〕）；40×、purity 1、二倍體時 nrpcc 20，CCF 約 0.15 以下開始漏〔推論〕 | 強 | 只有抽 read，沒有門檻 |
| 4 | variant calling 與 VAF 過濾 | CCF < 30% 的 subclone 平均漏掉 21% SNV（Dentro 2021〔核對〕） | 強 | 無 |
| 5 | 中性尾巴被分成假 clone | clone 數最多高估 4 倍；40× 時尾巴更難辨認（Caravagna 2020, doi:10.1038/s41588-020-0675-5〔核對〕） | 中強 | 無（屬於重建端） |
| 6 | clustering 合併相近的 clone、單樣本建樹 | clone 變少、樹偏直線、多個等價解（Salcedo 2024, doi:10.1038/s41587-024-02250-y；El-Kebir 2016, doi:10.1016/j.cels.2016.07.004〔核對〕） | 中 | 屬於重建端 |

- 已發表的 5 個生成器（SMC-Het、Pairtree、CONIPHER、PhyClone、CHESS）中，沒有一個同時有「空間取樣＋偵測門檻＋clone tree 真值」〔程式〕。
- 單樣本偏直線的原因〔推論〕：只靠 CCF 時，sum rule 只能證明巢狀，不能證明分支。PCAWG 用 phasing 發現兩個 subclone 是兄弟的機率是親子的 3.11 倍（Dentro 2021〔核對〕）。這是 HP／read 資訊可能幫上忙的地方。

## 4. 跨癌別分布（當範圍，不當目標）

| 統計 | 數字 | 來源 |
|---|---|---|
| 單一 bulk 的 subclone 數 | 0／1／2／≥3 個：23%／53%／21%／2.3%（n = 1,705，約 46×） | Dentro 2021〔repo〕 |
| TCGA 的 clone 數 | 1–28 個，95% 少於 8 個（n = 5,593，WES） | Raynaud 2018, doi:10.1371/journal.pgen.1007669〔核對〕 |
| 多區域 ccRCC | 每個腫瘤中位 4 個 clone（1–23，n = 106） | Turajlic 2018, doi:10.1016/j.cell.2018.03.043〔核對〕 |
| subclonal SNV 比例 | 肺鱗癌 6.1%、頭頸鱗癌 9.7%、子宮頸癌 20.6%、chromophobe RCC 45.2%、PanNET 46% | Dentro 2021〔核對〕 |
| TRACERx truncal 比例 | 中位 0.69 | `literature/surveys/truncal_fraction_2026-11-21/`〔repo〕 |
| 胰臟癌跨病灶 founder | 平均 64%（48–83%，n = 7） | Yachida 2010, doi:10.1038/nature09515〔核對〕 |
| 樹形 | 單區域看起來 73% 直線（TRACERx 421，repo 自算）；真實歷程多分支（兄弟 3.11 倍） | 〔repo〕；Dentro 2021 |

**subagent 建議的範圍（候選，帶到週會）：**
- subclone 數（不含主克隆）：1–4，偏向 1–2。觀察值是下限，深度越高 clone 越多。
- truncal 比例：0.4–0.95，中位約 0.65–0.7。單一樣本會高估約 0.1–0.25，所以真值參數可以比觀察值低。
- 分支：真值樹保留分支，讓兄弟分支在觀測層因 CCF 太低而測不到，不直接把「直線」設成輸入。
- 前例：PCAWG 自己的模擬用 CCF ~ U(0.1, 0.9)，subclone 數從 {0, 1, 2, 3+} 抽（Dentro 2021 STAR Methods〔核對〕）。

## 5. 候選方向（方案，帶到週會）

| 方向 | 核心想法 | 優點 | 風險 |
|---|---|---|---|
| A. 加觀測層 | 真值樹保留分支與小 clone；加步驟 2–4（抽細胞、偵測門檻、VAF 過濾） | 直接回答「觀察 ≠ 完整歷程」；不碰暫停項目；改動中等 | 參數範圍取自 short read 研究 |
| B. 參數改成跨癌別範圍 | clone 數、truncal 比例、分支機率從第 4 節的範圍抽，不用 HG008 的單一值 | 改動最小，避免過度配合 | 仍沒有演化機制，只是換來源 |
| C. 加演化過程 | 用 birth–death、driver 選擇、瓶頸長出樹，再接觀測層 | 每個參數都有生物意義 | 改動最大；會碰到暫停中的突變速率；參數難辨識 |

目前傾向：先做 A＋B，C 當延伸方向〔推論〕。

## 6. 待查

- Bozic 2010、Lewinsohn 2023、demon README 的引文是摘要工具轉述，要逐字核對。
- Andor 2016 各癌別分布、Turajlic 2018 各亞型比例、CONIPHER 2024 樹形統計、Dentro 2021 Fig 3B 的最低 CCF 分布：付費牆或只在圖中，沒取得。
- 大腸癌、乳癌的 truncal 比例 cohort 數字。
- HG008 的瓶頸發生在病人體內還是建株初期。
