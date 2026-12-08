# 突變速率與 timing 會不會改變 truncal 比例（2026-11-26）

**問題（使用者 2026-11-26）：** truncal 比例適不適合當模擬參數？補查突變速率與 timing，看它們和 truncal 比例有沒有重大關係。

**狀態：** 突變速率與 timing 原本暫停（使用者 11-07）。這次是使用者要求的文獻整理，只整理知識，不提議實驗，也不改模擬器。是否把 truncal 比例改成機制參數，帶到週會（M1）。

**用到的會議：** 11-25（Q2：觀察值不等於完整歷程；Q4：參數與驗證分開；Q5：每個參數寫依據與限制）。

**標記：** 〔論文〕repo 既有卡片已讀全文（`tumor_evolution_history_2026-11-05/03_mutation_rate_timing.md`）；〔摘要〕只讀摘要或搜尋摘要；〔實測〕本 repo lab_report；〔推論〕本檔推論。

## 1. 結論

1. **速率固定時，速率本身幾乎不影響 truncal 比例。** 速率同時乘在 truncal 和 subclonal 突變上，相除後抵消〔推論，第 2 節〕。
2. **真正決定比例的是 timing 和「速率有沒有變」。** 主幹越長，比例越高；腫瘤起始後速率加快、晚期 signature 變強，比例越低；瓶頸或 sweep 會讓比例變高（第 3 節）。
3. **影響可以很大。** 示意：速率固定時比例 0.69，若起始後速率變成 5 倍，比例約變成 0.31〔推論〕。5 倍是 Gerstung 2020 選的典型加速值〔論文〕。
4. **truncal 比例可以保留當參數，但它是描述用的參數，不是單一機制。** 速率固定時，它等於「主幹長度相對於之後生長」的 timing 參數；它同時隱含速率變化與瓶頸〔推論〕。
5. **限制：** 推導建立在中性生長模型上，這個模型有爭議〔論文〕Tarabichi 2018；速率倍數多是模型推估；證據都來自 short read，只當機制說明，不當驗證參考。

## 2. 推導：為什麼速率會抵消〔推論〕

```text
受精卵 ──(主幹：分裂 N_t 次，速率 μ)──▶ MRCA ──(生長率 β，速率 μ)──▶ 診斷時的 bulk
            truncal 數 ≈ μ × N_t                 測得到的 subclonal 數 ≈ (μ/β)(1/f_min − 1/f_max)

truncal 比例 = N_t / ( N_t + (1/β)(1/f_min − 1/f_max) )     ← μ 不見了
```

- subclonal 部分用中性生長的累積突變公式 M(f) = (μ/β)(1/f − 1/f_max)〔摘要〕Williams 2016；f_max 在二倍體是 0.5，f_min 是偵測下限。
- 所以比例由三件事決定：主幹多長（N_t）、腫瘤長多快（β）、偵測下限（f_min）。
- 前後兩段速率不同（μ_1、μ_2）時，比例變成 μ_1 N_t / (μ_1 N_t + μ_2 S)，S 是 subclonal 那一項；速率比 μ_2/μ_1 直接改變比例。
- 示意計算：μ 固定、比例 0.69 時，N_t : S ≈ 2.23 : 1；μ_2 = 5 μ_1 時，比例 = 2.23 / (2.23 + 5) ≈ 0.31。

## 3. 會改變比例的情況

| 情況 | 方向 | 證據 | 限制 |
|---|---|---|---|
| 腫瘤起始前的時間長 | 變高 | 自我更新組織的腫瘤，一半以上的突變在起始前發生〔摘要〕Tomasetti 2013 PNAS；ccRCC t(3;5) 在診斷前 30–50 年〔論文〕Mitchell 2018（E3-04，模型推估） | Tomasetti 只適用自我更新組織，全文未讀；Mitchell 只有 ccRCC |
| 起始後速率加快 | 變低 | CpG>TpG 速率上升 1–10 倍〔論文〕Gerstung 2020（E3-03）；腫瘤每次分裂突變數是正常的 4–100 倍〔論文〕Werner 2020（E3-18） | 都依賴模型；Werner 的模型本身假設固定速率 |
| 速率固定 | 不變 | ccRCC 突變量對年齡線性，加年齡平方項沒改善〔論文〕Mitchell 2018 | 只有 ccRCC，跨病人相關 |
| 早期 signature 強（吸菸） | 變高 | SBS4 後期降為 0.43 倍〔論文〕Gerstung 2020；LUAD truncal SBS4 隨 pack-years 上升（r = 0.31）〔論文〕Frankell 2023（E3-11） | 肺癌為主 |
| 晚期 signature 強（APOBEC、MMR） | 變低 | 後期 2.0 倍、1.8 倍〔論文〕Gerstung 2020；APOBEC 爆發：相同天數兩支系 21,246 對 5,014 個突變〔論文〕Petljak 2019 | Petljak 是細胞株培養 |
| subclone 出現 mutator（POLE、MMR） | 變低 | POLE 腫瘤中段爆發〔論文〕Campbell 2017（E3-14） | panel 資料，時序是推論 |
| 瓶頸或 sweep | 變高 | 之前的突變全變 truncal；HG008 truncal 有 platinum signature（SBS31 0.20、SBS35 0.15），private 沒有〔實測〕`lab_report/hg008_tree/2026-11-26_hg008_signature_batch/` | 分不出瓶頸在病人體內還是建株初期 |
| 偵測下限變低（深度高） | 變低 | 單樣本是保守下限；CCF < 30% 的 subclone 漏 21% SNV〔論文〕Dentro 2021（E3-13） | 屬觀測層，不是演化參數 |

## 4. 對 diplosim 的意義（給週會，不是決定）

- `prop_truncal_snvs`（`diplosim/src/params.rs:16`）目前固定 0.5，沒有生物根據（`truncal_fraction_2026-11-21/summary.md`）。
- 本檔說明：它在速率固定時等價於 timing 參數，所以「保留它當參數」本身合理〔推論〕。
- 兩個候選帶到週會：
  - **A 保留比例參數：** 從觀察分布抽，報告寫明它隱含 timing、速率變化、瓶頸。簡單；但觀察值被單一樣本高估，直接當真值會偏高。
  - **B 改成機制參數：** 用「主幹分裂數＋兩段速率＋生長率」產生邊長，比例自然長出來。每個參數有生物意義；但參數從 1 個變 3–4 個，速率倍數證據多是模型推估，且碰到暫停中的速率主題。
- 驗證時不能再拿 truncal 比例本身去比：輸入是什麼，就比到什麼，變成循環論證〔推論〕。

## 5. 未解

- Tomasetti 2013 只讀到搜尋摘要，全文未讀；「一半以上」適用哪些癌別要回原文核對。
- Williams 2016 公式只從搜尋摘錄確認，f_max 的定義要回原文核對。
- 在 repo 既有筆記與本次搜尋中，沒找到用 long read 量腫瘤 truncal 比例或速率變化的研究。

## 6. truncal 比例會不會大幅影響後代 subclone？（使用者 2026-11-27 補問）

**結論：不會。** 主克隆的突變會原封不動傳給所有後代（ISA），但主克隆有「幾個」突變，本身不決定後代怎麼長。影響後代的是主克隆裡「有哪些」關鍵突變：driver 給生長優勢，mutator 讓後代突變變快。數量多半是 passenger。truncal 比例和後代的樣子，都是同一段演化歷史的結果，不是因果關係〔推論〕。

| 說法 | 證據 | 位置 |
|---|---|---|
| 主幹的作用來自 driver，不是數量 | 大腸癌主幹有 APC、TP53、KRAS〔論文〕Roerink 2018〔核對〕；肺癌 EGFR、MET、BRAF、TP53 幾乎都是 clonal〔論文〕Jamal-Hanjani 2017 | `truncal_fraction_sc_longread_2026-11-27/summary.md`；`cancer_type_evolution_2026-11-07/summary.md` C-07 |
| 早期 driver 集中在少數基因 | PCAWG 一半的 early clonal driver 只落在 9 個基因〔論文〕Gerstung 2020 | `cancer_type_evolution_2026-11-07/summary.md` C-01 |
| 樹形和突變數量沒有關係 | 直線樹和分支樹的 mutation burden 沒有顯著差異（p = 0.594）〔論文〕Dentro 2021 | `tumor_evolution_history_2026-11-05/03_mutation_rate_timing.md` E3-13 |
| 主幹帶 mutator 時，後代突變變多 | Roerink P1 主幹有 MLH1 甲基化（MMR 缺失），每株平均 72,398 個 SNV；P2、P3 為 22,291、14,209〔核對〕 | `truncal_fraction_sc_longread_2026-11-27/summary.md` |
| 後代分化來自主幹之後的選擇 | subclonal dN/dS > 1，作者解讀為選擇〔論文〕Dentro 2021 | `cancer_type_evolution_2026-11-07/summary.md` C-02 |

**唯一的例外在模擬端，不是生物：** diplosim 的 SNV 總數固定時，truncal 比例越高，每個 subclone 分到的 SNV 越少（`diplosim/src/evolution.rs:273-281`），subclone 越難測到、越難重建〔推論〕。這是分配方式造成的，不是生物上的因果。

**限制：** 證據都來自 short read；「passenger 大多中性」在知識庫只有間接證據（中性模型，E3-17），沒有直接的 dN/dS 論文卡片。

## 7. main clone 突變從哪來（使用者 2026-11-27 補問）

main clone 的突變，是腫瘤最後一個共同祖先細胞（MRCA）身上所有突變的總和。每顆癌細胞都是它的後代，所以都帶著這些突變。

```text
受精卵 ──正常老化──▶ 正常幹細胞 ──driver──▶ 癌前細胞 ──(瓶頸/sweep)──▶ MRCA ──▶ 各個 subclone
          ①老化突變            ②driver           ③環境 signature    ④瓶頸讓之前的突變全變 truncal
          └─────────────────── 全部算 main clone 突變 ───────────────────┘
```

| 來源 | 說明 | 證據 |
|---|---|---|
| ① 正常老化（通常最多） | 癌化前正常幹細胞每年約 40–47 個突變，多半是 passenger | 〔論文〕Blokzijl 2016（E3-21）、Cagan 2022（E3-08）；自我更新組織的腫瘤一半以上突變在起始前〔摘要〕Tomasetti 2013 |
| ② driver（少，但決定方向） | 例如大腸癌 APC、KRAS、TP53 | 〔核對〕Roerink 2018；PCAWG 一半的早期 driver 只在 9 個基因〔論文〕Gerstung 2020 |
| ③ 環境或治療 signature | 吸菸 SBS4 多在早期；HG008 主幹帶鉑類化療 signature | 〔論文〕Gerstung 2020；〔實測〕`lab_report/hg008_tree/2026-11-26_hg008_signature_batch/` |
| ④ 瓶頸或 sweep | 只剩一顆細胞的後代時，它的突變（包括原本的 subclone 突變）全變 truncal；HG008 很可能是化療後瓶頸 | 〔實測〕同上；瓶頸在病人體內或建株初期分不出來〔推論〕 |

**和本研究有關的兩個性質：**
- **HP 一起傳下去：** main clone 突變在哪條染色體，後代就在同一條上帶著它。HG008 對齊編號後八株 97.7% 一致〔實測〕`lab_report/hg008_hap_inheritance/2026-11-25_hp_label_origin/`；這只代表「同一條」，不代表親源（Q1）。
- **bulk 裡最好認：** 純腫瘤、二倍體區的 main clone 突變 VAF 約 0.5，HG008 中位數 0.482〔實測〕`lab_report/hg008_tree/2026-11-13_hg008_bulk_rebuild/`。看不到的是小 subclone。

**一句話：** main clone 突變數大多反映「癌化前活了多久、有沒有經過瓶頸」；影響後代的是其中少數的 driver 和 mutator〔推論〕。

## 8. 那 diplosim 的比例可以亂調嗎？（使用者 2026-11-27 補問）

**結論：不能亂調，但不用調得很精準，要落在有證據的範圍內。**

- **真實腫瘤：** 比例本身不決定後代，driver 和 mutator 才是決定性因子（第 6 節）。
- **diplosim：** 不能套用上面的結論，理由有兩個。
  1. **diplosim 沒有那些決定性因子。** 它沒有 driver、生長優勢或 mutator，樹形和 CCF 都隨機產生。所以 truncal 比例是少數真的會改變結果的參數之一〔程式〕`diplosim/src/params.rs`。
  2. **比例本身也是「真實的樣子」的一部分。** 真實腫瘤的比例有分布，多在 0.5 以上（TRACERx 中位數 0.69〔核對〕`truncal_fraction_2026-11-21/summary.md`）。設成 0.05 或 0.99，模擬出的腫瘤就不像真實腫瘤；SNV 總數固定時，比例越高，每個 subclone 的 SNV 越少，越難測到〔程式〕`diplosim/src/evolution.rs:273-281`。
- **對方案的意義：** 支持「從實測分布抽，不用固定值」（第 4 節方案 A）。是否採用，帶到週會（M1）。

## 9. 真實腫瘤裡，truncal 比例和樹形有沒有相關？（使用者 2026-11-27 補問）

**起因：** 週報第 8 頁「只調 truncal 比例，樹形不變」是 diplosim 程式順序造成的（先產生樹再切 SNV，`diplosim/src/topology.rs:109`、`evolution.rs:273`），不是生物結論。

**結論：方向上有相關，但沒找到直接量「truncal 比例 vs 直線／分支」的研究。**

| 證據 | 內容 | 等級 | 限制 |
|---|---|---|---|
| PCAWG open 表〔再分析〕 | nrpcc ≥ 10 的 1,901 個樣本，偵測到的 subclone 數 vs clonal 比例中位數：0 個 1.000（93 個樣本）、1 個 0.748（1,185）、2 個 0.533（563）、3 個 0.350（59）；P10–P90 分別 0.46–0.89、0.29–0.78、0.19–0.64 | 實測、相關 | 部分是定義造成：每個偵測到的 subclone 都會分走 SNV；subclonal SNV 少時也較難偵測到 subclone。比的是 subclone 數，不是直線或分支 |
| Noble 2022 Nat Ecol Evol（doi:10.1038/s41559-021-01615-9）〔論文，模型〕 | 四種演化模式；連續 selective sweep → 「Approx. linear」樹、clonal diversity 低，出現在沒有空間結構時；gland fission → 高度分支；邊界生長 → 近似星狀、接近中性。原句：「The sequence of pink curves near the lower boundary traces the trajectory of a population that evolves via sequential selective sweeps」 | 模型 | 以 driver 樹與 clonal diversity 表示，沒有直接講 truncal SNV 比例 |
| Turajlic 2018 Cell（TRACERx Renal）〔論文〕 | 原句：「Early fixation of multiple driver events leads to rapid growth and metastases」「Subclonal diversification is linked with slower growth and attenuated metastases」；高度分支型有 >10 個 subclonal driver。〔subagent 摘要，未逐字〕早期多個 clonal driver 的亞型 ITH 低 | 實測（多區域，short read） | ITH index 是 driver 的 subclonal ÷ clonal，不是全部 SNV；亞型細節未逐字讀 |
| Dentro 2021〔論文〕 | 直線樹和分支樹的突變總量沒有顯著差異（p = 0.594） | 實測 | 是總量，不是 truncal 比例 |

**合理的機制〔推論〕：** 兩者有共同的原因。早期 sweep、瓶頸、早期固定多個 driver 會同時讓 truncal 比例變高、樹變簡單（較直線、clone 較少）；空間結構限制 sweep 時，比例較低、樹較分支。HG008（主幹有化療 signature、bulk 主線 98%、直線）符合前者〔實測〕。

**對 diplosim 的意義（給週會，不是決定）：** diplosim 的樹形與 truncal 比例獨立抽，所以不會產生這種連動。候選：
- A 維持獨立：簡單；報告寫明真實腫瘤可能相關。
- B 讓兩者連動：例如依「演化模式」同時決定比例範圍與樹形。較真實，但連動強度沒有直接證據，等於新增一個無依據的參數。
- 目前傾向 A，並在週報第 8 頁標明「程式設計使然」。

**PCAWG 深入再分析（2026-11-28，`lab_report/sim_vs_real/2026-11-28_pcawg_truncal_vs_subclones/`）：** 控制 nrpcc、突變量、癌別後相關仍在（21 癌別 ρ 全負，19 個 p<0.05），clonal 絕對數也隨 subclone 數變少；成因分不出生物、重建解析度或遮蔽。

**Dentro 2021 全文核對（2026-11-28，`dentro2021_check.md`）：** 作者沒有直接比較 clonal 比例和直線／分支或 subclone 數；上表 PCAWG 一列是〔再分析〕。

**Frankell 2023 全文核對（2026-11-28，`frankell2023_check.md`）：** 也沒有直接比較；只拿 mutational ITH 比預後（DFS 無關，HR 0.85）。作者的模擬器先產生樹、再依經驗分布切 truncal 比例，假設兩者獨立，和 diplosim 相同。

**Turajlic 2018、Noble 2022 全文核對（2026-11-28，`turajlic2018_noble2022_check.md`）：** 兩篇都只到 driver 層級：clonal driver 多 → clone 少、ITH 低（Turajlic，ITH index＝subclonal÷clonal driver）；連續 sweep → 近似直線的 driver 樹（Noble 模型）。都沒有報全部 SNV 的 truncal 比例。

**未查：** 已於 2026-11-28 核對（見上）。

## 10. 第 3 節來源的全文核對（2026-11-27，2 個 subagent 讀全文，報告：`tomasetti2013_check.md`、`gerstung2020_check.md`）

**共同結論：論文數字大致正確，但「→ truncal 比例變高／變低」這一步兩篇都沒寫，是推論。**

- **Tomasetti 2013（PNAS，PMC 正文逐字讀，SI 未讀）：**
  - 結論：CLL、子宮內膜樣癌、大腸直腸癌，中位年齡病人的 passenger 突變分別 68%、57%、51% 發生在起始前；TCGA／ICGC whole-exome，676 個腫瘤。
  - 方法：突變數對年齡做 robust Poisson 回歸，再假設進展年數（7／10／25 年）扣掉腫瘤期突變；對假設敏感（子宮內膜樣癌改 20 年：57% → 46.5%；大腸直腸癌 25 歲病人 0%）。
  - **不適用：胰臟癌沒有年齡相關（作者：胰管上皮不自我更新），乳癌、卵巢癌也沒有** → 不能套到 HG008（PDAC）。
  - 論文沒用 clonal／truncal；但模型推導起始前突變「存在於每一個癌細胞」。truncal 比例本身沒估。
  - Discussion 結論句把 uterine 誤寫成 ovarian，引用 Results 版本。
- **Gerstung 2020（Nature，Results、Methods、主要圖說逐字讀，Supplementary 未讀）：**
  - SBS4 0.43 倍：正確，但只限**肺腺癌**，IQR 0.31–0.72；比較時期原文沒寫，最可能是早→晚 clonal〔推論〕；只算 spectrum 有顯著改變的 530 個樣本；是相對比例變化。
  - APOBEC 2.0 倍：正確，原文明寫「from the early to late clonal stages」，IQR 0.8–3.6（下緣 < 1），不是 clonal→subclonal。
  - CpG>TpG 1–10 倍：supplementary 分析的**估計**；5×（腦 2.5×、卵巢 7.5×）是「was chosen」的**建模設定**；寫的是 CpG>TpG，不是 SBS1。
  - 22／7／53／17%：正確（2,583 個樣本、4,700 萬個點突變）。
  - 全文沒有 truncal／trunk；ED Fig. 9d 寫「depletion of early CpG>TpG mutations, rather than an inflation of late」，和「後期加速」方向不一致。
- **要改的地方：** 第 3 節表格與週報附錄第 7 頁的箭頭要標〔推論〕；Tomasetti 那列加「胰臟不適用」；SBS4 加「肺腺癌」；CpG>TpG 寫「估計，取 5× 為設定」。

## 11. 週報第 7 頁癌化流程與 truncal 算法的驗證（2026-11-27，subagent，報告：`truncal_flow_check.md`）

**結論：大方向對，細節要修。** 「truncal＝所測細胞的 MRCA 帶的突變，之後是 subclonal」是 TRACERx、PCAWG 的標準定義〔論文全文〕Frankell 2023 Methods：「This corresponds to the most recent common ancestor (MRCA) cell of the tumour cells that we sequenced」。

- **單一 bulk 的 clonal ≠ truncal：** illusion of clonality（Dentro：26% subclonal 看起來像 clonal）、CCF > 0.9 的群被併入 clonal、偵測下限讓比例偏高；LOH 刪掉 truncal 突變讓比例偏低。
- **受精卵早期的突變：** 生物上在所有癌細胞（Ju 2017）；但和 matched normal 共有的會被扣掉，所以計算上不在 truncal 裡〔論文全文／博士論文〕。
- **順序不固定：** signature 全程作用（Gerstung：40% 樣本突變譜改變）；TRACERx 平均 4.2 個 truncal、2.8 個 subclonal driver；瓶頸不是必要步驟，MRCA 一定存在，sweep、瓶頸或取樣只決定它的時間。
- **公式頁問題：** `report/2026_12_02_slides/gen_truncal_def.py` 把 CONIPHER `prop_truncal_snvs`（真值輸入）和 PCAWG clonal fraction（單樣本觀測）寫成同一件事，要分開（Q3、N1）。
- 判定表 11 項：合理 1、合理但要限定 2、需修正 4（③ signature、①②③ 順序、④ 瓶頸、公式）、過度簡化 4（①、②、⑤、truncal 括號）。每項建議改寫見報告第 6 節。
- 讀取層級：Gerstung 2020、Dentro 2021、Frankell 2023、Ju 2017 讀關鍵段落全文；Martincorena 2018 只有轉述；Jamal-Hanjani 2017、Coorens 2021 正式版、Lee-Six、Moore 2020 沒讀到。

## 來源

- Tomasetti, Vogelstein, Parmigiani 2013 PNAS：https://pmc.ncbi.nlm.nih.gov/articles/PMC3568331
- Williams 2016 Nat Genet：https://pmc.ncbi.nlm.nih.gov/articles/PMC4934603
- Williams 2016 批評信：https://pmc.ncbi.nlm.nih.gov/articles/PMC5953418
- 其餘論文卡片：`research/literature/surveys/tumor_evolution_history_2026-11-05/03_mutation_rate_timing.md`（E3-03、E3-04、E3-11、E3-13、E3-14、E3-18、E3-20）；Petljak 2019 見 `mutation_rate_detection_2026-11-10/summary.md`
