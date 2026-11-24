# 前人怎麼量突變速率；速率會不會影響 SNV 落在 HP1 或 HP2（2026-11-10）

用到的會議：2026-11-04（N2：改機制前先查假說；N4：先單點突變）。

**狀態：** 突變速率在 CLAUDE.md 列為「暫停到 11-11 週會」。使用者 2026-11-10 要求先做文獻研究。本檔只做文獻整理，不提議實驗，也不改模擬器。

標記：〔論文〕原文或既有卡片（E3／E4／P 編號）；〔摘要〕只讀 PubMed 摘要；〔實測〕本 repo 的 lab_report；〔推論〕本檔推論。

## 1. 結論

1. **前人量突變速率的方法可分成 7 類。** 核心難題相同：一個突變只存在一個細胞裡，bulk 定序看不到。各方法的解法不同：先把單一細胞養大（clonal expansion）、找天然的 clone（crypt）、直接讀單一 DNA 分子（duplex），或用模型從 bulk 反推（第 2 節）。
2. **能直接給「速率」（突變數／時間或／分裂）的，都需要已知起點和終點。** 例如 parent→daughter clone 的培養天數〔論文〕Petljak 2019，或捐贈者年齡〔論文〕E3-21。只有一個 bulk sample 時，只能用模型反推，而且有爭議〔論文〕E3-17、E3-20。
3. **符合 long read 需求的只有 HiDEF-seq（PacBio）。** 它測的是正常組織，分子中位長 1.7 kb，不提供長距離 phasing〔論文〕E3-16。在本次搜尋範圍內，沒找到用 long read 量腫瘤 clone 速率的研究。
4. **速率本身不決定 SNV 落在哪條 HP。** 速率高低（mutator、時鐘）作用在整個細胞，兩條 HP 同時受影響，所以它改變的是「這條邊有幾個 SNV」，不是「HP1 和 HP2 的比例」〔推論〕。
5. **區域速率差異很大，但多半兩條 HP 一起變。** 例如 H3K9me3 可解釋 Mb 尺度速率變異的 40% 以上〔摘要〕Schuster-Böckler 2012；TF 結合位點的突變率較高〔摘要〕Sabarinathan 2016。同一位置的兩條同源染色體，約 88% 的基因組同時複製〔論文〕E4-14。所以這些因素改變的是「SNV 落在哪個位置」，不改變「落在哪條 HP」〔推論〕。
6. **只有「兩條同源染色體狀態不同」的機制，才會讓 HP 比例偏離 50%。** 有強證據的只有失活的 X（Xi）：LCL 中 Xi 是 Xa 的 1.78 倍〔論文〕P05；腫瘤中也是共識〔論文〕E4-04；HG008 chrX 比值 0.66〔實測〕。其他候選（allele-specific 甲基化、印記區、allele-specific 表達、cis-mutator）都只有機制推論，或只有跨個體的關聯，沒有「同一人兩條 HP 突變數不同」的直接量測（第 3 節）。
7. **速率會影響「獨立性」，不影響「比例」。** APOBEC 是爆發式的：同一株細胞的兩個 granddaughter，在相同天數內分別得到 21,246 和 5,014 個突變〔論文〕Petljak 2019。kataegis 簇落在同一條〔論文〕E4-02。所以「速率爆發」可能造成局部 cis 聚集（11-07 的 H2 例外），但整體比例仍接近各半〔推論〕。

## 2. 前人怎麼量突變速率

```text
問題：一個新突變只在 1 個細胞裡 → bulk VAF 太低，看不到
        │
        ├─ ① 把單細胞養大 ─────────── organoid／colony／subclone（parent→daughter）
        ├─ ② 找天然 clone ─────────── 顯微切割 crypt
        ├─ ③ 不養大，直接讀單分子 ─── duplex（NanoSeq、HiDEF-seq）
        ├─ ④ 單細胞系譜樹 ─────────── 分支長度 → 每次分裂的突變數
        ├─ ⑤ 跨人迴歸 ─────────────── 突變數 vs 年齡
        ├─ ⑥ bulk VAF 分布模型 ──────── 1/f 尾巴（中性假設）
        └─ ⑦ CN multiplicity 定時 ──── 早／晚 clonal 突變的比例
```

| # | 方法 | 代表研究 | 怎麼得到速率 | 讀長 | 能給什麼 | 不能給什麼 |
|---|---|---|---|---|---|---|
| ① | 單細胞養大成 clone，前後相減 | Petljak 2019 Cell（28 株癌細胞，58 parent、141 daughter clone）〔論文〕全文 Results、Methods；Blokzijl 2016（organoid）〔論文〕E3-21；Milholland 2017（纖維母細胞）〔摘要〕 | daughter 的突變減掉 parent 的突變，除以兩次單細胞分離之間的培養天數 | short read | 已知時間長度內的速率；同一株不同支系的速率差異 | 腫瘤在病人體內的速率（培養環境不同）；Milholland 只讀摘要 |
| ② | 顯微切割天然 clone | Cagan 2022（16 物種 crypt）〔論文〕E3-08 | 每個 crypt 是一個 clone；突變數對年齡迴歸 | short read | 正常組織每年突變數（人類 47／年） | 腫瘤 clone；非腸組織 |
| ③ | duplex 單分子定序 | Abascal 2021 NanoSeq〔摘要〕；Liu 2024 HiDEF-seq〔論文〕E3-16 | 兩股都讀到才算突變，錯誤率低於突變率；不需要 clone | NanoSeq short；HiDEF-seq PacBio，中位 1.7 kb | 不分裂細胞的速率（neuron 也以固定速率累積）〔摘要〕 | 腫瘤 clone 邊長；長距離 phasing |
| ④ | 單細胞系譜樹 | Lee-Six 2018（140 個造血 colony）〔論文〕E3-05；Werner 2020〔論文〕E3-18 | 分支長度除以分裂次數 | short read | 每次分裂的突變數（胚胎期 1–2 個） | Werner 指出：單一支系無法分開「每分裂突變率」和「存活率」 |
| ⑤ | 跨人迴歸 | Alexandrov 2015〔論文〕E3-01；Mitchell 2018 ccRCC〔論文〕E3-04 | 不同年齡病人的突變數做迴歸 | short read | signature 的每年速率；ccRCC 約 87 突變／年 | 個別腫瘤內的速率變化 |
| ⑥ | bulk VAF 分布 | Williams 2016〔論文〕E3-17 | 假設中性生長，累積突變數對 1/f 線性；斜率是有效突變率 | short read | 單一 bulk sample 就能算 | 被未知的 β 縮放；選擇存在時常誤判〔論文〕E3-20 |
| ⑦ | CN multiplicity 定時 | Gerstung 2020 PCAWG〔論文〕E3-03 | gain 前的突變有 2 份，gain 後只有 1 份；比例 → 相對時間 | short read | 事件的相對先後 | 絕對時間要另外假設速率（作者選加速 5 倍） |

**和研究目標對照（L4）：**

- 只用 long read：只有 ③ 的 HiDEF-seq 符合，但它不是腫瘤資料。
- 只優化一個 bulk sample：只有 ⑥、⑦ 能用單一 bulk sample。⑥ 有爭議；⑦ 需要 CNA，而第一階段關掉了 CNA。
- 這不代表方法不能用，只是本專案的資料條件下，目前沒有「直接量」的路〔推論〕。

## 3. 速率會不會影響 SNV 落在 HP1 或 HP2

判斷規則〔推論〕：一個因素要改變 HP 比例，必須在**同一位置的兩條同源染色體上不同**。全細胞或整個區域一起變的因素，只改變突變數或位置。

```text
因素作用範圍           例子                          改變什麼
────────────────     ──────────────────────        ─────────────────────
整個細胞（clone）     mutator、時鐘速率、APOBEC     這條邊有幾個 SNV
整個區域（兩條都有）   H3K9me3、複製時間、TF 結合    SNV 落在哪個位置
只有其中一條           Xi、allele-specific 甲基化？   HP1:HP2 比例
同一時間、同一條       kataegis、APOBEC 爆發          局部 cis 聚集（獨立性）
```

| # | 機制 | 兩條同源是否不同 | 證據 | 狀態 |
|---|---|---|---|---|
| F1 | clone 層級速率（mutator、POLE、MMR） | 否，整個細胞 | 速率改變存在〔論文〕E3-14、E3-03 | 只影響邊長〔推論〕 |
| F2 | 區域染色質（H3K9me3） | 通常否 | Mb 尺度變異 40% 以上〔摘要〕Schuster-Böckler 2012 | 只影響位置〔推論〕 |
| F3 | 複製時間 | 88% 基因組兩條同步 | 〔論文〕E4-14 | 其餘 12% 有沒有影響，沒找到量測 |
| F4 | TF 結合阻礙 NER | 只在 allele-specific 結合時不同 | 結合位點突變率升高〔摘要〕Sabarinathan 2016；allele-specific TF 結合在 ASM 區富集〔摘要〕Do 2020 | 兩條速率不同：沒找到直接量測 |
| F5 | 失活的 X（Xi） | 是 | Xi／Xa = 1.78〔論文〕P05；腫瘤共識〔論文〕E4-04；HG008 chrX 0.66〔實測〕 | **共識**；屬 Xi／Xa，不屬爸媽（P05：Xi 父 293、母 249） |
| F6 | allele-specific 甲基化（含印記區） | 是 | 甲基化 CpG 會自發脫胺〔摘要〕Acurzio 2022 背景段；cancer 的 ASM 增加，排除印記後 15,112 個 ASM 區〔摘要〕Do 2020；小鼠 ESC 中 MMR 蛋白結合在 ICR 的甲基化那條〔摘要〕Acurzio 2022 | 機制推論；E4-26 的印記區只有 2 個可定相突變，無法回答〔論文〕E4-26 |
| F7 | germline cis 變異（cis-mutator） | 是（若真的 cis） | 35 個 mutQTL，2 個稱 cis-mutator；是否在同一條未核對〔摘要〕P11 | 證據不足 |
| F8 | lesion segregation | 是（一代內一股） | strand 不對稱，負荷大致均勻〔論文〕E4-01 | 不改變比例 |
| F9 | APOBEC 爆發、kataegis | 同一時間打在同一條 | 爆發：granddaughter 21,246 對 5,014（相同天數）〔論文〕Petljak 2019；kataegis 同一條〔論文〕E4-02 | 改變獨立性，不改變整體比例 |
| F10 | 父親年齡（germline） | 是，但只在 germline | germline DNM 約 80% 父源；postzygotic 大致各半〔論文〕P01、P03 | 不適用腫瘤的 somatic SNV |

**直接量「同一人兩條親代染色體 somatic 突變數」的研究：** 只有 E4-26（預印本，short read，21 人），結果是全基因組不對稱上限約 4–5%，clonal 與 subclonal 都沒有差異〔論文〕E4-26。

## 4. 對 diplosim 的意義（給週會，不是決定）

`diplosim` 現在：邊長是 SNV 的隨機分配，沒有速率、時間或分裂次數〔論文〕E3 筆記差距表；每個 SNV 獨立以 0.5 選 HP〔程式〕`diplosim/src/hp.rs:27-31`。

依第 3 節，速率和 HP 選擇可以當成兩個分開的模組：速率決定邊長，HP 規則決定比例〔推論〕。所以「速率」恢復成需求前，不必為了 HP 等它。

候選方案（依 M1 帶到週會）：

| 方案 | 核心想法 | 優點 | 風險 | 怎麼驗證 | 傾向 |
|---|---|---|---|---|---|
| A | 速率與 HP 分開；速率維持暫停 | 和證據一致；不加沒有數字的參數 | 之後若要做 APOBEC 爆發，要回頭補 | 不需要新實驗 | **傾向** |
| B | 加 clone 層級速率（每條邊一個速率乘數），HP 規則不變 | 邊長有生物意義；可模擬 mutator clone | 需要時間單位；單一 bulk sample 校不了參數（第 2 節） | 檢查邊長分布是否和 E3-04、E3-18 的範圍同級 | 等週會決定速率是否恢復 |
| C | 爆發式速率 + 同一條聚集（F9） | 同時解釋 11-07 的 1 kb 內 cis 聚集 | 需要座標（11-07 方案 B 的大改動）；共現目前不是需求 | 重現 `2026-11-07_snv_hp_independence` 的距離曲線 | 進入 CNA／座標階段再評估 |

排除：依 F5–F7 加「爸媽偏向」參數。理由：F5 屬 Xi，不屬爸媽；F6、F7 沒有可設的數字（N2）。

## 5. 還不知道的事

- **long read 腫瘤速率：** 本次搜尋（PubMed、到 2026-11-10）沒找到。
- **allele-specific 甲基化的速率差：** 搜尋 "allele-specific methylation somatic mutation CpG imprinted allele" 得到 6 篇，讀過的 2 篇摘要都沒量兩條的突變數。
- **allele-specific 表達與 TCR：** PubMed 兩組關鍵字（"allele-specific transcription-coupled repair somatic mutation haplotype"、"transcription-coupled repair allele-specific expression mutation asymmetry"）都是 0 筆。
- **Abascal 2021、Milholland 2017、Schuster-Böckler 2012、Sabarinathan 2016、Do 2020、Acurzio 2022：** 只讀摘要，數字未回全文核對。
- **Petljak 2019：** 每株每天的速率數字在補充表，未讀。

## 6. 來源

學習網站的 VAF 章節（2026-11-10）逐項核對：`williams_verification.md`。見 `source.md`。既有卡片：`../tumor_evolution_history_2026-11-05/03_mutation_rate_timing.md`（E3）、`04_haplotype_distribution.md`（E4）；`../parental_snv_2026-11-07/summary.md`；論文 P01、P03、P05、P11。
