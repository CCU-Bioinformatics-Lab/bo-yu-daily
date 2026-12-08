# 線 3：演化理論、數學模型、單細胞證據——truncal 比例 vs 亞株數（2026-11-28）

## 結論

1. **理論上，兩者由同一個機制連在一起：sweep。** 選擇強、有細胞更替時，sweep 完成 → truncal（或近 clonal）突變變多、亞株變少（T40 Niida、T43 Waclaw，皆〔模型〕）。中性／無 sweep → trunk 只剩起始前的突變，後面是星狀或梳狀的很多小分支（T44 Durrett 定理、T52、T41）。
2. **但多數模型不預測 truncal 數本身。** Williams 2016／2018、Sun 2017 把 clonal 突變數當外生輸入（Sun 固定 100 個）。所以沒找到「truncal 比例 = g(clone 數)」的推導或公式。
3. **觀察值會同時偏移兩者。** 偵測門檻／深度決定看到幾個亞株（T40、T45、T51）；大亞株或局部取樣會把 subclonal 算成 truncal（T47、T48）。
4. **單細胞衍生真值樹：** 人類 mCRC tumoroid 每檢體 trunk 平均 56.0%（作者），逐病人 0.34–0.71（〔再分析〕，T42）。前一份調查的「20% truncal」是 L1 事件，不是 SNV。Wilms 低突變腫瘤 trunk 只有 9–26 個突變＋梳狀樹（T41）。
5. **沒找到一群腫瘤同時報 SNV truncal 比例與 clone 數、可做相關分析的單細胞或 long read 資料。** T42 只有 6 位病人、clone 數是取樣選擇；Minussi 有 clone 數但 SNV 比例只在圖上。

## 表格

| 論文 | 讀取層級 | 相關？ | 一句重點＋引句位置 | 知識庫路徑 |
|---|---|---|---|---|
| Niida 2020 PeerJ | 全文（PMC XML） | 是，模型 | driver 強 → clonal mutation proportion 大、同質；弱 → 多亞株並存（Results, Driver model） | `research/literature/papers/T40_niida_unified_sim_2020/` |
| Lee-Six、Treger 2025 Nat Commun（Wilms） | 全文 | 是，單細胞衍生 | 低突變：trunk 9–26 個＋梳狀；多 driver／sweep → 長 trunk＋大亞株（Results, Clonal architecture 節） | `.../T41_wilms_hypomutated_2025/` |
| Lee 2026 Nat Commun（mCRC tumoroid） | 全文＋補充檔 MOESM5 | 是，單細胞衍生 | 每檢體 56.0% SNV 在 trunk（Results 第一節）；逐病人〔再分析〕 | `.../T42_mcrc_tumoroids_2026/` |
| Waclaw 2015 Nature | 全文 | 是，模型 | s=1% 有 turnover → 多樣性下降、≥50% 細胞帶的改變多好幾倍（Results, primary tumours） | `.../T43_waclaw_spatial_2015/` |
| Durrett 2013 Ann Appl Probab | 全文 | 是，定理 | 指數成長取樣 → 星狀譜系；共有位點有上界，private ∝ n·log N（Theorem 2） | `.../T44_durrett_neutral_sfs_2013/` |
| Williams 2016 Nat Genet | 全文 | 部分 | clonal = 起始前負擔，不在模型內；subclonal ∝ μ/β（Results 模型段、Online Methods） | `.../T45_williams_neutral_2016/` |
| Sun 2017 Nat Genet | 全文 | 部分，模型 | 中性 → 1 個 public 群＋尾巴；強選擇 → 多峰；模擬固定 100 個 clonal（Results、Online Methods） | `.../T46_sun_divergence_2017/` |
| Chkhaidze 2019 PLoS Comput Biol | 全文 | 部分，模型 | 空間漂變造假亞株群；局部 clone fraction=100%（Results） | `.../T47_chkhaidze_spatial_2019/` |
| Opasic 2019 BMC Cancer | 全文 | 部分，模型 | 最大亞株占比 f 決定 subclonal 被誤判 clonal 的機率（Abstract、Results） | `.../T48_opasic_truly_clonal_2019/` |
| Laks 2019 Cell | 全文 | 部分，單細胞 | 1 位卵巢癌、9 個 clone、28% ancestral（分母為全部 SNV）（Results） | `.../T49_laks_dlp_2019/` |
| Minussi 2021 Nature | 全文 | 部分，單細胞 | 7–22 亞株／3–5 superclone；亞株數是操作定義（Results、Discussion） | `.../T50_minussi_tnbc_reservoir_2021/` |
| Williams 2018 Nat Genet | 全文 | 部分，模型 | 深度 <100X 時模型偏向 0 個亞株；clonal 數為輸入（Results、Methods） | `.../T51_williams_subclonal_selection_2018/` |
| Sottoriva 2015 Nat Genet | 全文 | 部分 | 起始後無 sweep；public 起始前就有；星狀樹（Abstract、Discussion） | `.../T52_sottoriva_big_bang_2015/` |
| Gao 2016 Nat Genet（TNBC 間斷 CNA） | 全文（關鍵字掃描） | 否（只 CNA） | 1–3 個主要亞群、CNA 早期爆發後 clonal stasis；沒有 SNV truncal 比例（Results） | 未建目錄 |
| Lewinsohn 2023 Nat Ecol Evol | 全文（關鍵字掃描） | 否 | 空間 phylodynamics（邊緣 vs 中心成長率）；沒談 truncal 比例 vs clone 數 | 未建目錄 |
| Bozic 2010 PNAS | 只讀摘要（PMC 無全文 XML） | 不當證據 | driver／passenger 累積公式 | 未建目錄 |
| Ling 2015 PNAS | 只讀摘要 | 不當證據 | 單一 HCC 極高多樣性、非 Darwin 演化 | 未建目錄 |

## 機制整理（每項標來源層級）

| 機制 | truncal 比例 | 亞株數 | 來源 |
|---|---|---|---|
| 起始後強選擇＋turnover（sweep 完成） | ↑ | ↓ | T40、T43〔模型〕；T41〔論文解釋〕 |
| 弱選擇、clonal interference | ↓ | ↑（多個並存） | T40〔模型〕 |
| 中性、無 sweep（Big Bang） | 只剩起始前突變 | 沒有離散亞株；數目隨偵測門檻 | T44、T45、T52、T40 |
| MRCA 出現很早（胚胎期） | 很低（短 trunk） | 梳狀、多分支 | T41〔論文〕 |
| 偵測深度／門檻下降 | ↓（subclonal 多算進來） | ↑ | T40、T45、T51〔模型〕 |
| 大亞株、單一或局部取樣 | ↑（subclonal 被算成 truncal） | ↓ 或出現假群 | T47、T48〔模型〕 |

〔推論〕最後兩列是觀察偏差，會讓「觀察 truncal 高、亞株少」即使真值不是如此（對應 Q2：觀察 ≠ 完整歷程）。

## 找過但沒找到

- Europe PMC 查詢（2026-11-28）："proportion of clonal mutations" AND ("number of subclones" OR "number of clones") AND correlat*（開放取用）；"single-cell-derived" organoid／clones＋trunk／truncal＋phylogen*（2018–2026）；"site frequency spectra" tumour。在這些查詢內，沒找到推導「truncal 比例 vs clone 數」的公式，也沒找到多腫瘤、逐一配對兩者的單細胞或 long read 資料集。
- 沒讀：Kessler & Levine、Bedford／Lewinsohn 其他 phylodynamics 論文、Gunnarsson 2021 Exact SFS（Theor Popul Biol，PMC 沒有）、Tung & Durrett、Cheek & Antal。Bozic 2010、Ling 2015 只有摘要。
- 未讀圖或補充：T41 每腫瘤 trunk／分支數（Source Data）、T50 Extended Data Fig. 5a（SNV clonal／subclonal 計數）、T40 heat map 數值。

## 下載與工作檔

- 全文 XML 與轉文字：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/2b5b136f-fa19-4c8e-b087-cfa0dd2797ed/scratchpad/lane3/`
- T42 補充檔：`/tmp/claude-1024/-bip8-disk-boyu114-main-work/2b5b136f-fa19-4c8e-b087-cfa0dd2797ed/scratchpad/lane3/mcrc_supp/m5.xlsx`
