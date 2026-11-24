# 各癌種怎麼演化：從正常細胞到診斷（2026-11-07）

用途：腫瘤演化學習網站（繁中）的素材。每個 claim 後面標來源 ID，ID 對照 [`source.md`](source.md)。
標記：〔測〕＝論文實際量到；〔稱〕＝論文的解讀或模型推估；〔推論〕＝本文整理者的推論，論文沒有直接寫。
**2026-11-07 已回原文逐項查證，結果見 [`verification.md`](verification.md)。本檔有多處被判為不支持或位置錯誤（例如胰臟 PanIN、大腸 SMAD4「變成癌」、1p36 的結論、各處時間標籤），以 verification.md 為準。**
整理方式：子代理讀論文後回報，主 agent 寫入本檔（子代理寫檔被 harness 擋下）。多條只讀摘要或模型抽句，數字引用前要回原文核對。

## 先講結論

1. **早期事件常在診斷前很多年就發生。** 腎癌 3p 丟失在兒童或青少年期〔稱〕[C-10]；神經母細胞瘤第一個 aneuploidy 在懷孕前三個月〔稱〕[C-29]；卵巢癌 WGD 中位數在診斷前 10 年以上〔稱〕[C-01]；GBM 起點最多在診斷前 7 年〔稱〕[C-19]。
2. **早期 driver 種類少，晚期種類多。** PCAWG 一半的 early clonal driver 只落在 9 個基因；late 和 subclonal 分散到約 35 個基因〔測〕[C-01]。
3. **幾乎每個腫瘤都有 subclone。** 95.1% 的樣本有 subclonal expansion〔測〕[C-02]；但 SNV／indel driver 只有 9.0% 是 subclonal〔測〕[C-02]。
4. **拷貝數常一次大量改變（punctuated）。** TNBC、胰臟癌、前列腺癌、CRC carcinoma 都有證據〔稱〕[C-13][C-15][C-17][C-06]；57% 近二倍體腫瘤有同時發生的 gain〔測〕[C-01]。
5. **Haplotype 層級：同一區段，不同 clone 常打到不同親代 allele（parallel／mirrored）。** 單細胞 HGSC／TNBC 每個腫瘤至少一個 parallel haplotype-specific CNA〔測〕[C-14]；22 癌種多樣本 phasing 找到 MSAI〔測〕[C-03]。
6. **「固定丟哪個親代 allele」只在印記區有爭議性證據。** 神經母細胞瘤 1p36：兩篇偏母源〔測〕[C-30][C-31]，一篇大樣本無偏向〔測〕[C-32]。Wilms 11p15：H19 母源、IGF2 父源表現〔測〕[C-34]。其他癌種在本次來源內沒找到親源偏向證據。
7. **證據幾乎全是短讀長。** 40 篇癌種研究都是 Illumina 世代 WES／WGS／targeted 或單細胞 CN；long read 只有方法論文 C-41。

## 跨癌種比較表

| 癌種 | 前驅／起源 | 最早事件與時間 | 演化模式 | 染色體／haplotype | 證據類型 |
|---|---|---|---|---|---|
| CRC | adenoma [C-04][C-06] | APC→KRAS→17p loss／TP53→SMAD4 [C-01]；大 adenoma 到晚期癌約 17 年 [C-04] | adenoma subclonal driver 未 fix [C-06]；carcinoma Big Bang、無 sweep [C-05] | carcinoma aneusomy clonal、punctuated [C-06] | 多區域 bulk、單腺體 [C-05][C-06] |
| NSCLC | 未記錄 | EGFR、MET、BRAF、TP53 幾乎都 clonal [C-07] | branching；平均 4.2 truncal + 2.8 subclonal driver [C-08] | 77% ≥1 次 WGD；19% subclonal WGD [C-08] | 多區域 WES、縱向 [C-07][C-08][C-09] |
| ccRCC | 未記錄 | 3p loss（常伴 5q gain，chromothripsis）在兒童／青少年 [C-10] | 7 亞型；中位數 4 clone（1–23）[C-11] | VHL 點突變通常在 3p loss 後 [C-10] | 多區域 WGS 67x [C-10]、targeted [C-11] |
| 乳癌／TNBC | 未記錄 | gain 在點突變時間 15–20% 後才開始 [C-12] | dominant subclone >50% [C-12]；TNBC 1–3 主要 clone、punctuated [C-13] | parallel haplotype CNA [C-14]；兩親代 copy 等比例丟失例 [C-12] | WGS [C-12]；單細胞 [C-13][C-14] |
| 胰臟癌 | PanIN [C-15] | 起始到非轉移 founder ≥10 年 [C-16] | 2/3 punctuated [C-15] | 一次重排同時剔除 driver [C-15] | WGS 原發＋轉移 [C-15][C-16] |
| 前列腺癌 | 未記錄 | 未給時間 | chromoplexy → punctuated [C-17] | 轉移間互播；polyclonal 5/10 [C-18] | WGS [C-17][C-18] |
| GBM IDH-wt | 未記錄 | chr7 gain／9p loss／chr10 loss，最多診斷前 7 年 [C-19]；trisomy 7 在前 6–39 次分裂 [C-01] | 共同早期路徑；復發 oligoclonal [C-19] | 90% 有 chr7／19／20 gain [C-01] | 原發＋復發 deep WGS [C-19] |
| 黑色素瘤 | 痣（BRAF V600E）→中間病灶 [C-20] | BRAF／NRAS→TERT→雙等位 CDKN2A→PTEN／TP53 [C-20] | 階段式 [C-20] | CN 只在 invasive 普遍 [C-20] | 150 區域 targeted 293 基因 [C-20] |
| HGSOC | 輸卵管 p53 signature／STIC [C-21] | TP53＋17p 為前驅特徵 [C-01]；STIC→癌約 7 年 [C-21] | WGD 中位數診斷前 >10 年 [C-01] | 每腫瘤都有 parallel haplotype CNA [C-14] | 顯微切割 WES [C-21]；單細胞 WGS [C-14] |
| AML | preleukemic HSC [C-22] | 多數突變在起始突變前已存在 HSPC [C-23] | founding clone＋subclone；化療未清除 founding [C-24] | 未記錄 | 外顯子＋單細胞 [C-22]；WGS 配對 [C-24] |
| CLL | 未記錄 | MYD88、+12、del13q 早；SF3B1、TP53 晚 [C-25] | 化療後 10/12 evolution [C-25]；exponential／logistic [C-26] | 未記錄 | WES＋CN 縱向 [C-25][C-26] |
| EAC | Barrett's [C-27][C-28] | TP53 早→WGD→amplification [C-27] | 62.5% 經 genome doubling [C-27]；BE 多株 [C-28] | WGD 中 90% TP53 在 doubling 前 [C-27] | 配對 WES [C-27]、WGS [C-28] |
| 神經母細胞瘤 | 胎兒期 | aneuploidy 在懷孕前三個月；MRCA 多在出生一年內 [C-29] | 良性短演化；惡性長演化＋端粒維持 [C-29] | 1p36 親源偏向有爭議 [C-30][C-31][C-32] | WGS ~80x [C-29]；LOH 標記 |
| Wilms | 胚胎期 clonal nephrogenesis [C-33] | 可早於左右腎原基分開 [C-33] | 61% 有 premalignant 擴張 [C-33] | H19 hypermethylation 58%；H19 母源／IGF2 父源 [C-33][C-34] | LCM＋WGS 106x [C-33] |
| HCC | 肝硬化結節、dysplastic nodule [C-37][C-38] | TERT 在 DN；TP53、CTNNB1 在小 HCC [C-38] | 單腫瘤 20 clone、非達爾文 [C-36]；trunk ~90% 全區域共有 [C-38] | 肝硬化已有 chromothripsis [C-37] | 顯微切割 WGS [C-37]；targeted＋SNP array [C-38] |
| 膀胱癌 | 正常尿路上皮已有正選擇 clone [C-39] | 未給時間 | branching 與轉移都早 [C-40] | APOBEC 化療後 clonally enriched [C-40] | 2097 微切片 [C-39]；化療前後 WES [C-40] |

## 泛癌錨點

**PCAWG 演化史（C-01）**
- 2,658 個捐贈者、38 癌種 WGS；腫瘤 ≥30x、正常 ≥25x〔測〕。短讀長〔推論〕。
- 方法：突變若在某段被複製前就存在，會跟著變兩份；用被複製與未被複製突變的比例估 gain 的 molecular time〔稱〕。
- 4,700 萬點突變：22% early clonal、7% late clonal、53% 未分期 clonal、17% subclonal〔測〕。
- 5,913 個 driver 點突變：29% early clonal、5% late clonal、56% 未分期、8% subclonal〔測〕。
- TP53、KRAS 在 early clonal 富集 12 倍、8 倍〔測〕。跨癌種 TP53 突變與 chr17 丟失通常最早〔稱〕。
- 57%（468/815）近二倍體腫瘤有同時 gain，比隨機多 61%〔測〕。
- **Haplotype：** arm-level gain 80–90% 只讓單一 allele +1；同 allele 兩次 gain 約 85% 第二次明顯較晚〔測〕；作者解讀為 anaphase 單 copy 錯誤分離〔稱〕。
- loss 通常早於 gain；WGD 排序居中〔稱〕。WGD 在部分癌種早於診斷數年到十年以上；MRCA 到最後 subclone 數月到數年〔稱〕。

**PCAWG ITH（C-02）**：95.1%（1,621）樣本有 subclone〔測〕；3,933 個 driver 中 357 個（9.0%）subclonal〔測〕；subclonal dN/dS>1，作者認為是選擇不是中性〔稱〕；subclonal SNV 最高 pilocytic astrocytoma 61.3%，subclonal CNA 最低 chromophobe RCC 13.3%〔測〕。

**CIN 與 karyotype 順序（C-03）**：394 腫瘤、1,421 樣本、22 癌種，多樣本 phasing〔測〕；資料為 WES、SNP array、WGS（Battenberg）〔測〕。37% 有 parallel evolution〔測〕；clonal WGD 49%，多數反覆 loss 可能早於 WGD〔測／稱〕。**MSAI**＝同區段 SCNA 在不同樣本影響不同親代 allele〔測〕；WGD 腫瘤 MSAI 較多（P=1.2×10⁻¹⁰）〔測〕。parallel loss 最常見 14q、10q、9p〔測〕。WGD 樣本 HLA LOH 22%〔測〕。C-03 前 100k 字元內沒找到 MSAI 腫瘤總比例。

---

## 1. 大腸直腸癌（CRC）
**一句話：** adenoma 慢慢累積 driver；變成 carcinoma 時染色體一次大量改變；之後像大爆炸一樣一起長大。
1. 前驅：adenoma〔測〕[C-04][C-06]。
2. 順序：APC 最早→KRAS→17p loss 與 TP53→SMAD4；WGD 在數個 driver 之後〔稱：跨樣本排序〕[C-01]；作者說與 Fearon–Vogelstein 一致〔稱〕[C-01]。大 adenoma 到晚期癌約 17 年；取得轉移能力 <2 年〔稱〕[C-04]。
3. 模式：advanced adenoma 常有未 fix 的 subclonal driver〔測〕[C-06]；carcinoma aneusomy 多 clonal、punctuated〔稱〕[C-06]。Big Bang：15 腫瘤 349 腺體，無 selective sweep、ITH 均勻、遠處 subclone 混合〔測〕[C-05]；多數可測 ITH 來自早期 private alteration〔稱〕；部分「born to be bad」〔稱〕[C-05]。
4. 染色體：CRC gain 時間分布寬〔測〕[C-01]。親代 allele 偏向：在 C-04／05／06 摘要與 C-01 全文內沒找到。
5. 轉移：只需很少選擇事件〔稱〕[C-04]。
6. 證據：病灶比較定序 [C-04]、單腺體 [C-05]、多區域 WGS／WES [C-06]；短讀長〔推論〕。

## 2. NSCLC（TRACERx）
**一句話：** 主幹 driver 先出現，CIN 和 WGD 讓各區域分岔；轉移有時很早分出去。
1. 前驅：本次來源未記錄。
2. EGFR、MET、BRAF、TP53 幾乎都 clonal〔測〕[C-07]；但 421 人中 LUAD 40 個常見基因有 22 個顯著 subclonal 選擇，含 TP53、KRAS〔測〕[C-08]〔推論：以 clonal 為主，少數 subclonal 被選擇，兩者不矛盾〕。SBS4 主要在早期〔測〕[C-01]；8% 有吸菸史 LUAD 無菸草特徵〔測〕[C-08]。
3. 模式：100 腫瘤 327 區域，>75% 有後期異質 driver（PIK3CA、NF1、染色質、DNA 修復）〔測〕[C-07]；平均 4.2 truncal、2.8 subclonal driver〔測〕[C-08]；CN 異質性高→HR 4.9〔測〕[C-07]。
4. 染色體：≥1 WGD 307/401（77%）；subclonal WGD 19%；10% 多個平行 subclonal WGD〔測〕[C-08]；subclonal（非 truncal）WGD 與較短 DFS 相關〔測〕[C-08]；WGD＋CIN→CDK4、FOXA1、BCL11A 平行 amplification〔測〕[C-07]；肺癌 gain 偏後段〔測〕[C-01]。肺癌專屬親源偏向：在 C-07 摘要、C-08 前 100k 字元內沒找到。
5. 轉移：126 例中 25% 早期分岔〔測〕[C-09]；多在 <8 mm〔稱：模擬〕；polyclonal 32%〔測〕；單區域取樣把 83% 晚期分岔誤判為早期〔測〕[C-09]。
6. 證據：前瞻多區域 WES（median 413x）[C-08]、縱向 [C-09]；短讀長〔推論〕。

## 3. ccRCC（TRACERx Renal）
**一句話：** 兒童或青少年期一次 chromothripsis 丟掉 3p，數十年後 VHL 第二擊，再分成七種路線。
1. 3p loss 幾乎普遍〔測〕[C-10]，只有 5 個腫瘤沒有〔測〕[C-11]。
2. 3p loss + 5q gain 同時（36% 病人），常經 chromothripsis〔測〕[C-10]；多在兒童／青少年期，比 MRCA 早數年到數十年〔稱〕[C-10]；VHL 點突變通常在 3p loss 後〔稱〕；VHL 第二 allele 失活總在樹幹〔測〕；能起始腫瘤的 3p-loss 細胞不超過數百個〔稱：模型〕[C-10]。
3. 模式：101 人 1,206 區域，每腫瘤最多 30 driver〔測〕[C-11]；VHL 唯一一致 clonal（77/106）；90%（95/106）clonal VHL 路徑破壞〔測〕；clone 中位數 4（1–23）〔測〕；7 亞型，從早期多 driver 一次 fix、快速轉移，到高度分支 >10 subclonal driver、進展慢〔稱〕[C-11]。
4. t(3p;5q) 讓 5q 早 gain，之後 WGD 一次複製全部 allele〔測：範例〕[C-01]。**哪個親代 3p 被丟：** 在 C-10 前 100k 字元內沒找到〔推論：VHL 第二擊必在保留的 3p 上，論文沒寫成句子〕。遺傳性 VHL 病野生型 allele 一律被刪除〔測〕[C-10]。
5. 「低 ITH、高 wGII」67% 快速進展，其他 18%〔測〕[C-11]；轉移樣本 8q24 MYC gain 富集〔測〕[C-03]。
6. 證據：多區域 WGS 67x、150 bp PE、HiSeq X〔測〕[C-10]（短讀長）；多區域 targeted [C-11]。

## 4. 乳癌（含 TNBC）
**一句話：** 突變長期默默累積；TNBC 的拷貝數在一開始一次爆發，之後 clone 穩定長大；最後 dominant subclone 擴張觸發診斷。
1. 前驅：未記錄。
2. 某些 driver CN 改變相對點突變很早〔稱〕[C-12]；大範圍 gain 在點突變時間 15–20% 後才開始；endoreduplication 在 >50% 後〔稱〕[C-12]。
3. 21 例都有 dominant subclone，佔 50–95% 細胞〔測〕[C-12]；subclone 累積數百到數千突變後才擴張〔稱〕。TNBC 12 人 1,000 單細胞，1–3 主要 clone、共享主幹〔測〕[C-13]；CN 早期短暫爆發後 clonal stasis〔稱〕；沒找到漸進中間細胞〔測〕[C-13]。
4. **haplotype：** chr13 2,171 突變中 756（35%）可用 het SNP phase〔測〕[C-12]；找到保留 copy 與被刪 copy 上各自的突變群〔測〕；有「兩親代 copy 被等比例細胞各自丟失」例〔測〕[C-12]（mirrored）。單細胞 TNBC＋HGSC 22,057 基因組：每腫瘤 ≥1 parallel haplotype CNA；clonal 片段 6%、subclonal 15%、rare 7% 含 parallel CNA〔測〕[C-14]；可造成 clone 專屬單等位表現〔測〕。HER2 某亞型轉移樣本 11q13.3（CCND1）富集〔測〕[C-03]（摘要 HER2 後正負號擷取遺失，需回原文）。
5. 轉移：未記錄。
6. 證據：WGS 30–40x、一例 188x [C-12]；單核 DOP-PCR 稀疏、220 kb [C-13]；DLP+（median 0.05x）＋100 bp bulk WGS [C-14]。全短讀長。

## 5. 胰臟癌
**一句話：** 傳統說 KRAS→CDKN2A→TP53→SMAD4 慢慢累積；但三分之二的腫瘤是一次 mitotic error 同時打掉多個 driver。
1. PanIN〔測：傳統模型〕；PanIN 擴張的 clone 不一定屬腫瘤譜系〔稱〕[C-15]。
2. 傳統順序〔稱〕[C-15]；起始到非轉移 founder ≥10 年，再 ≥5 年取得轉移能力，之後平均 2 年死亡〔稱：模型〕[C-16]。
3. 2/3 有 mitotic error 相關複雜重排，punctuated〔稱〕[C-15]。
4. 部分病例一次重排同時剔除多個 driver〔稱〕[C-15]；親代 allele：C-15／C-16 摘要內沒找到。
5. 轉移 clone 存在原發腫瘤中，但已從 parental clone 演化出來〔測〕[C-16]。
6. 腫瘤富集 WGS [C-15]；原發＋7 轉移 [C-16]；短讀長〔推論〕。

## 6. 前列腺癌
**一句話：** chromoplexy 一次連鎖打斷多個基因；轉移後轉移灶之間互相播種；雄性素受體路徑反覆被打中。
1. 前驅：未記錄。2. chromoplexy 常造成基因失調〔測〕[C-17]；未給年數。3. punctuated〔稱〕[C-17]。4. 親代 allele：C-17／C-18 摘要內沒找到。
5. 10 人多轉移：轉移到轉移常見〔測〕；5 例 polyclonal 互播〔測〕；抑癌基因通常單一事件，AR 路徑多次收斂突變〔測〕[C-18]。
6. WGS；短讀長〔推論〕。

## 7. GBM（IDH-wt）
**一句話：** chr7 gain、chr10 loss 很早（可能在發育期），TERT 突變之後才讓腫瘤快速生長；復發沒有固定模式。
2. chr7 gain／9p loss／chr10 loss 之一或多個在起始時〔稱〕；最多診斷前 7 年〔稱〕；TERT 啟動子較晚，是快速生長前提〔稱〕[C-19]。90% 有 chr7／19／20 單拷貝 gain，在前 10% molecular time〔測〕；trisomy 7 前通常 <3/600 SNV〔測〕，推算前 6–39 次分裂〔稱〕；chr10 loss、TP53、EGFR 很早，常早於 7／19／20 gain〔稱〕[C-01]。
3. 復發常 oligoclonal〔稱〕[C-19]。4. 親代 allele：C-19 摘要、C-01 全文內沒找到。5. 復發無固定突變模式，作者認為治療選擇壓力稀疏〔稱〕[C-19]。6. 原發／復發 deep WGS；短讀長〔推論〕。

## 8. 黑色素瘤
**一句話：** 從 BRAF 痣開始，經 TERT、CDKN2A 雙等位失活，一步步走到侵襲癌；紫外線一路都在打。
1. 良性只 BRAF V600E；中間病灶富 NRAS 與其他 driver〔測〕[C-20]。
2. MAPK 突變啟動；77% 中間病灶／in situ 有 TERT promoter 突變；雙等位 CDKN2A 只在 invasive；PTEN、TP53 只在晚期原發〔測〕[C-20]。
3. 進展後才出現不同 subpopulation〔測〕[C-20]。
4. CN 只在 invasive 普遍〔測〕[C-20]；gain 偏後段〔測〕[C-01]；HLA LOH clonal 0%、subclonal 3%〔測〕[C-03]；親代 allele：C-20 摘要內沒找到。
6. 37 原發＋鄰近前驅、150 區域、293 基因 targeted〔測〕；SBS7 早期活性高〔測〕[C-01]；短讀長〔推論〕。

## 9. HGSOC
**一句話：** 起點在輸卵管，TP53 先壞；WGD 可能在診斷前十年以上；之後不同 clone 拿走不同的親代 allele。
1. 輸卵管 p53 signature、STIC〔測〕[C-21]。
2. 多數腫瘤專屬突變（TP53、BRCA1/2、PTEN）已在 STIC〔測〕[C-21]；TP53＋17p 缺失是前驅標誌〔稱〕[C-01]；STIC→卵巢癌約 7 年，之後快速轉移〔稱〕[C-21]；WGD 中位數 >10 年，即使 CpG>TpG 速率 ×20 仍成立〔稱〕[C-01]。
3. SV driver subclonal 33.7%（最高之一）〔測〕[C-02]。
4. **haplotype：** 每腫瘤 ≥1 parallel haplotype CNA〔測〕[C-14]；判定 >1% 細胞同片段 A、B allele 都有 gain 或 loss〔測〕；1q gain 兩 allele 分在不同 clade、chr8 散在樹上的例子〔測〕；1|1 背景 parallel gain 比 loss 常見〔測〕；SIGNALS（HMM）分配 CN 到 homologue〔測〕[C-14]。
6. 顯微切割 WES＋CN（9 人）[C-21]；DLP+ 0.05x＋HiSeqX 100 bp WGS [C-14]；短讀長。

## 10. AML
**一句話：** 造血幹細胞先默默帶著隨機突變；只要再加 1–2 個合作突變就成白血病；化療殺不掉 founding clone。
1. HSC 序列累積〔稱〕；殘存 HSC 檢出 NPM1、TET2、SMC1A 等〔測〕[C-22]。
2. 多數突變是起始突變前 HSPC 的隨機事件〔稱〕；常只需 1–2 個合作突變〔稱〕[C-23]。
3. 單細胞看到 HSC 內 clonal progression〔測〕[C-22]。
4. 常正常核型〔稱〕[C-23]；haplotype：C-22／23／24 摘要內沒找到。
5. 8 人兩種復發模式；化療都未清除 founding clone〔測〕；復發專屬 transversion 增加〔稱〕[C-24]。
6. 外顯子＋單細胞 [C-22]；WGS 配對 [C-24]；短讀長〔推論〕。

## 11. CLL
**一句話：** MYD88、trisomy 12、del13q 在主幹；治療後帶 SF3B1、TP53 的 subclone 才冒出來。
2. clonal：MYD88、+12、del(13q)；subclonal：SF3B1、TP53〔測〕[C-25]。
3. 化療 10/12 vs 未治療 1/6 clonal evolution〔測〕[C-25]；107 人：exponential 與 logistic 兩型〔測〕；晚期動態由早期已存在事件決定〔稱〕[C-26]。
4. SBS9 clonal→subclonal 降約 20 倍〔測〕[C-01]；haplotype：沒找到。
5. subclonal driver 是快速進展獨立風險因子〔測〕[C-25]。
6. WES＋CN 縱向；短讀長〔推論〕。

## 12. EAC／Barrett's
**一句話：** Barrett's 本身就多株、突變多；很多 EAC 走「TP53→WGD→致癌基因 amplification」捷徑。
1. BE 多株、非 dysplastic 也高突變〔測〕[C-28]。
2. 傳統 CDKN2A→TP53→aneuploidy〔稱〕；實測 TP53 常早、非 dysplastic BE 已有，amplification 晚〔測〕；14 相關配對中 7 個共有 TP53 不共有 CDKN2A〔測〕[C-27]。
3. 62.5% EAC 經 genome doubling〔測〕[C-27]；BE 與鄰近 EAC 突變重疊少〔測〕[C-28]。
4. WGD 中 90%（54/60）TP53 在 doubling 前〔測〕；WGD 腫瘤 amplification 多、CDKN2A 失活少〔測〕[C-27]；親代 allele：C-27 全文 grep、C-28 摘要內沒找到。
6. 25 對 WES＋5 人多點 [C-27]；23 對 WGS [C-28]；短讀長〔推論〕。

## 13. 神經母細胞瘤
**一句話：** 懷孕前三個月就有異常分裂；良性的很快長完，惡性的演化很久並取得端粒維持；1p 丟哪個親代 allele 文獻互相矛盾。
2. 各亞型都在懷孕前三個月經異常分裂取得 aneuploidy〔稱〕；MRCA 多在出生一年內〔稱〕；早 MRCA 多整條染色體（chr17、chr7）；arm-level 含 17q、7q、1q gain 與 11q、1p loss〔測〕；1p deletion 早於 genome doubling；MYCN amp 早於 ALT／TERT〔稱〕[C-29]。
3. 良性短演化後擴張；惡性長演化＋端粒維持〔稱〕；演化時長預測預後（n=100＋驗證 86）〔測〕[C-29]。
4. **haplotype（爭議）：** 1p loss 近四倍體 11/12 為 2:0〔測〕[C-29]；C-29 前 100k 字元內沒找到親源描述。Caron 1993：13/15 丟母源〔測〕，解讀為印記〔稱〕[C-30]。Caron 2001：205 例，MYCN 單拷貝小缺失偏母源 P=0.0002；MYCN amp 大缺失親源隨機〔測〕[C-31]。Hogarty 2002：293 例，29 個非 MYCN amp LOH 中 13 母源／16 父源（P=0.58）〔測〕，反駁印記假說〔稱〕[C-32]。〔推論：小樣本偏母源未在大樣本重現，不能當確定規則。〕
6. WGS ~80x、150 bp PE〔測〕[C-29]；LOH 標記 [C-30–C-32]。

## 14. Wilms 腫瘤
**一句話：** 腫瘤出現前，看似正常的腎組織已有一個胚胎期擴張的 clone；11p15 印記區是關鍵。
1. 14/23（61%）在正常腎組織有 premalignant clonal nephrogenesis〔測〕[C-33]。
2. 雙側病例顯示可早於左右腎原基分開〔稱〕；單側無法判斷〔稱〕[C-33]。
3. 可從 clonal nephrogenesis 長出，或直接經 11p15 LOH〔稱〕；兩者幾乎互斥 p=0.009〔測〕[C-33]。
4. **haplotype：** 58% 擴張 H19 hypermethylation；KvDMR1 不變〔測〕[C-33]。H19 母源、IGF2 父源表現；無 11p LOH 腫瘤 69% 雙等位表現（LOI）〔測〕[C-34]。Grundy 前言引用「只丟母源」〔稱：引用前人〕；自身量測父源 UPD 在無畸形病人少見〔測〕[C-35]。C-33 抽句內沒找到保留哪個親代 allele〔推論：H19 甲基化讓母源 allele 表現得像父源，是親源特異機制〕。
6. 54 人 229 WGS、LCM 低輸入、106x〔測〕[C-33]；短讀長〔推論〕。

## 15. HCC
**一句話：** 肝硬化結節裡已有大 clone 和 chromothripsis；TERT 突變在 dysplastic nodule 就出現；腫瘤內可能有極高的中性多樣性。
1. 肝硬化 clone 可達數毫米、被纖維帶隔開〔測〕[C-37]；dysplastic nodule〔測〕[C-38]。
2. DN：TERT promoter 10.5%、chr1／chr8 大片段 CN 3–7%；小 HCC：TP53 23%、CTNNB1 11%；51% 小 HCC 至少一個〔測〕[C-38]。肝硬化突變較多；driver 影響 1–5% clone〔測〕[C-37]。SBS12 隨時間下降（0.22）〔測〕[C-01]。
3. trunk 基因突變約 90% 各區域共有〔測〕[C-38]；單腫瘤 23 WES 定義 20 clone，286 樣本符合非達爾文模型〔測／稱〕；估 coding 突變 >1 億〔稱〕[C-36]〔推論：一個看 driver、一個看全部 SNV，可同時成立〕。
4. 肝硬化 SV（含 chromothripsis）明顯〔測〕[C-37]；親代 allele：C-36／37／38 摘要內沒找到。
5. 多結節 35% 肝內轉移；85% trunk 突變原發與轉移保留〔測〕[C-38]。
6. 482 顯微切割（100–500 肝細胞）WGS [C-37]；targeted＋SNP array [C-38]；WES＋基因分型 [C-36]；短讀長〔推論〕。

## 16. 膀胱／尿路上皮癌
**一句話：** 正常膀胱已有很多各自被選擇的小 clone；癌症很早就分支並轉移；化療後 APOBEC 突變持續塑造腫瘤。
1. 正常尿路上皮 2,097 微切片：17 基因正選擇；染色質重塑基因常突變；數個主要膀胱癌基因沒突變；22% 有 APOBEC〔測〕[C-39]。
3. branching 與轉移都早〔稱〕；化療後病人內多數突變不共享〔測〕[C-40]。
4. 親代 allele：C-39／C-40 摘要內沒找到。
5. 化療後富集 L1CAM、integrin 路徑 clonal 突變；APOBEC clonally enriched〔測〕[C-40]。
6. targeted／WES／WGS 微切片 [C-39]；72 樣本、16 組化療前後 WES [C-40]；短讀長〔推論〕。

---

## Haplotype 相關發現整理

| 發現 | 癌種 | 量到什麼 | 來源 |
|---|---|---|---|
| arm-level gain 80–90% 只加一個 allele 一份 | 泛癌 | allele-specific CN | C-01 |
| 同 allele 第二次 gain 約 85% 較晚 | 泛癌 | 突變多重性 | C-01 |
| MSAI；WGD 腫瘤較多 | 22 癌種 | 多樣本 phasing | C-03 |
| 每腫瘤 ≥1 parallel haplotype CNA | HGSC、TNBC | 單細胞＋SIGNALS | C-14 |
| 兩親代 copy 被等比例細胞各自丟失 | 乳癌 | WGS＋SNP phasing（chr13 35% 可 phase） | C-12 |
| 1p36 母源偏向 13/15 → P=0.0002 → 13 vs 16（P=0.58） | 神經母細胞瘤 | LOH 親源標記 | C-30、C-31、C-32 |
| H19 母源、IGF2 父源；69% 無 LOH 腫瘤 LOI | Wilms | 等位表現 | C-34 |
| VHL 第二擊在 3p loss 後 | ccRCC | 分子時序 | C-10 |
| 1p loss 近四倍體 11/12 為 2:0 | 神經母細胞瘤 | allele-specific CN | C-29 |

〔推論〕文獻支持「不同 clone 打到不同 haplotype」很常見；不支持「全癌種固定偏向某一親代」。親源偏向只在印記區（11p15）有機制解釋；1p36 的證據互相矛盾。這只是背景知識，不是模擬器決策。

## 已知缺口
- 頭頸癌沒收。
- 起源細胞：NSCLC、ccRCC、乳癌、前列腺癌、GBM、CLL 在本次來源內沒找到。
- long read：癌種研究全是短讀長；PubMed 兩組 long-read 關鍵字只找到 SAVANA（99 對 Illumina＋nanopore tumor-normal WGS，單 haplotype 解析度 SV／SCNA）〔測〕[C-41]，它是方法論文，不是癌種演化研究。
- MSAI 總比例：C-03 前 100k 字元內沒有；C-07 只讀摘要，摘要沒提 MSAI。
- 多條只讀摘要（見 source.md「閱讀程度」）；網站上線前，數字要回原文再對一次。
