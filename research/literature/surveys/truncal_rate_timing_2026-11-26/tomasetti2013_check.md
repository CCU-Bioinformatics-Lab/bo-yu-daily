# Tomasetti, Vogelstein, Parmigiani 2013 PNAS 110(6):1999–2004 核對

## 讀了什麼

- **逐字讀過：** PMC3568331 正文全部，包含 Abstract、引言、Fig. 1–2 圖說、Results、Table 1–3、Discussion、Materials and Methods（Development／Tissue Renewal／Tumor Formation／Phase Comparison／Statistical Analysis）。我用 curl 抓 PMC HTML，再轉成純文字，沒有經過 AI 摘要。
- **缺的部分：** 方程式在 PMC 是圖片，轉成文字後不見了。下面的模型描述只根據方程式周圍的文字。
- **沒讀到：** Supplementary Information PDF。PMC 的連結回傳 HTML（被擋），所以 SI 內容（Poisson 假設的推導、突變率比較）我沒有讀過。

## 1. 確切主張、腫瘤類型、資料

結論：在三種「自我更新組織」的癌症（CLL、子宮內膜樣癌、大腸直腸癌）中，**中位年齡**病人的 **passenger** 突變估計有 68%、57%、51% 發生在腫瘤起始之前。資料是 TCGA／ICGC 的四組 **whole-exome** 資料。論文沒有寫定序平台或讀長；「short read」是我的推論（2012 年左右的 exome，應該是 Illumina），論文本身沒說。

- Abstract：“Importantly, our analysis indicates that half or more of the somatic mutations in certain tumors of self-renewing tissues occur before the onset of neoplasia.”
- Results（Number of somatic mutations… correlates with age）：“we analyzed four large whole-exome sequencing datasets publicly available on The Cancer Genome Atlas (TCGA) and the International Cancer Genome Consortium (ICGC) websites (Fig. 2): chronic lymphocytic leukemia (CLL) (109 patients), uterine corpus endometrioid carcinoma (229 patients), colorectal cancer (224 patients) (7), and pancreatic cancer (114 patients).”
- Statistical Analysis：“CLL (ICGC-ISC/MICINN), uterine corpus endometrioid carcinoma (TCGA-UCEC), colorectal cancer (TCGA-COAD/READ), and pancreatic cancer (ICGC-JHU).”
- Results（Fraction…）：“our calculations suggest then that 68%, 57%, and 51% of the passenger somatic mutations in the median-age patient with CLL, uterine, or colorectal cancer, respectively, developed before tumor initiation. The median age at diagnosis was 61, 63, and 69 y in the CLL, uterine, and colorectal cancer datasets, respectively.”
- 每個病人只有一份 bulk 樣本，比的是不同病人之間（cross-sectional）。總數 676 個腫瘤，去除離群值前。
- 注意：Discussion 結論句寫成 “In CLL, colorectal, and ovarian cancer patients of median age, half or more (68%, 57%, and 51%, respectively)…”。「ovarian」和 Results 不一致（Results 是 uterine，而且 ovarian 在 Discussion 中被列為沒有相關），看起來是原文筆誤。引用時要用 Results 的版本。

## 2. 方法

**模型三個階段**（Fig. 1 的「魚」）：development（頭）、tissue self-renewal（身體）、tumorigenesis（尾巴）。
- Fig. 1 圖說：“Starting from a single precursor cell, a tissue is created via clonal expansion (head of the fish). The tissue is then subjected to periodic self-renewals (body of the fish). … A driver gene mutation can initiate a tumor cell clone, which then can expand through subsequent driver mutations…”

**主要假設**
- 每次細胞分裂、每個鹼基的突變機率 u 是常數；組織更新期累積的突變數和更新次數 t 成正比（期望值 ≈ S·u·t）。Results（Estimating…）：“S is the total number of DNA bases sequenced, u is the probability of a point mutation per base per cell division, and t is the number of times the tissue has self-renewed before tumor initiation.”
- 組織更新速率是由文獻假設的固定值：大腸每週一次，造血幹細胞約每月一次。Tissue self-renewal：“[about a week for the colon (3), possibly a month for hematopoietic stem cells (4)]”。
- 從起始到診斷的時間在同一癌別中大致固定。Results：“(assuming the time from tumor initiation to age of diagnosis is relatively constant)”。
- 嚴格來說，相關的對象是更新次數，不是年齡。Discussion：“Strictly speaking, our model predicts a correlation with the number of tissue renewals rather than age per se.”
- 把所有突變都當作 passenger。Results：“we do not need to distinguish passenger mutations from total mutations in our calculations, as it is widely accepted that the vast majority of somatic mutations are passengers (13).”

**怎麼估計起始前比例**：做法**不是**直接讀截距。他們用突變數對年齡做 robust Poisson 回歸（identity link），然後把「年齡＝腫瘤進展所需年數」時的回歸預測值當成腫瘤期突變數。用總數減掉這個值，再除以總數。
- Statistical Analysis：“we used the robust generalized linear model approach implemented in the glmrob function in the R package robustbase. The distribution of counts at a given age is assumed to be Poisson … Thus, the link function used in the Poisson regression is the identity.”
- Results（Fraction…）：“It has been estimated that colorectal cancer requires an average of 25 y (2), whereas leukemias take 7 y (14). For uterine cancer a value of 10 y is assumed (15). By using the regressions depicted in Fig. 2, we estimate the average number of somatic mutations present in a 7-y-old CLL, 10-y-old uterine, and 25-y-old colorectal cancer patient to be 5.86, 33.3, and 50.2, respectively.”
- Table 2 舉例：CLL 中位年齡 (18.53 − 5.86)/18.53 = 0.68；大腸直腸癌 25 歲 (50.2 − 50.2)/50.2 = 0。所以比例很依賴年齡和假設的進展年數。
- 敏感度：“If uterine corpus endometrioid carcinoma took instead 20 y on average to reach detection … 46.5% of the passenger somatic mutations in the median-age patient would have developed before tumor initiation.”
- 相關檢定用 Kendall 法，並去除高突變的離群值：“we removed tumors that were outliers, i.e., had very high numbers of mutations, as these were likely to be repair-deficient cancers”。
- 用理論值交叉檢查（Phase Comparison）：61 歲 CLL 病人在 54 歲被 driver 擊中時，每個細胞約有 10 個點突變；資料中位數是 18，“then we predict that half or more of the passengers originated in the precancer phase.”

## 3. 主張不成立或沒分析的腫瘤

- **胰臟癌（不自我更新）：** 沒有年齡相關，也沒有計算起始前比例。“It is known that normal pancreatic ductal epithelial cells … do not self-renew (8). … there is no body to the fish … no significant correlation (P = 0.18), or association (P = 0.38)”。
- **乳癌、卵巢癌：** 組織會更新，但沒有相關。Discussion：“In breast cancers, however, there was no correlation between number of mutations and age (20), P = 0.33 (estrogen receptor positive) and P = 0.14 (estrogen receptor negative) … in ovarian high-grade serous adenocarcinoma (TCGA, 317 patients), we did not find a significant correlation (P = 0.21).” 作者解釋為更新速率因人而異。
- **高突變／修復缺陷腫瘤：** 計算前已去除（見上）。
- **肺癌、黑色素瘤等暴露驅動的癌別：** 我在正文用 “lung”、“melanoma”、“smok”、“UV” 搜尋，沒有找到。這篇論文沒有分析這些癌別，也沒有討論它們。
- 適用範圍本來就限定在 “certain tumors of self-renewing tissues”（Abstract）。
- **和本研究的關聯〔推論〕：** HG008 是 PDAC（repo `research/hg008_evolution_knowledge_2026-11-26.md:37`）。依這篇論文自己的模型，胰管上皮沒有 self-renewal 階段，所以「一半以上在起始前」這個數字**不能直接套到 HG008**。

## 4. clonal／truncal

論文沒有用 “clonal”、“subclonal”、“truncal” 這些詞來分類突變，也沒有量測 VAF 或 CCF。但模型的推導**明確寫出**：起始前的突變存在於**每一個**癌細胞。所以「起始前突變都是 truncal」是作者模型的結論，不是實測結果。
- Introduction：“If the cell from which the cancer originates … were to originate from within a brown clone, then all tumor cells would contain the specific passenger mutations found in that brown clone.”
- Methods（Tissue Renewal Phase）：“Importantly, this is also the expected number of point mutations originating in the tissue self-renewal phase and present in each one of the cancer cells, because the first driver mutation occurs in a cell within the healthy tissue and clonally expands to a population of cancer cells all containing the mutations present in that cell.”
- Tumor Formation Phase 算的也是共有的突變：“the expected number of passenger mutations that are found in the first cell hit by the kth driver, and therefore common to the kth wave”。

**推論的部分：** 「truncal 比例變高」需要兩個額外步驟，論文都沒有做。
1. 「起始前占一半以上」的分母是 bulk exome 偵測到的全部突變數，裡面已經偏向 clonal 突變，因為低頻 subclonal 突變在 2012 年的 exome 深度偵測不到。所以它不是 truncal／total 的比例。
2. 腫瘤期也會產生 truncal 突變（最後一次 clonal sweep 之前的 passenger）。所以 truncal 比例 ≥ 起始前比例，但論文沒有估計 truncal 比例本身。

## 5. 作者寫出的限制、批評

- 進展時間是假設的，結果對它敏感（uterine 10 y → 20 y，57% → 46.5%）。大腸直腸癌 25 歲病人的估計是 0。
- 假設同癌別從起始到診斷的時間固定。
- 組織更新速率因人而異時，年齡相關會消失（乳癌）。
- 腫瘤期的理論項對 driver 的 fitness advantage 敏感：“The only sensitive parameter is Kj via the fitness advantage … if we consider the smaller value s = 0.004 (5), then the same term in Eq. 18 becomes 3,177.”（比 s = 0.04 時的 351.9 大很多，會讓腫瘤期突變的比重上升。）
- 去除離群值會改變 P 值（例如 CLL 不去除時 P = 0.04）。
- 只有 exome（S = 3 × 10^7），沒有 whole genome。
- 論文本身沒有回應任何外部批評。我沒有另外查後續的批評文獻，所以這裡不列。

## 6. 對投影片句子的判斷

投影片原句：「腫瘤起始前很長 → 一半以上突變在起始前（Tomasetti 2013）→ truncal 比例變高」

| 部分 | 判斷 |
|---|---|
| 腫瘤起始前很長 | 部分是論文內容：模型認為自我更新組織的更新期長，而且和年齡成正比。但「很長」只對自我更新組織、年紀較大的病人成立。 |
| 一半以上在起始前 | 是論文結論，但有範圍限制：只限 CLL、子宮內膜樣癌、大腸直腸癌，中位年齡病人，exome，passenger，而且依賴假設的進展年數。胰臟、乳、卵巢癌不成立或沒有算。 |
| → truncal 比例變高 | 一半是推論：「起始前突變存在於所有癌細胞」是作者模型的推導（Methods），但論文沒有量測或估計 truncal 比例。 |
| 用在 HG008 | 不適用〔推論〕：PDAC 在這篇論文中是反例（沒有 self-renewal 階段）。 |

建議改寫（≤ 20 字）：
- 「自我更新組織癌：約半數突變早於起始」（17 字）
- 次行小字加範圍：「CLL／子宮／大腸，exome，中位年齡；胰臟不適用。truncal 為推論」
