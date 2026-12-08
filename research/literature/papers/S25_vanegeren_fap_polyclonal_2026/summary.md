# S25 Van Egeren 等 2026：FAP 癌前息肉的多克隆起源，含單一 crypt WGS（Nature）

**結論：** 6 位 FAP 病人 123 個 bulk 樣本（WGS／WES），另 2 位病人做單一 crypt WGS（crypt 是單一幹細胞來源的克隆單位）。單一 crypt 樹：息肉 FAP03_P2（20 個 crypt）**沒有任何**全部共有的突變（沒有 trunk）；息肉 FAP03_P1 只有 21 個共有；息肉 FAP01_P6 有 908 個共有（單克隆）；腺癌 FAP01_T3 有 479 個全部 10 個 crypt 共有（單克隆、長 trunk）。〔論文全文〕
**對本題：** 癌前病灶可以是多克隆、trunk 為零；變成癌之後是單克隆、長 trunk。也就是說「truncal 比例很高」可能是 sweep 之後的狀態，不是起始狀態〔論文＋推論〕。
讀取層級：全文（Europe PMC fullTextXML）。Extended Data 9–10、Supplementary Table 4 沒看；每 crypt 總負擔沒取得，所以沒算比例。

## 逐字引句（位置）

- 無 trunk 息肉（Results, single-crypt 段）："We found that crypts within the polyp diverged early in life, with no mutations shared by all crypts sequenced in the polyp ... with long terminal branches and no trunk"
- 局部單系（同段）："one polyp region (R4) seeming to be monophyletic ..., with 1,025 mutations shared between and exclusive to all 5 crypts in the region"
- 腺癌（同節）："single-crypt WGS of the malignant AdCa tumour sample FAP01_T3 showed a monoclonal expansion, with 479 mutations shared by all 10 crypts"
- 其他息肉："The 908 clonal mutations in the 7 crypts from polyp FAP01_P6 indicate that it is monoclonal"；"very few clonal mutations are present (21 shared by all 7 crypts)"
- 比例（bulk 部分）："polyclonal initiation is probably present in at least 25–40% of polyps"；"Selective sweeps occurring after lesion initiation can obscure a polyclonal population structure"
- Discussion："This intralesion heterogeneity can persist because sweeps are relatively rare, with long periods of stasis between such events."

## 能支持什麼

- 單克隆單位（crypt）真值：trunk 從 0 到數百個不等，取決於病灶是否經過 sweep〔論文〕。
- sweep 會「抹掉」先前的多克隆結構：觀察到的單克隆、長 trunk 不等於起始時就單克隆（Q2）〔論文〕。

## 不能支持什麼

- 息肉是癌前病灶，FAP 是遺傳性；只有 1 個腺癌有單一 crypt 樹。
- 沒有每 crypt 總負擔，不能算 truncal 比例（未取 Supplementary Table 4）。
- short read。

## 每腫瘤 truncal 比例與 clone 數是否可取得

- trunk 絕對數：可（上述 4 個病灶）。比例：要 Supplementary Table 4 或 Zenodo 資料，未做。

## 可再分析的資料

- Zenodo 10.5281/zenodo.13228021（processed source data，大小與授權未查）；GitHub `cancersysbio/HTAN-FAP`（畫圖資料）；程式 Zenodo 10.5281/zenodo.17372231。原始單一 crypt WGS：GSA HRA009036（受控）；bulk：dbGaP phs002371。
