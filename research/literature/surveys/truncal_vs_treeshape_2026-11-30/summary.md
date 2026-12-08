# truncal 比例 vs 樹形類別：同癌別、比例相近時，樹形會不會不同？（2026-11-30 總結）

**問題（使用者 2026-11-30）：** 有沒有論文或資料集能說明 truncal 比例和演化樹形狀類別有沒有關係？類別定義寬鬆即可。重點是：同癌別、truncal 比例相同時，樹形類別有沒有差異。

**用到的會議：** 11-25（Q2、Q3、Q5）。所有資料都是 short read 或單細胞，只當背景與參數依據，不能當驗證參考。

## 結論

1. **比例相近時，多種樹形都會出現。**
   - 實測：TRACERx、TCGA 每個癌別的每個 truncal 三分位裡，都同時有 mixed 樹和 star 樹〔再分析〕`lab_report/sim_vs_real/2026-11-30_truncal_vs_treeshape/`。
   - 論文：同一癌別內，多種樹形並存（HCC、NSCLC、CRC、ccRCC；T61–T63、T66）〔論文〕。
   - 單細胞：MPN 病人 trunk 比例都約 0.1 時，可以是星狀爆發，也可以是慢擴張的長分支〔再分析〕`lab_report/sim_vs_real/2026-11-30_sc_trunk_vs_shape_mpn_cml/`。
2. **固定 clone 數後，兩者只有弱相關，方向也不一致。** TCGA 的分支樹 truncal 略高（排名差 +0.105，p = 0.0005）；TRACERx 沒有一致方向〔再分析〕。這個方向和「sweep → trunk 長 → 樹較直」相反。
3. **有論文說「直線或長 trunk 的類別，trunk 比例較高」，但多半是循環論證。** 例如 Liao 2020（T61）、phyC（T62）、Cross 2018（T60，p = 0.06）。它們分類時已經用了標準化邊長，也就是 trunk 比例本身〔推論，線 A〕。Wilms（T41）和兒童 t-MN（S24）的作者認為，trunk 長度和樹形由同一組因素一起決定：driver 數、MRCA 時間、有沒有 sweep。但兩者都只有幾個病人，沒做檢定〔論文〕。
4. **模型認為兩者可以分開。** truncal 比例主要由起始前累積的突變決定；樹形主要由起始後的動態決定，例如死亡率、空間結構、生長方式（T80 Bozic、T40 Niida、T82 West、T83 Fu）〔模型〕。Niida 的模型裡，driver 強時走 linear-replacing，clonal 比例高；但「高 truncal」不只對應一種樹形〔模型〕。
5. **重建方法和取樣方式會同時影響兩者。**
   - bulk 重建的樹常不唯一，TRACERx 中位數每人 3 個解（T81）〔論文〕。
   - 在同一空間區塊內取樣，樹看起來像 linear 或 neutral；跨區塊取樣，看起來像 branched（T67）〔論文〕。
   - 單細胞解析度和取樣範圍會改變 trunk 長度（S42 vs S43、S41）〔論文〕。
6. **新的落差：** 3 個 clone 時，真實重建資料的直線比例是 TCGA 11%、TRACERx 28%，diplosim 是 66%〔再分析〕。要先排除重建偏差（單一樣本時，兩個 subclone 的 CCF 加起來 > 1 才判成直線），才能判斷 diplosim 該不該改〔推論〕。

**一句話：** 在已查的論文和資料裡，truncal 比例不能決定樹形類別。比例相近的腫瘤，樹形各式各樣。固定 clone 數後最多只有弱相關，而且方向不一致。沒有論文用「只看拓撲的分類＋控制 clone 數」直接檢定過。

## 搜尋範圍（「沒找到」的範圍）

- 線 A（多區域 bulk）：`laneA_multiregion.md`，新建 T60–T67。Jamal-Hanjani 2017、PLANet 2026 沒有 PMCID，沒讀；Ling 2015 只讀了摘要；補充表因為 PMC 擋自動下載，沒有取得。
- 線 B（單細胞、colony、LCM）：`laneB_singlecell.md`，新建 S41–S43；Wilms 用既有的 T41。查了 Europe PMC 兩組查詢（2018–2026）。CML 帶突變的樹（RDS，66 MB＋59 MB）和 Oliver 2022 的補充資料（約 60 MB）沒下載。
- 線 C（理論、泛癌、方法）：`laneC_theory_pancancer.md`，新建 T80–T83、T85；Davis 2017 用 T65。REVOLVER、TreeMHN、Lahouel、Lynch 的族群遺傳學模型沒讀。
- 前一輪已核對過、本輪沒重查：Dentro 2021、Frankell 2023、Turajlic 2018、Noble 2022（`../truncal_rate_timing_2026-11-26/*_check.md`）。

## 對 diplosim（給週會，不是決定）

- 「樹形和 truncal 比例獨立抽」在現有證據下沒有被否定。讓兩者連動（候選 B，`../truncal_rate_timing_2026-11-26/summary.md` §9）缺少直接的定量依據。
- N = 3 時直線比例 66% vs 真實 11–28%，這可能比 truncal 連動更值得討論。可以列成週會候選：先查 CONIPHER 模擬器的樹形抽法，再判斷這個落差是重建偏差還是真的差異。
