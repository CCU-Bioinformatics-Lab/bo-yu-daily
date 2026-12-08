# 核對：Frankell 2023（TRACERx421）有沒有研究「truncal 比例 vs 樹拓樸／clone 數」（2026-11-28）

**結論：沒有直接研究。** 全文沒有拿 truncal 比例（或 mutational ITH＝subclonal 突變比例）去和直線／分支、或 clone 數做相關。最接近的兩件事：(1) 近期大 subclone 擴張的區域，區域 subclonal 多樣性較低；(2) 作者自己的模擬器把樹拓樸和 truncal 比例分開抽，等於假設兩者獨立。

**論文：** Frankell AM et al. The evolution of lung cancer and impact of subclonal selection in TRACERx. Nature 2023（PMC10115649，doi:10.1038/s41586-023-05783-5）。

**讀法：** Europe PMC fullTextXML 轉純文字；逐段讀 Results 全部、Discussion、Methods「Identifying mutation subclonal clusters…」「Classifying the clonality…」「A realistic simulation framework…」「Simulating tumour phylogenetic tree topology」「Simulating the evolution of somatic mutations…」，以及 Extended Data 圖說。關鍵字：truncal、mutational ITH、number of clones、linear、branch、regional diversity、tree topology。全部〔論文全文〕；Extended Data 圖本身與 Supplementary 沒看。

## 1. 資料與定義

- 421 位早期、未治療 NSCLC；1,644 個區域多區域 WES，深度中位數 413×（short read）。401 個腫瘤建得出樹。
- truncal 定義：「we defined a mutation cluster as truncal if all other clusters could be nested within it … This corresponds to the most recent common ancestor (MRCA) cell of the tumour cells that we sequenced.」
- mutational ITH：「the percentage of mutations which are subclonal」（Fig. 4b 圖說），也就是 1 − truncal 比例。
- 每個腫瘤平均「4.2 truncal and 2.8 subclonal driver mutations」。

## 2. 和 truncal 比例（mutational ITH）有關的結果

- 只拿來比預後：「no significant relationship was observed between mutational ITH and DFS (Fig. 4b; HR = 0.85, 95% CI = 0.64–1.13)」。
- 作者的說法：「these data highlight the need to consider not only the number or proportion of subclonal mutations but also the clonal architecture specific to each tumour region」，也就是比例本身不夠，要看克隆結構。
- **沒有**拿它和樹形或 clone 數做相關。

## 3. 和樹形、clone 數最接近的結果

- 近期擴張 vs 多樣性：「Large recent subclonal expansions were associated with low regional subclonal diversity (Wilcoxon test, two-tailed, P < 0.001; Extended Data Fig. 9c)」。這是「區域層級的大 subclone ↔ 區域多樣性低」，不是 truncal 比例。
- 擴張多半是 ancestral（89%），擴張的 subclone 之後還長出其他 subclone；26% 的腫瘤有 terminal node 的近期擴張。
- 擴張和選擇：有 illusion of clonality 的 subclonal 突變 dN/dS = 2.09（LUAD），沒有的 1.33。
- clone 數：模擬時每個腫瘤 8–30 個 clone，依區域數分 3 組（{8…16}、{12…24}、{22…30}），作者說是「clones observed in the TRACERx 421 cohort as well as in previous studies」。也就是 clone 數主要跟取樣區域數有關〔推論：取樣多偵測到的多〕。

## 4. 作者的模擬器：樹形和 truncal 比例分開抽

- 樹形：「we simulated a random tree topology by first generating T as a full rooted binary tree with n leaves and then we iteratively removed random leaves」。
- SNV：「we randomly assigned SNVs to the edges of T by preserving the proportion of truncal compared with subclonal mutations observed in the given empirical distributions」。
- 限制條件：「proportion of truncal mutations <90%」。
- 所以 TRACERx 模擬器（diplosim 的 CONIPHER 來源）也是先定樹、再依經驗分布切 truncal 比例，兩者沒有連動〔論文〕。diplosim 的作法（`diplosim/src/topology.rs:109` → `evolution.rs:273`）和它一致〔程式〕。

## 5. 對我們的意義〔推論〕

- Dentro 2021 和 Frankell 2023 都沒有直接測「truncal 比例 vs 樹形／clone 數」（`dentro2021_check.md`）。在這兩篇的全文裡，沒找到支持「兩者有因果連動」的直接證據。
- TRACERx 的模擬器假設兩者獨立，diplosim 也一樣；這讓第 9 節方案 A（維持獨立）有前例可循，但前例不等於證明。
- 沒查：Supplementary Note、Extended Data Fig. 9 的圖本身、companion paper（Al Bakir 2023 轉移）。TRACERx 有公開每個腫瘤的樹與 truncal 數，若要自己算相關，那會是〔再分析〕，而且要先問這個結果能不能改變決定。
