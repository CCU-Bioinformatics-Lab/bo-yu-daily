（子代理原文，P1：C3 便宜探針，2026-12-13）

**結論：放棄 C3（兩個預先登記的放棄條件都成立）。** SNV 數預測不了兄弟／子代（CV AUC 0.46–0.57，< 0.6）。CCF 有訊號（AUC 0.66–0.72），但這個訊號來自 diplosim 的生成規則（CONIPHER 二分樹＋Dirichlet(1) 比例），不是生長模型，沒有生物依據。

- 資料：tune2 L36 s3001–3120 真值。配對 (A,B)：CCF_B ≤ CCF_A，A 不是 trunk，真關係是 A 為 B 的親代或兩者同親代。「模糊」= B 的子樹接在 A 下或接在 A 的親代下，兩種都符合完整加總規則（容差 0.005）。
- 141 對模糊（93 棵；子代 73、兄弟 68）。L2 logistic，依樹分 5 折，重複 20 次：
| 子集 | n | AUC 只用 SNV 數 | 只用 CCF | 兩者 |
|---|---|---|---|---|
| 模糊（完整加總規則） | 141 | 0.556 | 0.658 | 0.646 |
| 模糊且 CCF_B < 0.1 | 62 | 0.460 | 0.717 | 0.693 |
| 任務字面規則（A+B ≤ P） | 174 | 0.567 | 0.657 | 0.653 |
- SNV 數為什麼沒用：diplosim 把 subclonal SNV 用均勻隨機切點切給各邊（`diplosim/src/evolution.rs` partition／snv_assignment，照 CONIPHER `evolution.py:35-50`），各邊可交換，和樹形、CCF 無關。SNV 數加進 CCF 反而稍降。
- CCF 訊號從哪來：模糊的兄弟對 68/68 的親代剛好兩個子代（CONIPHER 樹每個節點最多 2 個子代）；子代對有 41/73 的親代只有一個子代。所以「slack = CCF_P − CCF_A − CCF_B 大就是子代」只是二分樹規則加上 Dirichlet(1) 比例的結果（`mech.txt`）。真實樹有多叉（DECISIONS 12-08：TRACERx 比 CONIPHER 淺），把這當先驗等於把生成器規則寫進重建。
- SC4 失敗的 6 棵（8 個模糊對）：SNV 數方向不一致，例如 s3006 子代 B 只有 4 個 SNV，s3032 兄弟 B 有 142 個，s3066 同一個 A 下兄弟 n55、子代 n57。
- HG008（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/`，定性）：8 株都是葉，沒有取樣到的親代 clone，也沒有 bulk CCF，所以 CCF 規則無從對照。枝長：內部枝 4–127（兄弟對 {SC14,SC28} 68、{2D6,2E6} 31、{SC24,SC9} 17），私有枝 225–792。內部／末端枝比 0.24，在 diplosim 第 5 百分位，和 diplosim 的均勻切點不一樣，也沒看到「親代枝較長」的規律。不支持把 SNV 數當兄弟／子代的訊號。
- 意義：SC4 剩下的 5 棵順序錯，用現有特徵（VAF、配對、SNV 數）無法判斷，在 diplosim 上屬於資訊上限。要再推進，只能靠新的 long-read 特徵（例如連到小 clone 的 SV、甲基化），或者接受這是不可辨識的。

檔案：`p1/p1_pairs.py`（重跑：`python3 autoexp/20261213b/p1/p1_pairs.py /bip8_disk/boyu114/autoexp_20261213b_data/tune2/L36 3001 3120 autoexp/20261213b/p1`）、`pairs_all.tsv`、`auc.txt`、`mech.txt`
