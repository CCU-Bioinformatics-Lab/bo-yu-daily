（子代理原文，獨立驗證 2：保留組結果；程式 /bip8_disk/boyu114/autoexp_20261213_data/verify_hold/v.py、lib.py、v2.py、same.py）

結論：主張的數字成立。我自己寫的評分重算出來完全一樣。差別來源也查過：m2_end 每個樣本放進的假 SNV 比較少，不是真 SNV 被丟掉、讓樹變簡單。

**1. 重算結果**（自寫 newick 解析與評分，沒有 import score_noise.py）
- 整棵全對（3 個 haploclone seed 中 ≥ 2 個全對）：cal_tn 8、m2_hp 8、m2_end 17（各 240 棵）。
- m2_end 對 cal_tn 11:2，McNemar 精確 p 0.0225。m2_hp 對 cal_tn 3:3，p 1。m2_end 對 m2_hp 10:1，p 0.012。
- 換評分方式結論不變：
  - 單一 seed 全對：cal_tn 9／8／8，m2_end 17／14／19。
  - 3 個 seed 至少一個對：10 對 19。3 個全對：7 對 14。

**2. 是不是同一批樹**
- 3 組 × 2 purity × 120 seed 的 map 都在、沒有空檔。
- 同 seed 的 truth_tree.tsv 在三組完全相同，0 個不符。
- 真 SNV 的 ID 全是 cal_tn 的子集。三組真 SNV 的 ref／alt／CN／HP 逐列比對 450,847 列，0 列不同。
- 真 SNV 數量的差異只來自 m2 的隨機丟棄：m2_hp 丟 0.5%，m2_end 丟 4.1%。

**3. 評估漏洞**
- 每個樣本的假 SNV 數是固定的：cal_tn 153、m2_hp 145、m2_end 34。
- m2_end 丟掉的真 SNV 反而最多，所以不是樹變簡單。增益來自少了假 SNV 形成的多餘 clone：11 棵翻正的樹中，9 棵在 cal_tn 原本多出 1–2 群；平均假 clone 從 0.57 降到 0.36。
- 各格（全對數 cal_tn→m2_end）：
  - p1.0：K3 3→10、K4 2→3、K5 0→0
  - p0.7：K3 3→4、K4 0→0、K5 0→0
- 11 棵增益中有 8 棵在 p1.0／K3。K5 在每組都是 0，看不出 K5 有沒有效果。

**4. 反例與限制**
- 有 2 棵樹 m2_end 反而變差：p1.0 s1014（多出 1 個假 clone），p0.7 s1025。
- m2_end 並沒有在 read 上真的套用末端規則，而是直接用 HG008 估出的殘留假 SNV 比例（3.4%）和誤刪率模擬。結論只在「HG008 的濾除率能搬到其他資料」的前提下成立。
- 3 個 haploclone seed 的結果高度一致，真正的獨立單位是 240 棵樹，不是 720 次重建。
