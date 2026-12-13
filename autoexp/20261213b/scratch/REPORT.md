（子代理原文，從頭做：不帶主線 context 的自建方法，2026-12-13；主代理未改寫）

**結論：** 我從零寫的方法在 50 棵樹上整棵樹全對 **34/50**，haploclone 基線是 28/50（3 個 seed 多數決）。配對比較：我對、基線錯 **6** 棵；基線對、我錯 **0** 棵（精確 McNemar p ≈ 0.03）。一對一 35 對 31；群數對反而較少，36 對 40。
- 6 棵贏面裡，3 棵是分群（s9、s30、s32：基線群數對，但 SNV 分錯，一對一失敗）。另 3 棵是排樹（s18、s36、s63：兩邊分群都對，基線把兄弟排錯）。這 3 棵兄弟中都有一個 CCF 很小（0.002–0.18），我的平手規則「偏兄弟」可能是主因，沒逐棵確認。
- 原本瞄準的「兩個巢狀、CCF 接近的 clone 被併成 2 群」**大多沒有救回**。仍失敗的 16 棵中有 14 棵我也只分出 2 群（s4、s8、s10、s12、s19、s24、s25、s28、s34、s39、s41、s42、s60、s71），這 14 棵基線也全錯。另 2 棵：s20 群數對但一對一失敗；s5 把兄弟排成父子（真值 0.05 與 0.32）。這些看起來是單一 SNV 的資訊上限，只有逐 SNV 二項分布加上稀疏配對（每棵約 89 對）時分不開。

**方法（5 行）：**
1. 每個 SNV 只看帶 SNV 那條 HP 的 alt／ref（1+1、purity 1 時另一條 HP 沒有資訊）。似然用零截斷二項（輸入已丟掉 alt = 0 的位點），錯誤率 e = 1e-3。
2. 主幹群的 CCF 固定為 1，所以帶 SNV 的 HP 上只要有 ref read，幾乎不可能是主幹。其餘 K−1 群用 EM 求 CCF（M-step 用 999 點網格）；每個 K 有 8 組起始值，K = 1..5，用 BIC 選 K。
3. 列出以主幹為根的所有樹。每棵樹的分數 = 有 sum rule 約束的 SNV 似然（SLSQP）＋同讀數配對似然：依細胞比例算 11/10/01/00 四種讀數型態的多項分布，兄弟的 P11 = 0、父子的 P11 = 子的 CCF。
4. 分數平手時選鏈狀邊較少的樹（偏兄弟）。
5. 選定樹後，對有配對的 SNV 跑 5 輪 ICM 重新指派（SNV 項＋配對項）。全程確定性，不需要多 seed；只讀輸入，不讀真值。

**誠實說明：**
- 方法在計分前就凍結（scratch_method.py md5 741c4cf4），只計分一次，計分後沒有改任何東西。
- 凍結前只做過兩件事：在 1 棵真實輸入上試跑時間（沒計分）；用我自己寫的合成產生器（不是 diplosim，沒有配對）檢查 BIC 選 K 是否合理，看完沒改參數。
- 「平手偏兄弟」是先驗選擇，計分前就定了。但我從 context 的 memory 摘要裡已經知道「ties always-branch」這個先前發現，所以它不算完全獨立的決定。
- 主幹固定為 1 這一步依賴資料無雜訊（另一條 HP 的 alt 與未分相讀數全是 0，我只從輸入確認過）。有真實假陽性或錯誤率時，這個優勢多半會縮水。
- 運算量：50 棵樹 20 平行，牆鐘時間 48 秒（CPU 約 6.6 分鐘），遠低於預算。

**檔案：** 方法 `scratch/scratch_method.py`；計分 `scratch/score_scratch.py`；合成檢查 `scratch/syn.py`；輸出 `/bip8_disk/boyu114/autoexp_20261213b_data/r1/L36/s<seed>/scratch_map.{tsv,nwk}`；逐棵結果 `/bip8_disk/boyu114/autoexp_20261213b_data/scratch/score_out.txt`、`run_out.txt`

**重跑指令**（在 /bip8_disk/boyu114/main_work 執行）：
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in <50 個 seed>; do echo /bip8_disk/boyu114/autoexp_20261213b_data/r1/L36/s$s; done | xargs -P 20 -n1 python3 autoexp/20261213b/scratch/scratch_method.py
python3 autoexp/20261213b/scratch/score_scratch.py
