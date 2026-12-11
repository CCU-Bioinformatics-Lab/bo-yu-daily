（子代理原文，D3：分群失敗是搜尋還是資訊；主代理未改寫。檔案：/bip8_disk/boyu114/autoexp_20261211c_data/d3/ 的 d3clust.py、summ_d3.py、run_d3.sh、out/*.json）

## D3 結果：瓶頸是資訊量，不是 EM 搜尋

結論：starts=100 時，搜尋失敗（SF）HP 2/80、noHP 1/80；其餘一對一沒成功的樹幾乎都屬「資訊限制」（IL）。就算拿真值去初始化 EM，甚至直接代入真參數、不跑 EM，一對一也只有 HP 23/80、noHP 12/80，這是兩條路徑的上限。

放棄條件：每格是 rand+randml、同一 purity 的 40 棵樹，看 starts=100。HP p0.7 = 2/40，剛好等於門檻，不到「<2」，嚴格說差一棵沒達成。其他三格是 0、0、1/40。那 2 棵都是網格差一格的小案例，所以實質上算達成放棄條件：瓶頸在資訊量，加 starts 或改搜尋沒有用。

HP 與 noHP 的差距：只看兩條路徑都不是 SF 的樹，差距一樣在。starts=100 有 74 棵：HP 17、noHP 7，HP-only 10 對 noHP-only 0，p=0.002。HP 的優勢不是搜尋造成的假象。

### 做法
- 包裝器 d3clust.py：mclust8s／mclust9s 的模型原樣複製；路徑 9 在記憶體裡做 nohp。一般搜尋跟原版完全一樣（rand_c100_p0.7 s101 上 cmp 相同）。
- 額外三件事（K_true 下）：真值初始化 A（中心放 true_ccf、權重真實比例）；真值初始化 B（真值分群做一次 profile M-step）；A、B 都跑 EM 取 ll 較高者為 ti；另外用 A 的參數只做一次 E-step 記為 truepar。
- one2one 從 strict.py 原樣複製。
- 分類：SF：Δpll > 2 或 ΔK > 2；IL：Δpll ≤ 0 且 ΔK ≤ 2；AMB：0 < Δpll ≤ 2。Δpll = (BIC_best − BIC_ti)/2（懲罰後，K 可不同）；ΔK = ll_ti − ll_search(K_true)（同 K）。原規則用未懲罰 Δll，改成懲罰後是因為 K_best 常小於 K_true。SFfix＝SF 且 ti 本身一對一。

### 總表（每條路徑 80 棵）
| starts | 路徑 | 成功 | SF | SFfix | IL | AMB | ti 一對一 | truepar 一對一 |
|---|---|---|---|---|---|---|---|---|
| 20 | HP | 18 | 11 | 3 | 48 | 3 | 23 | 23 |
| 20 | noHP | 5 | 13 | 3 | 59 | 3 | 12 | 12 |
| 100 | HP | 17 | 2 | 2 | 58 | 3 | 23 | 23 |
| 100 | noHP | 7 | 1 | 0 | 72 | 0 | 12 | 12 |

### 每格明細（每格 20 棵；最後兩欄 K_best<K_true／K_best>K_true）
| starts | 格 | 路徑 | 成功 | SF | IL | AMB | ti 一對一 | K小於 | K大於 |
|---|---|---|---|---|---|---|---|---|---|
| 100 | rand p0.7 | HP | 3 | 2 | 15 | 0 | 5 | 15 | 1 |
| 100 | rand p0.7 | noHP | 2 | 0 | 18 | 0 | 3 | 13 | 2 |
| 100 | rand p0.9 | HP | 5 | 0 | 14 | 1 | 6 | 11 | 1 |
| 100 | rand p0.9 | noHP | 3 | 1 | 16 | 0 | 4 | 9 | 3 |
| 100 | randml p0.7 | HP | 4 | 0 | 15 | 1 | 5 | 13 | 1 |
| 100 | randml p0.7 | noHP | 1 | 0 | 19 | 0 | 2 | 6 | 7 |
| 100 | randml p0.9 | HP | 5 | 0 | 14 | 1 | 7 | 8 | 1 |
| 100 | randml p0.9 | noHP | 1 | 0 | 19 | 0 | 3 | 4 | 8 |
starts=20 的 SF 較多（HP 每格 3/4/1/3，noHP 4/5/2/2），多數是 ΔK > 2 但 Δpll < 0（K_true 下漏了更好的解，但 BIC 仍不選）；真的改變 BIC 選擇的（Δpll > 2）只有 HP 3 棵、noHP 5 棵。最極端：randml s116 HP K=5 ΔK 207，starts 100 解掉。

### HP 與 noHP 配對比較（80 棵，McNemar）
| starts | 用哪個解 | HP | noHP | HP-only : noHP-only | p |
|---|---|---|---|---|---|
| 20 | 一般搜尋 | 18 | 5 | 13 : 0 | 0.00024 |
| 20 | 一般搜尋或 ti，取 Δpll 較好者 | 20 | 7 | 13 : 0 | 0.00024 |
| 20 | 只看 ti | 23 | 12 | 11 : 0 | 0.00098 |
| 20 | 兩條路徑都不是 SF 的樹（57 棵） | 15 | 5 | 10 : 0 | 0.002 |
| 100 | 一般搜尋 | 17 | 7 | 10 : 0 | 0.002 |
| 100 | 一般搜尋或 ti，取 Δpll 較好者 | 19 | 7 | 12 : 0 | 0.00049 |
| 100 | 兩條路徑都不是 SF 的樹（74 棵） | 17 | 7 | 10 : 0 | 0.002 |

### 值得注意的細節
1. starts=100 剩下的 3 個 SF 都很小：HP rand_p0.7 s105（最高群卡在 0.99，ti 1.00；Δ 2.1；網格 hard argmax 差一格；ti 一對一）；HP rand_p0.7 s106（Δpll 2.7，ti 一對一）；noHP rand_p0.9 s118（Δpll 0.9、ΔK 2.9，ti 非一對一）。全部修好頂多 HP +2、noHP +0。
2. IL 樹失敗方式：HP 主要是分太少（CCF 接近的兄弟群被併，例如 0.825 與 0.722 在 p0.7 合併，BIC 不讓它們分開）；noHP 在 randml 常分太多（每格 7–8/20），應是 multiplicity 混疊。
3. 真值也不一定站得住：truepar 與 ti 一對一數完全一樣（23、12）。IL 樹上真實分群連 EM 固定點都保不住，或 BIC 本來就不選它 → 資料裡的資訊上限，不是演算法問題。
4. starts 20 → 100：HP 18 → 17，noHP 5 → 7；差距 10:0 沒變。

### 重跑
- 逐樹結果 d3/out/<cell>_s<seed>_p<8|9>_n<NST>.json（320 個）＋ .best.tsv、.ti.tsv、.tp.tsv。匯總 summ_d3.py。
- 全部：job run d3_probe -- bash d3/run_d3.sh；python3 d3/summ_d3.py d3/out。單棵：python3 d3clust.py <in_dir> <8|9> <NST> <out_prefix>。6 平行約 2.5 小時。
