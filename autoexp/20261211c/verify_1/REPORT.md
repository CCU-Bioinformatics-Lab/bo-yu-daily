（子代理原文，verify_1：T3 v2 主張的獨立驗證；主代理未改寫。檔案：/bip8_disk/boyu114/autoexp_20261211c_data/verify_1/ 的 t3_dbg.py、t3_dumb.py、indep_hc.py、res_real.tsv、res_dumb.tsv、res_nocons.tsv、randml_hp_dbg.txt）

## 結論
帳面上的數字我全部重現了，haploclone 的樹也沒有被讀錯。但 E2、E3、E5 的大幅增益主要不是讀數訊號，而是「真值拷貝數加上模擬器的設計規則」把答案洩漏出來。比較能代表一般情況的 randml 只有 16 比 13（3 勝 0 負，統計上不顯著）。這個說法不能拿來當作「long read 特徵改善樹重建」的證據。

## 1. 重算結果
- 在 verify_1/ 重跑了 t3_tree2.py，共 400 列（10 個 cell × HP/NOHP × 種子 301–320）。和 t3b_m2tc.tsv 逐列比對，0 列不同。
- 宣稱的數字全部成立：E2 combined 40/40，haploclone 7/40；E3 40/40 對 8/40；E5 HP 31/40、NOHP 20/40，haploclone 6/40；randml 16 對 13；E1 13 對 13（增益事件不產生限制）。
- 另寫 newick 解析器 indep_hc.py（堆疊），haploclone 完全正確的次數一樣是 E1 13、E2 7、E3 8、E5 6、randml 13。
- hc_ok 和 <cell>/TC/score.tsv 的 tree_exact 逐個種子比對，200 個全部一致。基準沒有被讀錯而壓低。
- 小提醒：randml_c100_p0.7 種子 317 中，haploclone 把兩個 cluster 併成同一個 clone，腳本取多數那個。只影響這一例。

## 2. 漏洞
a. 真值拷貝數（最大的限制）
- seg_a1/a2/b1/b2/seg_phi 由 convert4.py 直接從 truth/genotypes.tsv 和真實 clone 比例算出：每個 SNV 位置的真實相位拷貝數狀態加精確 phi。
- 所以「哪些 SNV 落在事件區段裡」「事件發生在 a 還是 b 族群」「事件 clone 的 CCF（用 phi 在 0.1 內配對 cluster）」都等於直接拿真值。
- haploclone 基準吃的是 data.tsv，只有 major/minor 拷貝數，沒有次克隆拷貝數。兩邊資訊量不對等。
- 選樹步驟本身沒有讀 truth.tsv 或 truth_tree.tsv，真值樹只用在評分。
b. 模擬器規則讓限制必然正確（E 設計的關鍵）
- diplosim 設計模式預設 --constant-multiplicity true（CONIPHER prevent_subclonal_cnas）：次克隆事件只能放在「非祖先分支的次克隆 SNV」位置上。加上真值 seg 欄位，只要 cluster X 在 E 的事件區段裡有 SNV，X 在構造上就一定不是 E 的祖先。
- 副本 t3_dumb.py 加「不看讀數」規則（DUMB=1）：只要 X 在 E 的事件區段裡有 SNV，就記成「X 不是 E 的祖先」。結果 E2 40/40、E3 40/40（同讀數版）；E5 HP 40/40、NOHP 40/40（比讀數版 31、20 還高）。E 設計的成功完全由洩漏決定。
- 換到 randml，這條規則掉到 7 和 6（haploclone 13），因為 randml 有真的「是祖先」限制（例如 LLR +600）。讀數版在 randml 才是真正在用訊號。
- 取消限制（NOCONS=1）時，combined 和 haploclone 完全相同，所以增益全部來自限制。
c. 限制只有一種：E2、E3、E5 被測組合永遠是 X ∈ {C2, C3}、E = C4，全是「不是祖先」。E 系列從沒檢驗過「是祖先」。
d. 設計正好打在 haploclone 的弱點：haploclone 幾乎每次把 C2、C3 放對，錯的只有 C4；偏好串成一列把 C4 掛在 C3 下（E2 24/40）。兩個「不是祖先」限制加加總規則剛好唯一決定真值樹；E2、E3 最佳集合只剩一棵。E5 的 31 次裡有 3 次（NOHP 2 次）是平手時靠 best[0] 的列舉順序挑中（偏好掛在主幹下，正是真值）。
e. HP 幾乎沒有貢獻：E2、E3 的 NOHP 也是 40/40；只有 E5 看得出（31 對 20），而 E5 用 DUMB 規則就能 40/40。randml HP、NOHP 都是 16。支持的是「有正確的次克隆拷貝數就能幫忙」，不是「long read 特徵有幫助」。

## 3. 反例與穩健性
- DUMB 規則在 E 系列全部 40/40，勝過讀數版 → E 系列不能證明讀數或 HP 的價值。
- E1（增益）沒有任何限制。
- randml：HP 有 25/40 個種子產生限制，其中 4 個含錯誤限制；NOHP 21 個，其中 2 個含錯誤。各贏 3 輸 0，符號檢定 p ≈ 0.25，不顯著。
- 附帶：t3d_m2est.tsv（cncall 估計的拷貝數）E2 40/39、E3 40/40、E5 30/19、randml 14/15；cncall 從真值狀態和已知區段邊界模擬，同樣的洩漏多半還在，未深入驗證。

## 建議的說法
「在已知真實 cluster 和真值次克隆拷貝數的前提下，用移除事件推出的祖先限制，在隨機設計 randml 上從 13/40 提升到 16/40（3 勝 0 負，不顯著）。E 系列的 40/40 是由 prevent_subclonal_cnas 規則加上真值拷貝數決定的，不看讀數也能做到，不能當作讀數訊號的證據。」
要讓說法成立：用 --constant-multiplicity false 或讓事件區段含祖先 SNV 重跑 E 系列；改用估計的拷貝數且區段邊界也要估計；randml 增加種子數。
