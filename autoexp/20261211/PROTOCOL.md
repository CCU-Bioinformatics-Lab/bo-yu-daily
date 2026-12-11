# 評估規則（2026-12-11 09:55 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 產生：`autoexp/20261211/run_grid.sh <設定名> <seed 起點> "<diplosim 旗標>" "<特徵組>"`，輸出 `autoexp_20261211_data/grid/<設定名>/`（sim、in、clusters、run 為中間檔）。
- 評分：`python3 autoexp/20261211/eval_grid.py <設定目錄> > score.tsv`：每棵樹一列。沿用 `autoexp/20261208b/score_clusters.py` 的 count_ok、compat_ok（原樣呼叫），加上 20261210b 的主幹切開、多切、少切（`autoexp/20261210b/abl/eval_ablation.py` 的定義），與 20261210b (D) 的子克隆「找到／純找到」依真值 CCF 分帶（< 0.2、0.2–0.5、0.5–0.8、≥ 0.8）。先在 1+1 基線上跑過、確認和 20261210b 的腳本對同一批樹給出相同數字，再 `chmod a-w`。
- 真實端萃取（Wakhan 狀態分層的逐位點表）只做一次，存 `autoexp_20261211_data/real/`，`chmod a-w`。

## 特徵組（同一棵樹、同一份讀數配對比較）
- **F0 只用總讀數**：總讀數＋總拷貝數（major／minor），分群用 PyClone-VI（PhyClone 官方流程，`research/phyclone_research/summary.md`），再交給 haploclone `--hp-mode base -c <群檔>`。PyClone-VI 0.1.6：`fit -c 10 -d beta-binomial -r 10 --seed 1`，取 `write-results-file` 的 cluster_id（EDA：1,000 SNV 一棵 9 秒）。
- **F1 HP＋分相拷貝數**：`-i data_hp.tsv`（haploclone 預設預先分群，CN 感知）＋`--precluster-rho <ρ>`。
- **F1′ HP、忽略拷貝數**：F1＋`--precluster-ignore-cn`（分出「分相拷貝數」本身的貢獻）。
- **F2 F1＋共現**、**F3 F1＋片段狀態（A2）**：第二線 diplosim 補完後加入，在同一批樹上重跑。
- 所有組共用：`-d binomial -b 1000 -n 3000 --num-chains 4 --seed 1`（和 20261210b 相同）。ρ＞0 的格 HP 組給 `--precluster-rho` 同值；ρ＝0 的格不給。

## 怎麼判斷一個特徵有用
- 指標（每棵樹）：compat_ok（主）、count_ok、主幹切開、多切、少切；子克隆層級：CCF 分帶的純找到率。
- 比較：特徵組 vs F0（主），F1 vs F1′；同一棵樹配對，McNemar。
- **有用**＝compat_ok 或 0.5–0.8 純找到的配對差 ≥ 門檻，且 McNemar p < 0.05；門檻＝max(0.10 × 棵數, 2 × 3 組 seed 間 SD)。報告時同時給多切與主幹切開（不能只靠多切換來）。
- 雜訊：F0 與 F1 在 3 組不重疊 seed（101–、201–、301–）上各跑一次，記 compat_ok 比例的組間 SD，寫進檔尾後才看任何特徵比較。
- 護欄：每個拷貝數情境 × 純度各自報；某特徵只在部分格有用時寫明是哪幾格，不平均掉。純度 0.3 的格先單獨看（EDA 已見 12% SNV 在自己的 HP 上沒有 alt 讀數）。
- 多重比較：合併結論時用 Holm（同 20261210b `abl/pooled.py`）。

## 模擬格（真值參數，寫定）
- clone 數 3、5；`--n-snv 1000 --prop-truncal-snvs 0.6 --coverage 40`；純度 0.3、0.5、0.7、0.9（`--min/max-tumour-purity` 同值）。
- 拷貝數情境：
  - `cn11`：無拷貝數事件（對照）。
  - `cnmod`：`--prop-pos-gained 0.3 --prop-pos-lost 0.1`（diplosim 預設事件組合，含 subclonal）。
  - `cnloh`：`cnmod`＋`--gain-events gain_A gain_B gain_both cnloh_A cnloh_B`。
  - `cnwgd`：`cnmod`＋`--clonal-wgd true`。
- `--prop-snv-before-gain`：每棵樹由 seed 決定，0.1–0.9 均勻（真實範圍，20261210b B5）。
- ρ：0、0.01（第二線 `--hp-rho` 到位前只跑 ρ＝0）。
- seed：每格 10 棵 × 3 組。

## 探索軌
- 現有分數：F1 的 compat_ok 與 0.5–0.8 純找到。
- 調參資料：seed 組 101–；201–、301– 只用於驗證。

## EDA 檢查（開場時跑，結果）
- 評估單位與切分單位：一個 seed＝一棵樹；特徵組共用同一份模擬讀數（同一個 data_hp.tsv 衍生出所有組的輸入，開跑時用 cmp 確認 ref／alt 相同）。
- 缺值：snv_hp＝NA（自己 HP 上沒有 alt 讀數）的 SNV 不能當成「HP 上 VAF＝0」；haploclone 預先分群把它們排除在擬合外、事後指派（`src/data/precluster.rs` 註解）。純度 0.3 時佔 12%（EDA seed 1）。
- 表面差異：F0 與 F1 若一組用預先分群、一組不用，差異會被歸給 HP（20261210b verify_5）→ 兩組都先分群。base 不分群一棵 > 10 分鐘也不可行。
- 單筆敏感度：每格 10 棵，單棵就佔 10%；結論以 3 組 seed 合計（30 棵）為準，單格只報描述。
- EDA 異常：純度 0.3＋加倍：F1 預先分群只出 1 群（真值 4）→ 主線第一個瓶頸候選，不是評估問題。

## 資料與參數來源
- 模擬全部由 seed 決定；調參只用 101– 組，201–／301– 是保留組。
- 真實株沒有 clone 真值，只用於探索線描述與「切法像不像」；Wakhan 每株多組解：用 CASTLE 標為主要的一組，另一組只做敏感度。

## 已知的評估漏洞
- compat_ok 要求群數對：共現的好處（群對關係）可能看不到 → 另報群對關係錯誤（20261210b 的 N3／N5 群對指標）。
- 0.7 純度門檻敏感（verify_5：部分落在 0.65–0.69）→ 另報 0.6、0.8 兩個門檻。
- 整數拷貝數取 ceil（20261209 決定）：subclonal 拷貝數處的整數化本身會造成多切；F0（PyClone-VI 用 major／minor）與 F1 都受影響，比較時兩邊同樣取整。

## 追加（2026-12-11 09:58，開跑前、看任何結果前；原記 10:12 是筆誤）
- `cnloh` 改為 `--prop-pos-gained 0.1 --prop-pos-lost 0.3 --loss-events cnloh_A,cnloh_B`：原寫法 `--gain-events a b c` 不是 diplosim 的語法（逗號分隔）；而且 diplosim 預設流失事件已含 `cnloh_B`，`cnmod` 本來就有少量 LOH。改後 `cnloh`＝以拷貝中性 LOH 為主（EDA seed 5：0|2、2|0 共 30%）。
- 1+1 以外 compat_ok 不可靠：`score_clusters.py` 的群 CCF 只用單拷貝單倍型的 SNV 估（`ccfs_cn`），加倍後多數群只剩多拷貝 SNV、CCF 記成 0。→ 有拷貝數的格以 **count_ok、tree_exact、0.5–0.8 純找到** 為主指標，compat_ok 只報描述；cn11 仍以 compat_ok 為主。
- diplosim 會丟掉部分 SNV（「mutations not present at all」約 13%，流失事件帶走）：兩個特徵組共用同一份輸入，不影響配對比較。

## 追加（2026-12-11 10:13，看過 o100 調參組、沒看 o200／o300）
- 理由：瓶頸批評指出 k_detect 固定 CCF 差 0.05、不看純度與深度，純度 0.3 時大多數「少切」其實是資訊極限。
- 加報（不取代）：`k_oracle`（`autoexp/20261208b/score_clusters.py` 既有函式：從真值群出發、以 BIC 合併相鄰 CCF 群直到不再改善；只用單拷貝 SNV 的 HP 讀數）與 oracle_ok＝k_pre == k_oracle。cnwgd 沒有單拷貝 SNV，oracle 不可用，標 NA。
- 所有表格 3 clone、5 clone 分開報。

## 追加（2026-12-11 10:14，嘗試 1 後）
- 評估漏洞：count_ok／tree_exact 在主幹切開時可被抵消滿足（嘗試 1 逐棵證實）。之後判斷「有用」時，主幹切開率不得高於比較對象＋門檻；否則改以子克隆純找到（全部 CCF 分帶合計）判斷。

## 追加（2026-12-11 10:37，看過 o100、還沒看 o200／o300 的任何特徵比較）
- 評估漏洞：diplosim 保留被拷貝數流失帶走的 SNV（TRUE_CCF 0、腫瘤 alt 讀數 0；cnloh 每棵約 85 個主幹 SNV）。它們被分進最低的群，造成假的「主幹切開」（cnloh 所有方法 40／40）與假群。真實的變異呼叫不會回報腫瘤 alt＝0 的位點。
- 改法：所有特徵組的輸入（data.tsv、data_hp.tsv）先移除腫瘤 alt_counts＝0 的 SNV（`run_filt.sh`，沿用同一批模擬），在 `autoexp_20261211_data/gridF/` 重跑 F0、F1、F1m2，o100／o200／o300 全部格。之後的主結論只用 gridF；grid／grid2 的結果保留為「未過濾」紀錄。
- F1i 不重跑（只是診斷用）。
