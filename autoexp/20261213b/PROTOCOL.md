# 評估規則（2026-12-13 19:26 寫定，開跑前；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- 模擬：diplosim main `d3e4d2c`（`/bip8_disk/boyu114/autoexp_20261213b_data/bin/diplosim_main`），`--n-clones K --n-snv 1000 --coverage 40 --min/max-tumour-purity 1.0 --read-length L --snvs-per-mb D --seed <s>`，轉檔 `tools/diplosim_to_haploclone.py`。新特徵（甲基化、SV、成簇位置）都是新 branch 的選用旗標；同一棵樹有無特徵用同一 seed，基線也在同一份資料上跑。
- 基線（hpp）：haploclone main `4f85f67`（`/bip8_disk/boyu114/autoexp_20261213b_data/bin/haploclone_main`），`--hp-mode base --pairs --hp-data --segments run -d binomial -b 1000 -n 3000 --seed {1,4,5}`（num-chains 預設 8）→ `map`。
- 評分：`lab_report/haploclone_reconstruction/2026-12-12c_feature_eval_hp/score.py` 的 `score()`（群數對、一對一、整棵全對）＋ `autoexp/20261212b` 的 `compat.py`（相容集合）。開場複製到 `autoexp/20261213b/bin/`（score.py、feasible_trees.py）並 `chmod a-w`；基線指令 `base/run.sh`。

## 怎麼判斷一個做法有用
- 主指標：整棵樹全對；每棵樹以 3 個 haploclone seed 中 ≥ 2 個全對算對（多數決）。
- 雜訊：開場在調參組重跑基線 seed 1／4／5，各自的全對數全距 = R（結果追加在檔尾）。
- 採用門檻：調參組多數決全對比基線多 ≥ max(4, R+1) 棵，且配對 McNemar p < 0.05；保留組：方向相同，且多 ≥ 4 棵或 p < 0.05。
- 次指標（描述用）：相容集合、群數對、一對一；分群失敗與排樹失敗各救回幾棵。
- 護欄：直線樹與分支樹分開報，任一類全對減少 > 2 棵不採用；基線全對的樹變錯 ≤ 2 棵。
- 特徵強度掃描（甲基化平移大小與有平移的邊比例、SV 數）：每一格都和同資料基線配對比；結論只用**真實校準格**判採用，超出真實的格標「上限」。
- 比較用的切分：
  - 調參組：特徵檢查的平衡 50 棵（3 clone；直線 25：seed 1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39；分支 25：5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77），20 kb、每 Mb 5 個。
  - 保留組：seed 2001–2120，3／4／5 clone 各 40 棵；三種設定：HG008 ONT 型（36 kb、每 Mb 5.3 個）、HG008 ONT 超長型（111 kb、每 Mb 5.3 個；EDA 中位）與 20 kb、每 Mb 5 個。diplosim 讀長固定，真實長度分布很寬 → 標明限制。看結果前不用來選做法或參數；只用一次。

## 探索軌（門檻見 skill 的 outer.md）
- 現有分數：基線的多數決全對（每棵 0／1）與 MAP 樹對數似然。
- 調參資料：調參組 50 棵。
- 容忍差距 T：haploclone seed 間全距 R（開場量）。

## EDA 檢查（開場跑）
- 評估單位與切分：以 diplosim seed 為單位；調參（1–77）與保留（2001–2120）不重疊。
- 缺值：模擬全分相、無假 SNV（使用者固定參數）→ 結論標明「乾淨、全分相」。配對表沒列的不是 0。甲基化：真實 read 有 CpG 數為 0 或未呼叫的，不當 0。
- 表面差異：真實 SNV 成簇（`eda/multi_*.txt`：≥ 3 SNV read 約均勻的 4 倍），模擬均勻 → 多 SNV read 的結論要分「均勻」「真實成簇」報。
- 單筆敏感度：會因 haploclone seed 翻的樹在多數決下固定；另報拿掉這些樹的版本。

## 資料與參數來源
- 真實校準只用 HG008（共用副本）與已下載的單細胞／8 株結果；調參只用調參組。

## 已知的評估漏洞
- **循環**：模擬裡放進的甲基化平移／SV 是依假設產生，方法再把它讀出來。只有真實校準格的增益算數；「兄弟各自有平移」「每條邊都有平移」只當上限。
- 模擬讀數沒有錯誤：任何用同讀數連結（配對、多 SNV read、SV–SNV）硬判的做法，採用前要在 `--pair-read-error 0.01` 下仍過門檻（20261212b 追加）。
- 甲基化在 C>T 的 CpG 位置本身會改變：真實分析遮掉 SNV ±1 bp 的 CpG。

## 追加 2026-12-13 19:27：開場雜訊（看任何做法結果前）
- 基線 seed 1／4／5（haploclone main 4f85f67，8 chains）整棵全對 27／26／25 → **R = 2**；多數決 25（直線 18、分支 7）；會翻的樹 s2、s5、s36、s45、s63（`base/noise.txt`）。
- 採用門檻定為：調參組多數決全對多 ≥ 4 棵且 McNemar p < 0.05。容忍差距 T = 2。
- 多數決失敗 25 棵：群數錯 10（全是 3→2：s4 s8 s20 s24 s25 s28 s34 s41 s42 s60）、群數對但一對一錯 7（s9 s10 s12 s19 s32 s39 s71）、一對一對但樹形錯 8（s5 s22 s26 s35 s36 s45 s63 s77，全是分支樹）。

## 追加 2026-12-13 19:49：保留組執行與 scratch 的判定（看保留組任何結果前寫定）
- 保留組照原定：seed 2001–2040 K=3、2041–2080 K=4、2081–2120 K=5（`--n-clones K`），每棵 1000 SNV、40×、purity 1。設定：L36（36 kb、5.3／Mb，主判定）、L20（20 kb、5／Mb）、L111（111 kb、5.3／Mb）、L36e（36 kb、5.3／Mb、`--pair-read-error 0.026`，ONT 實測配對雜訊，SURPRISES 4）。
- 受檢：scratch（`scratch/scratch_method.py` md5 741c4cf4，凍結，確定性單次）。基線 hpp seed 1／4／5 多數決。
- 判定（L36）：scratch 全對比基線多 ≥ 4 棵且 McNemar p < 0.05，且 K=3／4／5 任一子集全對減少 ≤ 2。L36e 報方向與大小（讀錯壓力：若反轉則不採用）。L20、L111 只報。另報相容集合、群數對、一對一。
- 保留組只用一次；不據此改 scratch。
