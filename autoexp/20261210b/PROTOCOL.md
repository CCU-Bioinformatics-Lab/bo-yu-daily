# 評估規則（2026-12-10 17:52 寫定；之後不改，要改只能在檔尾追加並寫時間與理由）

## 評估指令
- (A) 分群評分：`python3 autoexp/20261208b/score_clusters.py IN_DIR CLUSTER_DIR SEED_FROM SEED_TO OUT.tsv`（原樣使用；輸出 count_ok、compat_ok、k_pre、k_true）；另寫 `autoexp/20261210b/eval_ablation.py`：加「主幹切開」（真值主幹 SNV 落在 ≥ 2 個群、第二大群 ≥ 20 個主幹 SNV）與「多切／少切」，彙整成 `score_ablation.tsv`（設定 × 格 × 指標）。在基線上跑過後 `chmod a-w`。
- (B) `autoexp/20261210b/eval_bulk.py <模擬株目錄> <輸出目錄>`：沿用上一輪 eval_bulk.py 的統計量，平衡區改用 Wakhan CN 段（CASTLE 到之前沿用上一輪代理，兩版並列）；加 COLO829。輸出 `score_bulk.tsv`。在基線上跑過後 `chmod a-w`。
- (C) `autoexp/20261210b/eval_tree.py`：上一輪 eval_tree.py 加新指標 S3′，其他不變。
- 真實端萃取（COLO829 逐位點表、Wakhan CN 段）只做一次，存 `autoexp_20261210b_data/real/`，`chmod a-w`。

## (A) 消融：怎麼判斷一項特徵「有影響」
- 模擬：N＝3、5；深度 40、60；purity 1；每格 20 棵（seed 101–120），共 80 棵；所有設定共用 seed。開場先確認開／關雜訊旗標時真值樹與 SNV 位置逐位元相同（若不同，改成「同 seed 產生真值、雜訊另抽」再比，寫進檔尾）。
- 指標（每棵樹）：compat_ok（主）、主幹切開、多切、少切；彙整成 80 棵的比例，另報各格。
- 比較：「只開這一項」vs 無雜訊，「全開拿掉這一項」vs 全開；配對（同一棵樹）。
- **有影響**＝任一指標配對差 ≥ 8／80 棵（0.10），且配對 McNemar p < 0.05；兩種比較都沒有 → 不放進 `--noise-profile`。只在一種比較有 → 放進，記為「交互作用」。
- 雜訊：無雜訊與全開各在 3 組不重疊的 seed（101–120、201–220、301–320，每組 80 棵）跑，記 compat_ok 比例的組間 SD；若 2 × SD > 0.10，門檻改為 2 × SD（開跑第一步追加在檔尾）。
- 共現對照：讀長、cis 兩項另跑 `--pair-pool` 關；影響只在開 pair-pool 時出現 → 記為「經由共現」。
- 護欄：每格（N × 深度）各自也報；某項只在單一格有影響時寫明，不平均掉。
- 真值參數：全開＝`--hp-ref-leak 0.05 --hp-leak-site-frac 0.2 --hp-rho 0.01 --depth-nb-k 100 --hp-mistag 0.002 --read-length 15000 --read-length-shape 2 --cis-cluster-frac <真實量> --cis-cluster-span 1000`（cis 比例在開場從 6 株真實 1 kb 同 HP 對的超額比例量，寫進檔尾）。

## (B) bulk：`--noise-from` 是否比參數化好
- 統計量：B1′＝平衡區 hVAF > 0.8 主幹 hVAF KS（主）；B2＝依 CN 狀態分層的全體 hVAF KS（Wakhan 到了才算）；B7 深度變異數／平均；攜帶 HP ref 比例依 homopolymer 長度（1、2–3、≥ 4）的相對誤差。
- 株分組：調參 HG008；保留 HCC1395、H2009、HCC1937、H1437、COLO829（HCC1954 在 Wakhan 確認有平衡區前只報描述）。另報逐株留一（每次用 6 株學、1 株驗）。
- 比較：無雜訊基線、上一輪參數化組合、`--noise-from`（HG008 學）三者；同株同 seed（seed＝1000 × 株序號＋1／2／3）。
- 採用 `--noise-from`：保留株 B1′ 平均比參數化低 > max(2 × 3-seed 平均 SD, 0.01)，且沒有一株變差 > 0.02；持平則參數化留著（較簡單）。
- 模擬端逐株：深度、SNV 數、主幹比例、CN（Wakhan 到了用逐株段，之前全 1+1）都取該株自己的（上一輪 verify_3 的教訓）。

## (C) 樹指標
- S3′＝依觀測 N（2、3、≥ 4）分層的 subclone CCF 分布 KS，按層樣本數加權；和 S3 並列，不取代上一輪主分數。
- 每個觀測模型都另報平凡對照「模擬 subclone CCF 換成 Uniform(0.2, 0.6)」。
- 資料集：TRACERx、PCAWG CliPP（調參）；TCGA、Morita、Miles 分開報告；Morita（突變樹）與 Miles（clone 樹）不合併。

## 探索軌
- 現有分數：(A) compat_ok；(B) B1′。
- 調參資料：(A) seed 101–120；(B) HG008 與 COLO829 的原始讀數。

## EDA 檢查（開場時跑，寫結果）
- 評估單位與切分：(A) 每棵模擬樹獨立；所有設定共用 seed 是刻意的配對。(B) 7 株互相獨立；COLO829 的真值來自 NovaSeq（short read），和其他株的 orthogonal-tools 真值做法不同 → 真值集差異單獨報。(C) 同上一輪。
- 缺值：未分相的 SNV 標「未分相」，不當 HP alt＝0；COLO829 LOH 區只剩一條 HP，不當成「HP 偏向」。
- 表面差異：株間深度與 ONT 化學版本不同（COLO829 R10 CRAM 195 GB）→ 模擬端逐株深度；COLO829 真值召回 0.88，漏掉的多為低 VAF → hVAF 低端偏少，報告時註明。
- 單筆敏感度：(A) 80 棵中拿掉某一格，結論是否改變；(B) 每株另報拿掉 CN 最複雜的 3 條染色體。
- 開場實測：COLO829 GRCh38 真值 SNV 42,993；CRAM 參考 GRCh38_no_alt；phased germline 依染色體存在；CASTLE 下載進行中（17:49 為 58 MB／6.7 GB）。

## 已知的評估漏洞
- (A) 全開組合的值來自上一輪 6 株擬合；消融只回答「在這組值下有沒有影響」，值改了要重跑。
- (A) score_clusters 的單拷貝判斷只看 1+1 區；所有設定都是 1+1，不受影響。
- (B) `--noise-from` 從真實位點抽，若在同一株學又同一株驗就是循環 → 只認保留株與逐株留一的結果。
- (C) 新指標是看過上一輪結果才提的（使用者決定採用試行），在 TCGA、Miles 上的結果才算沒看過的驗證。

## 追加 1（2026-12-10 17:56，看任何消融結果之前）：開場檢查後的設計修正
- 開／關雜訊旗標：真值樹（treeedges、cloneprops、events、genotypes）逐位元相同；每個 SNV 的 clone 與 allele 相同；位置會變（讀長相關旗標改變亂數序列）；cis 聚集會改約 2% SNV 的歸屬（它本來就是在改突變的擺放）。→ 樹層級配對成立。
- **共現要有資料**：1,000 SNV 散在全基因組只有約 10 個讀數對，讀長與 cis 兩項不可能有影響。所有設定（含「無雜訊」）一律加 `--snvs-per-mb 30 --read-length 15000`（真實 7 株約 10–65 個／Mb，取中間），約 240 對／棵。因此「gamma 讀長」這一項是「固定 15 kb」vs「gamma shape 2、平均 15 kb」。
- 4 格 seed 分開（同一 seed 不跨格）：N3／深度 40＝O+1..O+20、N3／60＝O+21..40、N5／40＝O+41..60、N5／60＝O+61..80；O＝100（主）、200、300（雜訊組）。
- 密度壓縮後部分 seed 會抽到重複位置而失敗（diplosim 照 CONIPHER 報錯）；失敗與否隨雜訊旗標變 → 配對只用兩個設定都成功的 seed，失敗數寫進結果。
- `--hp-mistag` 會讓 alt 讀數出現在兩條 HP；轉檔改用 `abl/convert.py`（上一輪轉檔的複本，只把 SNV HP 判成 alt 較多的那條，相等記 NA）。
- haploclone：預先分群（預設）＋ `--pairs`（pair-pool 預設開）＋ -b 1000 -n 3000 --num-chains 4，再 `map`。每棵約 3 秒。
- cis 比例：上一輪量到群集 SNV 佔 0.1%–37.5%（H1437 22.5%），取 `--cis-cluster-frac 0.2 --cis-cluster-span 1000`。
- 評分：`abl/eval_ablation.py`（count_ok、compat_ok、主幹切開、多切、少切、群間關係正確數、tree_exact＝群數對且所有群對關係正確）。

## 追加 2（2026-12-10 18:47）：加一個樹層級指標（看過 seed 組 100 的結果之後）
- 理由：外圈（意外 3、4）發現 compat_ok／樹完全對都要求群數對，5 clone 很少群數對，所以看不到「群間關係」的改變；12-08 的 C4 實驗就是用群對關係錯誤數評估。
- 新指標 R：每棵樹「推論群對關係錯誤數」（eval_ablation.py 已有的 rel_tot − rel_ok），依 N3／N5 分開；配對符號檢定（變好棵數 vs 變差棵數）。
- 判定「有影響」（R）：seed 組 100 與另一組沒看過的 seed 組（200）都符號檢定 p < 0.05、同方向。因為是看過資料才加的指標，只認兩組都成立的。
- 原 PROTOCOL (A) 的判定不變、並列報告；`--noise-profile` 的取捨改成「原判定或 R 任一成立」。
