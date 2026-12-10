# autoexp 20261210 總結

期間：2026-12-10 14:05～17:20（截止 2026-12-11 13:00，提早收尾，理由見 LOG 17:20）。branch `autoexp/20261210`，起點 tag `autoexp-start-20261210`。
diplosim 改動在 branch `realism-20261210`（從 `site-overdispersion` 開，都沒 push、沒合併）；haploclone 沒改，只跑凍結的 binary。
報告：`lab_report/sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/README.md`；findings Q4 已更新。

## 結果
所有數字都經過 6 次獨立驗證（`verify_1`–`verify_6/REPORT.md`），每次都修正了結論；以下是修正後的版本。

### 演化樹（主線）
- **調參集平均距離 0.218 → 約 0.14**（TRACERx、Morita、PCAWG CliPP），全部來自觀測模型，生成器沒改。
  - TRACERx（多區域）0.247 → 0.089：只併 SNV < 5 的群（Frankell 2023），不用 CCF 間距。同條件增益約 0.03、其餘來自 N 對上；增益在 6+ 層（權重 80%），小樹沒改善（verify_1）。
  - Morita（AML 單細胞突變樹）約 0.31 → 0.19：主幹 1＋Poisson(0.5)、每個 subclone 1 個 driver 的突變樹觀測；但平凡的「加直線性」一樣好，λ 沒被辨識，機制未定（verify_2）。
- **生成器替代都較差**：遞迴樹（調參 0.247）、`--chain-prob` 0.2／0.4／0.6（0.217／0.167／0.155，TRACERx 都變差）、clone 比例 α 0.5／2（0.179／0.176）。
- **單樣本 bulk 的 subclone CCF 落在約 0.2–0.64**（PCAWG），TRACERx 單一區域有 54% > 0.6；截到這個範圍讓分布距離減半，但平凡的 Uniform(0.2, 0.6) 一樣好 → 範圍確定、機制未定（verify_6）。
- 保留集 TCGA 0.095、Miles 0.486（觀測模型修改不影響這兩個資料集）；TCGA 19 癌種多數 ≤ 0.2，攝護腺、胰臟最差。
- 「不需要癌種專屬參數」已撤回：癌種間 CCF 間距的順序只用 clone 數就排得出（verify_4）。

### bulk（第二線，6 株 ONT：HG008 胰、HCC1395／HCC1937／HCC1954 乳、H1437／H2009 肺）
- **HG008 校準的均勻漏讀不能轉到其他株**（保留株主幹 hVAF KS 0.219 → 0.396）。
- **建議組合（全 opt-in）**：`--hp-ref-leak 0.05 --hp-leak-site-frac 0.2 --hp-rho 0.01 --depth-nb-k 100 --hp-mistag 0.002 --read-length <8.5–23 kb> --read-length-shape <2；HCC1395 型 5>`。
  - 主幹 hVAF（hVAF > 0.8，PROTOCOL 追加 4）保留株 0.219 → 約 0.06（f 0.2）；逐株留一每折都改善（verify_3、verify_5）。
  - 深度離散：正常樣本也離散；校正區段尺度後 k ≈ 85–135（verify_4）。
  - alt 在攜帶 HP 的比例 0.9973–0.9987 對上（HG008 0.9928 例外）。
  - 共現：讀長分布是 gamma，60 kb 的尾巴把 shape 定在約 2（H2009）、5（HCC1395）；固定讀長在超過平均讀長後算成 0。
- **攜帶 HP 上的 ref 讀數（使用者 16:45 提醒）**：hVAF 0.7–0.9 的位點是真的未突變分子（longphase-s 的 HP1 而非 HP1-1；相鄰 SNV 的 ref 讀數一致），hVAF ≥ 0.9 的分不出讀錯或少量真分子；ref 量隨 homopolymer 長度上升（≥ 4 時 2–3 倍）（verify_5）。
- germline ρ 6 株 0.010–0.015；1 kb 內同 HP 聚集普遍存在；遠距同 HP 來自 kataegis 類群集（HCC1954、H1437）與 LOH 區段（HCC1395 chr6／16、H1437 chr9）。
- 拷貝數 2+0 區突變在複製前的比例：HCC1395 0.474＝diplosim 約 0.48；HG008 0.667 [0.49, 0.80] → 沒看到 CNA 先後模型的缺口。

### diplosim 新旗標（branch `realism-20261210`，預設輸出逐位元不變、cargo test 全過）
`--chain-prob`（69c4cd0）、`--hp-leak-site-frac`（d18c682）、`--depth-nb-k`（45017f6）、`--read-length-shape`（97225e2）、`--hp-mistag`（5d21911）。

## 給重建軟體的改進建議（使用者要求的專節；這輪沒有改 haploclone）
1. **主幹切開**：在逼真 bulk 雜訊下，haploclone 預設預先分群 8–10／10 棵樹把主幹切成兩群；`--precluster-gate`＋ρ 0.02 只救回 0–6／10（ref 集中在少數位點時 ρ 吸收不了）。預先分群應加「位點層級的攜帶 HP ref 成分」（零膨脹），而不是加大 ρ。
2. **區分讀錯與真分子**：用 longphase-s 的 HP1-1／HP1 讀數層級標記，或相鄰 SNV 的 ref 讀數是否一致（LOG 16:46 的方法），把「真的未突變分子」（subclone、拷貝數）和「讀錯」分開；只對後者放寬。
3. **依序列脈絡降權**：攜帶 HP 上的 ref 隨 homopolymer 長度上升，hVAF 似然可依位點的 homopolymer 長度放寬或降權。
4. **單樣本近 clonal subclone**：單樣本 subclone CCF 幾乎都 < 0.64；CCF 更高的 subclone 可能被併進主幹，主幹 SNV 數被高估。long read 的共現一致性可能分得出（未測）。
5. **多區域參考樹依區域數分層**：TRACERx 小樹 89% 只取 2 區，2 區時私有群只能當兄弟；拿 TRACERx 當驗證參考時要依區域數分層。
6. 單樣本時直線樹永遠符合 sum rule；TCGA（PhyloWGS）的樹形接近「最分支相容樹」端點，haploclone MAP 則偏好直線（12-08 REVIEW）→ 不同重建工具在不可辨認的樹上偏向不同，比較時要固定端點。

## 有用與沒用的做法
- 有用：每個資料集配自己的觀測模型；配對模擬（輸入 N 與主幹比例、比輸出統計量）；跨株共用參數＋逐株留一；用真實資料先量現象再加旗標（漏讀的深度曲線、深度離散、讀長尾巴）；相鄰 SNV 共現檢驗（使用者提醒後）；每個結論派獨立驗證（6 次都改了結論）。
- 沒用：生成器替代（遞迴樹、chain-prob、α）；PCAWG 偵測下限、放寬單樣本解析度、靠近主幹併入（都用 S3 判，S3 看不出）；Morita 的 SNV 比例突變樹；各區偵測模型（嘗試 6）；HG008 單株校準套到其他株。

## 限制
- 本機沒有細胞株 CN 段，平衡區代理很弱（HCC1954 被排除）；bulk 模擬端只到「逐株主幹比例＋全 1+1」。
- 樹的比較對象都是重建樹；單細胞 panel 的節點定義和 bulk 不同；小樹層每層只有 18–30 個真實腫瘤。
- 偵測窗、嘗試 9、Morita 機制都只到探索等級。
- 我自己違反過 PROTOCOL (B)（模擬端沒逐株），verify_3 抓到後用追加 4 修正並重算。

## 需要使用者決定的事
1. **合併 diplosim `realism-20261210`？** 5 個新旗標都預設關、輸出不變；建議值寫進 DECISIONS（仍預設關）。
2. **下載 CASTLE `castle_benchmarks`（6.7 GB，含 Wakhan 逐株 CN 段）？** 有了才能做全 hVAF 分布、LOH 區 cis 聚集與 HP1 真分子比例的逐株比對。
3. **AML 的比較對象要用突變樹（Morita）還是 clone 樹（Miles）？** 兩者要求的直線性相反。
4. **下一輪的樹形評估是否把 S3（最近間距）換成「依觀測 N 分層的 subclone CCF 分布」**，並考慮逐癌種參數（攝護腺、胰臟最差）？
5. 收尾時刪不掉的中間檔（權限擋下），請自行刪除：見下方「新增的產物」。

## 沒處理的意外
- 意外 3（小樹較星狀）：部分解釋（2 區取樣），樣本太少分不開。
- 意外 4（單樣本少高 CCF subclone）：範圍確定、機制未定，需要同一腫瘤的多區域資料。
- 意外 5／7（Morita 直線性）：機制未定，需要同一批病人的兩種樹。
- 意外 6（小樹要分支、大樹要深）：和意外 3 同源，沒有單獨處理。
- 意外 2（TCGA ≈ 最分支端點）：數字確認，因果（重建偏好 vs 腫瘤本來就分支）單樣本分不開。

## 大膽但沒做的點子
- diplosim 多區域模擬（多個 sample，各區 Dirichlet 比例）加 CONIPHER 式「出現模式」重建，直接模擬 TRACERx 的觀測。
- 用 longphase-s `somatic_haplotag` 對 6 株做讀數層級 HP1-1 標記，直接量每個位點的真分子比例，當 diplosim 的校準目標。
- 依序列脈絡（homopolymer）決定每個位點的 ref 讀錯率，讓 diplosim 位點漏讀不是隨機 30%。

## 方向分布（不帶 context 的 subagent 依機制分群）
合計約 25 項：有改模擬或觀測的 17 個（採用 6 個），另有 8 個試探（不含 PROTOCOL 追加 4 的重算與 6 份驗證）。
1. 樹的觀測模型：9 個（嘗試 1、2、3、4、5、6、9、11、12），採用 2 個（1、11，都被驗證下修）。
2. 樹生成器：3 個（7 遞迴樹、8 `--chain-prob`、10 `--clone-alpha`），0 個採用。
3. bulk 讀數層級 HP 雜訊：3 個（B1 HG008 校準、B2 位點漏讀、B6 HP 錯標），採用 2 個（B2、B6；f 被驗證改成 0.2）。
4. bulk 深度與讀長：2 個嘗試＋1 個試探（B3 NB 深度、B5 gamma 讀長、讀長尾巴），都採用（k 由 40 改 100、shape 定在 2）。
5. 真實資料量測與診斷：6 個（區域數、kataegis／cis、homopolymer、HP1／HP1-1 共現、B7 CN 先後、hVAF 帶），不改參數；HP1／HP1-1 改掉了「漏讀」的解讀，B7 的缺口撤回。
6. 評估與表示：2 個（CCF 分布試探、偵測窗升格），升格被 verify_6 撤回，主分數 S3 沒改。

外圈 4 次：外圈 1（14:28）深入＋換表示（beta-splitting → `--chain-prob`）；外圈 2（15:18）換表示；外圈 3（17:03）換方向；外圈 4（17:20）沒有可做候選 → 提早收尾。沒有選過「相鄰問題」。

## 探索指標
- 新機制試探數：約 12 個（chain-prob、位點漏讀、深度 NB、讀長 gamma、HP 錯標、出現模式觀測、偵測窗、突變樹、homopolymer、共現一致性檢驗、hVAF 帶、CN 狀態）；最長間隔約 1 小時（16:46 前因 session 重啟中斷約 1 小時）。
- 升級：5（嘗試 1、11、B2、B3、B6）；其中 2 個後經驗證下修（嘗試 11、偵測窗撤回）。
- 被試探結果擋掉的候選 vs 被預估擋掉的：外圈候選 9 個中 7 個做了試探、2 個因重複既有嘗試去掉。
- 意外 12 條；改變方向的：意外 1（樹的差距在觀測不在生成器）、8（漏讀是位點層級）、11（使用者提醒：ref 是真分子）。

## 這次新增的產物與回溯
- main_work（branch `autoexp/20261210`）：`autoexp/20261210/`（README、PROTOCOL、LOG、SURPRISES、STATUS、REVIEW、`trees/`、`bulk/`、`tree_eval/`、`bulk_eval/`、`hc_check/`、`verify_1`–`6/REPORT.md`）；`lab_report/sim_vs_real/2026-12-10_autoexp_multi_cancer_realism/`；`lab_report/INDEX.md` 一列；`research/findings.md` Q4 一段。git 追蹤 59 個檔案。
- 資料（不在 git）：`/bip8_disk/boyu114/autoexp_20261210_data/`（2.6 GB：real 1.3 GB、sim 356 MB、simbulk 438 MB、simbulk2 478 MB、bin 38 MB）。
- **請自行刪除的中間檔**（刪除被權限擋下）：`/bip8_disk/boyu114/autoexp_20261210_data/real/bulk/work/`（627 MB）、`real/bulk/cn_extract/`、`real/trees/work/`、`real/bulk_tail/`、`simbulk/`、`hc_check/*/sim`；main_work 內 `autoexp/20261210/verify_*/work/`、`jobs/`、`*/__pycache__/`（都已 gitignore）。
- diplosim：branch `realism-20261210`（5 個 commit）。
- 回溯：`git checkout main` 後刪掉上面列出的資料夾；diplosim `git checkout site-overdispersion`。

## 這次的規則
- 派上用場的：獨立驗證（6 次都改了結論）；假設卡的放棄條件（嘗試 2、3、5、6、7、8、10、12 都照放棄條件停）；外圈的「主 agent 只能排序、重複的才能去掉」；逐株留一／保留集；「時間一律用 date」（但我仍多次先寫時間再查，LOG 有 30 多個 fix time commit）。
- 沒用到的：PROTOCOL 的 LODO（生成器沒改，等同基線）；「每 3 小時至少一個新機制」（實際遠超過）。
- 缺少的：
  - 「模擬端要和真實端一樣逐單位」應寫成 PROTOCOL 檢查清單（verify_3 才抓到）。
  - 「平凡模型對照」應列入每個採用前的檢查（verify_2、verify_6 都靠它推翻結論）。
  - 觀測模型的亂數要含 seed（verify_2）。
  - 計算一律存成腳本再跑（B7 inline 沒留）。
  - 使用者中途提醒的處理流程（16:45 的 HP1／HP1-1）：先記 LOG、再設計檢驗，這次是臨場處理。

## 使用者回饋（2026-12-10 收尾後）
- **參數太多、過度設計**：每模擬一種雜訊就加一個旗標，使用者要自己知道每個值。待改（使用者說「等等改」，尚未動手）：
  1. 對外只開一個 `--noise-profile ont`（內部套用這輪校準值：ref 讀數位點比例 0.2、每讀 0.05、hp-rho 0.01、depth NB k 100、mistag 0.002、gamma 讀長 shape 2），仍預設關閉；進階使用者可個別覆蓋。
  2. `--chain-prob` 不合併（試過都較差）；`--hp-mistag` 只放進組合、不單獨開放。
  3. 下一輪 autoexp 試「從真實資料直接學」：`--noise-from <真實逐位點表>`，模擬位點從真實位點抽雜訊特徵（深度起伏、攜帶 HP 上 ref 比例、錯標），不用參數化模型；同時測 HG008 學到的能不能轉到其他株。
- 第一點（合併 diplosim 的新選項）因此暫緩，改完上面再決定。
- **下一輪資料（使用者 2026-12-10）**：加入本機 COLO829（黑色素瘤，`/big8_disk/sindian111/COLO829/`、`/big8_disk/boyu114/benchmark_data/COLO829/`、`colo829_t2t_sohn2026/`），讓 bulk 雜訊特徵多一個癌種。POG 病人世代、PacBio 資料、其他新資料都不用。
- **下一輪必做（使用者 2026-12-10）**：逐項測每個模擬特徵對建樹的影響。haploclone 只跑不改；每次只開／關一項（攜帶 HP ref 讀數、深度 NB、hp-rho、hp-mistag、gamma 讀長、cis／kataegis 聚集），看群數、主幹是否被切開、樹形與群間關係（共現類的特徵要開 `--pair-pool`）。結果用來決定 `--noise-profile` 要保留哪幾項；沒影響的就不放。
- **使用者決定（2026-12-10）**：
  1. AML 兩種樹**都比**：Morita（突變樹）與 Miles（clone 樹）都留在評估裡，分開報告，不只挑一種對上。
  2. 下一輪**試**把樹的 S3（最近 CCF 間距）換成「依觀測 N 分層的 subclone CCF 分布」（寫進新一輪 PROTOCOL，並和舊 S3 並列）。
  3. **下載** CASTLE `castle_benchmarks.tar.gz`（Zenodo 21611881，6.7 GB）到 `/big8_disk/boyu114/benchmark_data/CASTLE/`，下一輪用 Wakhan 逐株 CN 段取代平衡區代理。
  4. diplosim 改完 `--noise-profile` 再決定合併；main_work 先 push。
