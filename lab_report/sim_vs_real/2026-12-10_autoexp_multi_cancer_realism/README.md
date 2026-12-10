# diplosim 跨癌種逼真度：演化樹與 long read bulk（autoexp 20261210）

**問題（使用者 2026-12-10）：** diplosim 的演化樹與 bulk 定序資料要更接近真實腫瘤，跨癌種、不過擬合單一資料集（例如 TRACERx）；haploclone 只跑小資料，不改重建程式。

**真值來源：** 樹的比較資料都是重建出來的樹（TRACERx 多區域、TCGA／PCAWG 單樣本、Morita／Miles 單細胞 panel），不是真值，只當比較對象。bulk 用 6 株 ONT 細胞株（HG008、HCC1395、HCC1937、HCC1954、H1437、H2009）的真值 SNV（orthogonal-tools benchmark）在腫瘤 CRAM 上的 HP 讀數。

**全部紀錄：** `autoexp/20261210/`（README、PROTOCOL、LOG、SURPRISES、REVIEW、verify_1–6）。

## 結論

### 演化樹
1. **差距大多來自「各資料怎麼看到樹」，不是 diplosim 的生成器。** 每個真實腫瘤配一棵模擬樹（同 clone 數與主幹比例），先套該資料的觀測模型再比樹形、深度、CCF 間距、SNV 份額。調參集平均距離 0.218 → 約 0.14。
   - TRACERx：多區域分得開 CCF 很接近的 clone，只該併 SNV < 5 的群（Frankell 2023），0.247 → 0.089；大樹深度對上。小樹（多半只取 2 區）仍較星狀，「出現模式」觀測模型可解釋一部分（探索，CI 勉強）。
   - Morita：需要較直線的觀測（約 0.31 → 0.19）；「一個 driver 一個節點」的突變樹定義是候選，但平凡的「加直線性」一樣好，機制未定。
2. **生成器替代方案都較差**：隨機遞迴樹、`--chain-prob`、clone 比例 α 0.5／2。CONIPHER 的 α＝1 二元樹最好。
3. **單樣本 bulk 的 subclone CCF 落在約 0.2–0.64**（PCAWG），模擬是 0.07–0.79；TRACERx 單一區域有 54% subclone > 0.6。截到這個範圍就能把分布距離減半，但平凡的均勻分布一樣好 → 範圍確定、機制未定。
4. TCGA 19 癌種（保留集）多數距離 ≤ 0.2，攝護腺、胰臟最差；只用 clone 數就能排出癌種間 CCF 間距的順序，所以這輪**不能**說「不需要癌種專屬參數」。

### bulk（long read）
1. **攜帶 HP 上的 ref 讀數**：hVAF 0.7–0.9 的位點是真的未突變分子（longphase-s 的 HP1，不是 HP1-1；相鄰 SNV 共現一致）；hVAF ≥ 0.9 分不出是讀錯還是少量真分子，ref 量隨 homopolymer 長度上升（≥ 4 時 2–3 倍）。
2. HG008 校準的均勻漏讀不能轉到其他株。**跨 5 株共用的建議組合**（全都 opt-in）：`--hp-ref-leak 0.05 --hp-leak-site-frac 0.2 --hp-rho 0.01 --depth-nb-k 100 --hp-mistag 0.002`；主幹 hVAF（hVAF > 0.8）保留株 KS 0.219 → 約 0.06–0.09（逐株留一每折都改善）。HG008 是離群株（ref 最多、HP 錯標 0.95%）。
3. germline ρ 6 株都在 0.010–0.015；深度離散（校正區段後）k ≈ 85–135；共現衰減是 gamma 讀長分布（60 kb 尾巴定出 H2009 型 shape 約 2、平均 20 kb，HCC1395 型 shape 5、8.4 kb；固定讀長在超過平均讀長後算成 0）；1 kb 內同 HP 聚集 5 株都有，遠距聚集來自 kataegis 類群集與 LOH 區段。
4. 拷貝數 2 的區段，突變在複製前的比例：HCC1395 0.474＝diplosim（約 0.48）；HG008 0.667 但 CI 碰到模擬值 → 沒看到 CNA 先後模型的缺口。

### 給重建軟體（只記錄，沒有改）
- 逼真雜訊下 haploclone 預設預先分群 8–10／10 棵把主幹切開；`--precluster-gate`＋ρ 0.02 只救回 0–6／10。攜帶 HP 上的 ref 有一部分是位點層級（讀錯、homopolymer），一部分是真分子 → 分群要「位點層級的 ref 成分」或用 longphase-s 的 HP1-1 讀數標記區分，不是加大 ρ。
- 多區域重建的樹形受取樣區域數強烈影響；用 TRACERx 當參考要依區域數分層。

## diplosim 新旗標（branch `realism-20261210`，預設輸出逐位元不變，cargo test 全過）
`--chain-prob`、`--hp-leak-site-frac`、`--depth-nb-k`、`--read-length-shape`、`--hp-mistag`。

## 限制
- 本機沒有細胞株的 CN 段，平衡區用附近深度比與 het 比例代替，驗證顯示代理很弱（HCC1954 選到的是像 2+2 的區段）。
- 樹的比較對象都是重建樹；Morita、Miles 的節點定義和 bulk 不同；小樹層樣本 18–30 個。
- 6 次獨立驗證都修正了結論（數字以 REVIEW 為準）。
