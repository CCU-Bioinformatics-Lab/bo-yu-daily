# 現況（15:37）

**目標**：diplosim 的演化樹與 bulk 定序資料跨癌種接近真實；haploclone 只跑不改。

**演化樹（主線）**：調參集平均距離 0.218 → 約 0.14（越小越好）
- TRACERx（肺、多區域）0.247 → 0.089：觀測模型改成只併 SNV < 5 的群。大樹深度對上；小樹仍偏差（2 區取樣可解釋約一半）。
- Morita（AML 單細胞）約 0.31 → 0.19：需要較直線的觀測，突變樹定義是候選解釋。
- 生成器（CONIPHER 二元樹、clone 比例 α＝1）不用改：試過的替代都較差。TCGA 19 癌種（保留集）多數距離 ≤ 0.2，攝護腺、胰臟最差。
- 未解：單樣本 bulk 幾乎看不到 CCF > 0.6 的 subclone（TRACERx 單一區域有 54%），像是觀測造成，但還沒找到過門檻的模型。

**bulk（第二線）**：6 株 long read（胰、乳 ×3、肺 ×2）
- 建議組合（全都 opt-in）：`--hp-ref-leak 0.05 --hp-leak-site-frac 0.25 --hp-rho 0.01 --depth-nb-k 100 --hp-mistag 0.002`，再依資料設 `--read-length`（8.5–30 kb）、`--read-length-shape`、`--cis-cluster-frac`。
- 主幹 hVAF（保留株）KS 0.219 → 0.090；深度離散、alt 在攜帶 HP 的比例、共現衰減都對上。HG008 漏讀最重，是離群株。
- 漏讀的部分原因：ONT 在 homopolymer 旁讀錯（≥ 4 個時 2–3 倍）。

**給重建軟體**：逼真雜訊下 haploclone 預設預先分群 8–10／10 棵把主幹切開；閘門＋ρ 救不回（漏讀集中在少數位點時 ρ 吸收不了）→ 需要位點層級漏讀成分或依 homopolymer 降權。

**diplosim 新選項**（branch `realism-20261210`，預設輸出不變）：`--chain-prob`、`--hp-leak-site-frac`、`--depth-nb-k`、`--read-length-shape`、`--hp-mistag`。

**下一步**：外圈 3（約 17:30）；整理 REVIEW、lab_report、findings。
