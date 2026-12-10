# 現況（17:23，已提早收尾；總結見 REVIEW.md）

**目標**：diplosim 的演化樹與 bulk 定序資料跨癌種接近真實；haploclone 只跑不改。

**演化樹**：調參集平均距離 0.218 → 約 0.14，全部來自各資料集的觀測模型（TRACERx 0.247 → 0.089；Morita 約 0.31 → 0.19）。生成器的替代方案都較差，CONIPHER 二元樹不用改。單樣本 bulk 的 subclone CCF 落在約 0.2–0.64（機制未定）。

**bulk**：6 株 ONT 細胞株。HG008 校準不能轉移；跨株共用的 opt-in 組合 `--hp-ref-leak 0.05 --hp-leak-site-frac 0.2 --hp-rho 0.01 --depth-nb-k 100 --hp-mistag 0.002`＋gamma 讀長（shape 約 2），保留株主幹 hVAF KS 0.219 → 約 0.06。攜帶 HP 上 hVAF 0.7–0.9 的 ref 是真的未突變分子（HP1）。

**給重建軟體**：逼真雜訊下 haploclone 把主幹切開，閘門＋ρ 救不回；建議位點層級 ref 成分、用 HP1-1 標記分開讀錯與真分子（REVIEW 專節 6 條）。

**等你決定**：合併 diplosim `realism-20261210`（5 個旗標）；是否下載 CASTLE CN 段（6.7 GB）；AML 用突變樹還是 clone 樹；下一輪是否換掉 S3 指標。刪不掉的中間檔清單在 REVIEW。
