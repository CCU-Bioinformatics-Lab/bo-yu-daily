（子代理 B1 報告的摘要，由主代理整理；原文只在對話裡，未存檔）
- branch `sv-20261211c` commit `2de33af`（從 main 0260625）；binary `/bip8_disk/boyu114/autoexp_20261211c_data/bin/diplosim_sv`。
- `--n-sv N`（設計檔 `sv CLONE N`），預設關；12 組旗標×seed 逐位元相同；cargo test 36 過（新增 4）。
- SV＝點標記（BND），借最近 SNV 位置的拷貝數歷史，隨後代遺傳、被增加複製、被流失移除；讀數模型同 SNV（含 --hp-rho）。
- 輸出：`<name>_sv.tsv`（含 HP1/HP2 ref/alt）、`<name>_sv_pairs.tsv`（--read-length > 0 時 SV–SNV 同讀數 N11/N10/N01/N00）、`truth/sv.tsv`、`truth/sv_genotypes.tsv`。
- 檢查（3 clone、50 SV、40×、純度 0.7）：SV 的 VAF 落在同 clone SNV 群上（主幹 0.356 vs 0.355；CCF 0.17 clone 0.070 vs 0.061）；--read-length 20000 時 50 個 SV 中 18 個有 SNV 夥伴。
- 限制：SV 偵測當完美；拷貝數用最近 SNV 近似；不參與 --cn-contiguous／--cis-cluster；SV–SNV 配對只用逐位置獨立模型；約 9% SV 在 CN 情境下多重性不是整數。
- 暫存：`/bip8_disk/boyu114/autoexp_20261211c_data/b1/`。
