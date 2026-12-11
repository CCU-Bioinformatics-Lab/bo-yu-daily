# 現況（autoexp 20261211c，已收尾 2026-12-12 08:00）
- long read 勝過加深的特徵：同讀數 SNV 配對（群已知時樹形全對約翻倍 26 → 48／80；300× 不加配對沒用）。但它主要修正 haploclone 偏好直鏈的預設，在直鏈／分岔各半的設計上和「盡量分岔」規則打平。
- 讀長比深度更能增加配對：固定 40× 時 80 kb 遠勝 20 kb；37 kb（約 HG008）40× ≈ 20 kb 100×。
- CCF 相同的兄弟 clone：1000× 也分不開；配對在 100× 偵測得到（但不能指派 SNV）。
- 負面：拷貝數準確度、甲基化、SV、配對用在分群。瓶頸是分群的資訊極限。
- 細節：`REVIEW.md`、`lab_report/haploclone_reconstruction/2026-12-12_longread_features_vs_depth/README.md`。需要你決定的事列在 REVIEW「需要使用者決定的事」（含 23 G 中間檔待刪）。
