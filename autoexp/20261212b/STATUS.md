# 現況（2026-12-13 04:18，已收尾）

- 1+1 失敗的樹：分群錯與排樹錯各半（給正確分群 25 → 38／50）；分群錯是逐 SNV 指派的資訊極限；真實密度下約三分之一樹形原理上分不出。
- 真實密度（20 kb、每 Mb 5 個 SNV）3 clone：從頭重做的推論保留組 94 vs haploclone 85／150（p 0.049，脆弱）。
- 高密度（100 kb、每 Mb 25 個）：配對參與 SNV 指派＋拆群（M4／M9）勝 haploclone；混合 3／4／5 clone 群數對 47 → 66／120。已移植進 haploclone branch（預設關，待你決定合併）。
- 5 clone：VAF 上限 3／50；需要很密的配對（每 Mb 100 個時 16／50）。
- 細節：`REVIEW.md`、`lab_report/haploclone_reconstruction/2026-12-12g_1plus1_failures/README.md`。需要你決定的 8 件事在 REVIEW。中間檔 21 G 待刪。
