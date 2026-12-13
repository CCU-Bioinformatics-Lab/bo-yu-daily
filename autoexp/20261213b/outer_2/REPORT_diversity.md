（子代理原文，外圈 2 多樣性分群，只讀 LOG.md）

方法類嘗試共 13 個，分成 4 群。最大一群是第 1 群，9/13 ≈ 69%。只算真正的方法（不算 S1、X1、R1）第 1 群佔 6/8 = 75%。
1. 同一條 read 連起多個變異（SNV–SNV 配對，或 SV–SNV 連結）：S1、X1、R1、R2、scratch、SC2、SC3、SC4、B2。內部再分：SV 連結（S1）、讀長與成簇 SNV 的資料量（R1、X1）、配對似然進方法（R2 進預先分群；scratch／SC2／SC3／SC4 列舉樹形＋配對多項似然＋ICM；B2 把 SC4 用在 HG008）。
2. 甲基化：M1（每群平均甲基化的子樹混合當排樹約束；單一樣本無法辨識）。
3. 只用 VAF 的群數檢定：C1（參數 bootstrap LR，K vs K+1；後併進 SC3）。
4. 雜訊與模擬真實度校準：C3、B1。
診斷／驗證類（11 項）：base_noise、ablate、ident、idp、verify_m1、verify_ident、verify_idp、verify_sc4、SC1（保留組判定）、hold2（SC4 最後判定）、D1；R1、X1 本質上也是描述性。
總結：方法多樣性低，13 個裡 9 個屬於「同讀數連結」。
