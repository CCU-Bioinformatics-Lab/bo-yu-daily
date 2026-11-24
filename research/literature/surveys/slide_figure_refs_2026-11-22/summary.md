# 投影片示意圖參考：腫瘤演化論文怎麼畫（2026-11-22）

使用者：「整張報告太死板都是文字，參考那些癌腫論文他們是怎麼畫示意圖表達的，還有 90% 都是圖片表達，10% 文字」。
3 個 subagent 平行查：A（`A_vaf_to_tree.md`）、B（`B_hp_sim_regions.md`）、C（`C_tree_isa_summary.md`）。subagent 報告不算證據。

主 agent 親自看過的圖（subagent 下載到 session scratchpad `img2/`，未存進 repo）：
- Frankell 2023 Nature Extended Data Fig. 4（doi 10.1038/s41586-023-05783-5）：a–d 四個灰色標題框（樹形→事件放上樹→混合 bulk 樣本→定序），c 用圓餅表示 clone 比例、「+ 正常細胞」再一個圓餅；d 是 plate 圖加 Poisson／Binomial 公式框；e 是各方法 boxplot。字只在標題列與少數標籤。
- ClairS（Nat Methods 2026）Fig. 2b（doi 10.1038/s41592-026-03152-4）：腫瘤細胞圖 → 灰色 read 線上紅（somatic）、藍（germline）、金（artifact）圓點 → 右側 Haplotype 1／unknown／Haplotype 2 三個色塊框，紅點只出現在 Haplotype 1 的 read 上；底部一列圖例。
- HATCHet（Nat Commun 2020）Fig. 6a（doi 10.1038/s41467-020-17967-y）：灰色 read 堆疊、突變位置一條紅色直條 → VAF 分布曲線；下方用一對藍色橫條（兩份 allele）加紅色小格表示 SNV 在哪一份，一格一格列出可能的 VAF。

共通畫法（三份報告歸納）：每個 clone 固定一色；每個突變一種形狀或星號；read 畫成灰線、突變是彩點；步驟用 a–d 灰色標題框；比例用圓餅或橫條長度；ISA 違反用三欄對照；文字只留短標籤。
