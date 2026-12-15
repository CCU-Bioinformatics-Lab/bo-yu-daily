（子代理原文摘要，外圈 1 其他領域，2026-12-15；主代理只截錄，未改寫結論）

1. **CliqueSNV**（Knyazev et al., NAR 2021, 49(17):e102；https://pubmed.ncbi.nlm.nih.gov/34214168/；https://github.com/vtsyvina/CliqueSNV）：用同 read 的 2×2 共現檢定把 SNV 對分成 linked／forbidden／unclassified，linked 邊的 clique = 單倍型，EM 估頻率；靠連結而不是頻率分開低於雜訊的單倍型。對應：linked＝同 clone、nested（10 有、01 無）＝父子、forbidden＝兄弟。配對只有 ~10%，圖稀疏，只能拿來播種或切分 VAF 群。試探：在合併的父子群內，看 nested 邊能否切出和真值相符的兩群。
2. **EM test for mixture order**（Chen, Li & Fu, JASA 2012, 107:1096–1105, doi:10.1080/01621459.2012.695668；多變量 arXiv 1902.02920）：K vs K+1 的 LR 零分布不規則（多的成分可疊在舊成分上），bootstrap 零分布被撐大；EM test 固定每個成分的候選分裂、加懲罰讓權重遠離 0、跑幾步 EM，統計量有可算的零分布（χ² 混合），檢定力通常較好。對應：逐群檢定 K vs K+1，把配對似然加進每個 SNV。注意：VAF 的資訊再加權也不會變多，增益只能來自配對項。
- 次選：Shental et al. 2003（NIPS），EM 加 same/different 限制，無 nested。
