（子代理原文，2026-12-12，找有兄弟 subclone 的 long read 甲基化資料）

沒找到現成三樣都齊的人類腫瘤資料（long read 5mC＋獨立的兄弟樹＋兄弟各 ≥10%）。最接近的兩個都能用本機已有的資料。

1. HCC1395：本機 CASTLE ONT＋SEQC2 已發表的樹（最佳）
   - 樹：Fang et al., Nat Biotechnol 2021（doi 10.1038/s41587-021-00993-6），PhyloWGS（深度 short read WGS，superFreq／subHMM 交叉確認），S1 主幹，分成 S2 與 S8 兩大支系；S2 約 60% CCF；<10% 的 S3、S6 圖上沒畫；VAF 峰約 0.15、0.08。
   - 獨立檢查：10x scCNV，1,270 個腫瘤細胞（另 638 個正常細胞株細胞），依 CNV 分群。
   - 開放取用；SRA 可能是 SRP162370（未確認）。只需要各 subclone 的 SNV／CNV 表與 VCF。
   - 甲基化：本機 CASTLE CRAM 已有 5mC 標記。
   - 風險：本機 ONT 是不同代數的培養，clone 比例可能漂移；先確認 S2／S8 標記 SNV 在本機 ONT 的 VAF 符合預期。
2. 小鼠 B2905 黑色素瘤 23 株單細胞衍生 subline（bioRxiv 2025.08.28.672865；PMC12424993）
   - ONT R10.4，每株約 70 Gbp（約 25x）；SRA PRJNA1307171（未比對 BAM），變異在 Zenodo 10.5281/zenodo.16883901，開放。
   - 作者用 modbam2bed，BAM 大概有 MM/ML（未確認）。
   - 樹：ScisTree，10,862 SNV，四大 clade；論文報告支系專屬的甲基化變化。真兄弟、真值乾淨。
   - 限制：小鼠細胞株、不是病人 bulk；要自己混兩個兄弟 clade 的 read 做 bulk。只下 4–6 株（約 0.3 TB）。
3. COLO829：本機 ONT＋10x scCNV（Velazquez-Villarreal 2020 Commun Biol；10x "COLO829 G1 sorted 1475 cells"，CC BY 4.0）
   - 四個 CN 群 A–D：653／117／43／560／1,373；A 約 48%、D 約 41% 可能是大兄弟。
   - 限制：只有分群沒有樹，標記只有 CN；同樣有代數漂移風險。

不可用：HCC1937、HCC1954、H1437、H2009（沒找到單細胞／subline／樹）；長讀 POG（189 例，每例一個 bulk）；ONT AML 診斷／復發（3 人，變化少）；犬骨肉瘤多區域 ONT（只有海報）；單細胞甲基化樹（bisulfite）。Nature578 沒查。
建議順序：先 HCC1395（不用下載）；S2／S8 標記不成立就用 B2905 subline 做受控的兄弟測試。
來源：PMC8532138；PMC12424993；PMC7316972；10x COLO829 dataset 頁；PMC11605692；s42003-023-04756-8
