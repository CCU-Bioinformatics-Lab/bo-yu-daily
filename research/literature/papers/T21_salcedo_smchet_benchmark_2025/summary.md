# T21 Salcedo, Tarabichi et al. 2025 Nat Biotechnol：SMC-Het 單樣本 subclonal reconstruction 群眾 benchmark

**結論：** 這篇最接近「重建方法偏差」問題。模擬真值下，多數演算法在樹較深、subclone 較多時**低估** subclone 數；也**高估** subclonal SNV 的 CP。兩者都把結果推向「clone 少、看起來更 clonal」。作者沒有直接報告「低估 clone 數 ↔ 高估 clonal fraction」的聯動。〔論文全文〕

- 真值來源：模擬（BAMSurgeon，51 個腫瘤設計，25 個仿 PCAWG）；讀長：Illumina short read；輸入：MuTect SNV＋Battenberg CNA；生成程式公開（BAMSurgeon）。
- 段落位置：fulltext.md 以空行分段，從 0 起算。

## 和問題相關的內容

1. **低估 subclone 數，且隨真值 subclone 數變大更嚴重。** 第 77 段：「More algorithms underpredicted the number of subclones as the tree depth and the true subclone number increased (Fig. 3d; Btree depth = −1.18, P = 1.60 × 10−41 …), suggesting there was a limit to how many subclones could be distinguished at a given NRPCC. The number of subclones predicted increased with NRPCC for a given tumor for most algorithms」。
2. **WGD 時更容易低估 subclone 數。** 第 78 段：「algorithms were more likely to underestimate the number of subclones if there was a WGD」。同段：clonal fraction（CF）高、PGA 高時，purity 低估誤差變小。
3. **高估 subclonal SNV 的 CP。** 第 86 段：「Almost all algorithms were more likely to overestimate the CP of subclonal SNVs (Fig. 4d,e) because of reduced power at lower tumor read depths」；subclone CP 越低、NRPCC 越低，偏差越大。
4. **neutral tail 在高深度時增加 subclone 數。** 第 89 段：「Their impact was observed at higher sequencing depths (>64×) where they tended to increase subclone number estimates (sc1B; β = 0.42, P = 3.52 ×10−3」。Extended Data Fig. 9d（第 186 段）畫「Proportion of SNVs predicted to be clonal … against the true proportion of SNVs in the neutral tail」，正文沒有給數值。
5. **clonal 節點最可靠。** 第 62 段：「single-sample phylogenetic reconstruction was most reliable for variants with higher expected alternate read counts (that is, clonal variants) and their direct descendants」。演算法也各有 merge／split 節點的傾向（Supplementary Fig. 2d）。
6. CF 的定義（第 170 段）：「CF is clonal fraction (proportion of mutations in the clonal node)」。

## 能支持什麼

- 方法層面：低 NRPCC 時，subclone 會被少算，subclonal SNV 的 CP 會被高估。高 CP 的 subclone 被高估後更接近 1，可能被併進 clonal 節點；這會同時造成「clone 少」與「clonal 比例高」。〔推論，作者沒有直接量這個聯動〕
- 反方向：高深度加 neutral tail 會多出假 subclone（第 89 段）。所以深度可以讓兩個方向的偏差都出現。

## 不能支持什麼

- 沒有報告每個模擬腫瘤的「預測 CF vs 預測 subclone 數」相關。
- 模擬是 short read、BAMSurgeon；不代表 long read 或 haploclone 的行為。
