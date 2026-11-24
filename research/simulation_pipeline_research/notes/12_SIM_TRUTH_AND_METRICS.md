# 12 建樹論文的模擬器輸出哪些真值、哪些真值被指標用到（2026-11-20）

問題（使用者 2026-11-20）：重建演化樹的論文，用模擬器生出哪些資訊來驗證自己的樹？

做法：5 個 subagent 分組查論文全文與程式。分組：A bulk（13 個方法）、B 單細胞 SNV（13 個）、C CN／SNV＋CN（14 個）、D 多模態與 long read（11 個來源）、E 跨方法 benchmark（10 項）。逐組報告在 [`12_sim_truth_survey/`](12_sim_truth_survey/)，每個 claim 都標了來源。本檔只放跨組結論。

主 agent 抽查的行號，都和報告一致：
- SMC-Het `SMCScoring.py:978-1036`
- Canopy2 `simulate_data.R:255-268`
- TRACERx `evolution.py:165-175`
- pearsim `simulator.py:262-279`
- SCIΦ `createSingleCellSeqTree.cpp:500-514`
- clonesim `phylogeny.cpp:596-606`
- COMPASS `generate_synthetic_data.py:84-90`

其餘行號是 subagent 回報，沒有逐一重抓。PhylEx `main.cpp` 沒有本機副本，未核。程式行號大多以 2026-11-20 的 HEAD 為準，不一定等於論文發表時的版本。

標記：〔論文〕〔程式〕〔推論〕。

## 1. 結論

1. **模擬器輸出很多真值，評估幾乎只用三項。** 三項是：樹（parent／edges）、突變→clone、clone 比例（CCF／φ）。CN、phase、loss、細胞層級資訊常常也寫出來，但多半只當方法的輸入，或根本沒被使用。〔程式＋論文，A–E〕
2. **指標分四類：**
   - 分群一致性：V-measure、ARI。
   - pair 層祖先關係：AD F-score、SMC-Het 的 CCM／ADM、Pairtree JSD、SPhyR 的 recall。
   - 樹距離：RF、MLTED、MLTD、quartet。
   - 比例或 CN 誤差。
   〔論文〕
3. **很少論文報「整棵樹完全正確」的比例。**
   - CITUP 的評估程式有 `correct_tree`，但論文有沒有報，沒核對（只讀了摘要）。
   - SCITE、SiFit、PhISCS、SPhyR 的指標可以推出「完全正確」的條件，但論文只報平均。
   - Canopy2 另外報「Z 完全正確」的次數。
   〔程式＋論文，A、B、D〕
4. **報「clone 數對不對」的方法少。** bulk 組只有 PhyloWGS、PICTograph、TUSV-ext、DeCiFer。PhyClone、Pairtree、Orchard、CONIPHER 都沒報。〔論文，A〕
5. **沒有一篇用「SNV 在哪條 HP／haplotype」的真值評估樹。** 有 haplotype 真值的模擬器有：
   - LICHeE：生成程式沒公開。
   - pearsim：`ssm_phases`。
   - SISTEM、MEDICC2、CNETML：全基因組一致的兩套 homolog。
   - clonesim（Pharming）：segment 內 (x,y)；兩條都存在時，每個 SNV 以 50% 選一條，和 diplosim 相同。
   - COMPASS：位點內的 ref／alt allele。
   - HeteroGenesis：VCF PH 欄。
   - SMC-Het：依 phase 分 read pool。
   - CellCoal：`true_hap`。
   用到 haplotype 真值的指標只有 Pharming 的 CNA tree recall 和 CNETML 的祖先狀態，兩者評的都是 CN 的 haplotype。〔程式＋論文，A、C、E〕
6. **CONIPHER 用的 TRACERx 生成器把突變固定放在 allele A，** 不是 50% 隨機。diplosim 的 HP 指派是另外加的。〔程式：`evolution.py:165-175`〕
7. **三篇 long-read 實證論文（B04、B10、B01）都沒有模擬的已知樹。** 它們的驗證方式是看 long read 能排先後的 SNV pair 和 bulk 分群是否一致。〔論文，D〕
8. **「模擬資料像不像真實資料」幾乎沒人檢查，也沒人定義「差多少算像」。**
   - SMC-Het 2020 比的是模擬值和設計值。它另外拿 1 個真實腫瘤（PD4120）並排跑，看下游結論是否一致。
   - HeteroGenesis 只比 coverage。
   - 其他多數做法是從真實資料取參數或樹形（Miura、SCITE）。
   〔論文，E〕

## 2. 能支持什麼、不能支持什麼

- **能支持：** 在本次查過的約 60 個方法和 benchmark 中，沒找到用 SNV-HP 真值評估樹的論文。查的範圍是論文主文、部分補充資料、公開程式。〔推論〕
- **不能支持：** 「沒人做過」。很多補充資料沒讀（見各組報告的「未完成」），long-read 方法只搜了一輪。新穎性判斷要照 P7 逐一列出比過的方法。
- **和本週第 1 項（模擬器怎麼驗證）的關係：** 前人幾乎沒有「模擬 vs 真實」的科學比較方案可以直接借用。SMC-Het 的「真實腫瘤並排跑、看下游結論是否一致」是唯一接近的先例。這只是候選方案的素材，不是選擇。〔推論〕
- **和第 2 項（基本驗證）的關係：** 先看 clone 數、再看整棵樹的做法，在文獻中少見。報告時要寫清楚指標的精確定義，不要和 pair 層分數混用（P6）。〔推論〕

## 3. 待補

- **沒讀的補充資料：** SCITE、OncoNEM、SiFit、CONIPHER（Supplementary Methods 4）、Pairtree SI、Canopy、PICTograph、COMPASS、CONET、SCICoNE、MEDALT、TUSV-int。
- **沒取得全文：** SIEVE、BnpC。
- **只讀摘要：** CITUP。
- **還沒查模擬設計：** OncoPhase、Demeulemeester 2022、TreeHarmonizer。
- **使用者提到的「Salehi」單細胞 benchmark 沒有定位到。**
- **repo 文獻錯誤（未修）：**
  - SPhyR 年份應為 2018（doi 10.1093/bioinformatics/bty589），`methods_survey/fulltext.md` B 節沒列 DOI。
  - 有一個 DOI→PMC 的轉換連到不相關的論文。
  詳見 [B 組報告](12_sim_truth_survey/B_sc_snv.md)。
