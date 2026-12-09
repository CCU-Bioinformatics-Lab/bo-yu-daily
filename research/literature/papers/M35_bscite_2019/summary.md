# M35 B-SCITE（Malikić, Jahn, Kuipers, Sahinalp, Beerenwinkel；Nat Commun 2019）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。Supplementary（模擬細節、Supp. Fig. 1–29）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：模擬（沿用 ddClone 的模擬法）＋真實資料只和專家手工樹比（不是真值）。讀長：無關（bulk 輸入讀數、單細胞輸入 0／1／NA 矩陣）。輸入：bulk 每個 SNV 的 variant／total 讀數＋單細胞突變矩陣。單樣本：可以，真實資料 ALL 兩例都是 1 份 bulk＋100 多顆細胞。程式：公開（`smalikic/B-SCITE`）。〔論文〕[L.18、L.46–49]
- 方法：在 SCITE 的 MCMC 上，把樹的分數改成「bulk 分數＋單細胞分數」，找最大似然的突變樹，再壓成 clone 樹。號稱第一個 bulk＋單細胞聯合建樹方法。〔論文〕[L.6、L.91–93]

## 方法〔論文〕

- 互補性：bulk VAF 擅長排上下順序（依 VAF 遞減），不擅長判分支；單細胞擅長判分支，在直線段上順序常排錯。[L.14]
- bulk 分數：只收 1+1 區的 heterozygous SNV [L.77]；variant read ~ Binomial(t, y/2)，高深度時用高斯近似；y 受樹限制（y＝自己和後代 clone 比例和）。[L.81–84]
- 單細胞分數：SCITE 的錯誤模型（偽陽、偽陰、缺失），把細胞掛點積分掉，並把每顆細胞當單細胞／doublet 混合。[L.86–89]
- 搜尋：MCMC 在（樹, 錯誤率 θ）上走，三種樹的移動（剪接、交換子樹、交換標籤）。[L.93]
- 壓成 clone 樹：在每段沒有分岔的直線鏈上，用 1D 高斯混合（標準差由二項近似固定）分群，AIC 選群數；只能合併相鄰的突變。[L.96–98]
- bulk 對單細胞的相對權重 ρ：用「全部突變在同一 clone」的基準樹算兩邊分數的落差比。[L.101–102]

## 結果〔論文〕

- 模擬：100 棵樹、10 個 clone、50 個突變；25 顆細胞（偽陰 0.2、偽陽 1e-5、缺失 0.05、doublet 0–0.2）；bulk 深度 10,000×。[L.27]
  - 分群（V-measure、ARI）贏 ddClone 和 OncoNEM [L.26]；樹的準確度贏 SCITE、OncoNEM [L.33]。
  - 細胞從 25 增到 50、100 顆，10 個 clone 時準確度幾乎不變。[L.29]
  - 加入 CNA 只小幅下降；bulk 深度很高時下降較明顯。[L.38]
  - 多份 bulk：多份低深度勝過一份高深度；可以造出 bulk-only 的 PhyloWGS 贏的情況（bulk 很好、單細胞取樣偏）。[L.42]
- ALL 病人 1：20 個突變、1 份 bulk、111 顆細胞。bulk-only 的 CTPsingle 給 2 棵相容樹（全直線或只差一個分支）；SCITE 和 B-SCITE 都看到一個早期分支，B-SCITE 的直線段順序更合 VAF。bulk 權重 0.81。[L.47]
- ALL 病人 2：16 個突變、115 顆細胞；bulk 分群相容多棵樹，B-SCITE 給一棵；bulk 權重 1.55。[L.49]
- TNBC：16 顆細胞、18 個突變、bulk 深度 > 100,000×；和專家樹高度一致，SCITE 不一致。bulk 權重約 2800。[L.52]
- CRC 兩例（2 份 bulk）：沒有一棵樹能同時解釋所有單細胞資料；read 數門檻從 20 改 5 就讓 FUS 換分支，低處分支的分數很平。[L.60–61]

## 限制

- 〔論文〕假設 ISA、1+1 區；CRC 例子顯示資料不合模型時，結果受突變挑選影響大。[L.61、L.64]
- 〔論文〕只輸出一棵最大似然樹，沒有後驗或候選集合。[L.18]
- 〔推論〕真實資料沒有真值，只和專家樹比；單細胞要先轉成 0／1 基因型，不吃讀數。

## 對本研究的意義〔推論〕

- **問題 1（CCF 相近 clone 被併）**：論文 Fig. 1 正是這個情形：VAF 相近的 subclone 被 bulk 分群併掉，單細胞能拆開 [L.10–11]。HG008 的設定（1 份 bulk＋119 顆單細胞）和 ALL 例子同型。
- **問題 4（樹形分不出）**：ALL 病人 1 的 bulk-only 結果正好是「直線 vs 一個分支」兩棵都相容 [L.47]，和我們單樣本的相容集合問題一樣；單細胞把它定成分支。
- 研究目標是單一 bulk，單細胞不會出現在實際輸入；B-SCITE 適合拿來 (a) 替 HG008 做比 8 株更多 SNV 的參考樹、(b) 在模擬裡量「加 k 顆細胞能救回多少」當上限。

## autoexp 可能方向

1. **問題 4：HG008 bulk＋119 顆單細胞跑 B-SCITE，看兩個 subclone 的關係。** 做法：取 8 株參考樹各分支的 SNV（`lab_report/hg008_tree/2026-11-07_hg008_tree_rebuild/tables/snv_classes_vaf0.25_qual20.tsv`），細胞 VCF 有 call＝1、深度夠但沒 call＝0、無資料＝NA；bulk 用 ONT 的 alt／total。需要：編譯 B-SCITE（C++）、細胞 VCF。第一步試探：每個分支取 ≤ 20 個 SNV（總共 ≤ 100 個），跑一次，看最大似然樹的分支結構是否和 8 株樹一致，並記錄 bulk 權重 ρ。注意：PASS VCF 沒 call 的格無法分「真的 0」和「沒覆蓋」，先全當 NA。
2. **問題 1（上限）：5 clone 被併的樹，加幾顆模擬細胞能拆開。** 做法：從 40 棵 5 clone diplosim 真值樹中挑群數 < 5 的樹，依 clone 比例抽 25／50 顆細胞的基因型（偽陰 0.2、缺失 0.05，照論文 [L.27]），bulk 用 diplosim 讀數，跑 B-SCITE，用同一套壓縮規則數群數。需要：抽細胞小腳本、B-SCITE。第一步試探：只跑 5 棵最難的，看群數是否變成 5。

## 相關

- [M34](../M34_arborist_2026/summary.md) Arborist：改吃 low-pass 讀數、只排候選樹。
- [M06](../M06_phylex_2023/summary.md) PhylEx：bulk＋scRNA，同樣用單細胞補 bulk。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：bulk-only 對照；HGSOC 真值也來自單細胞。
- [M12](../M12_orchard_2024/summary.md) Orchard：「先建突變樹、再在樹上分群」，與 B-SCITE 的壓縮步驟同概念。
- [B04](../B04_lung_longread_phasing_2022/summary.md)：long read 選樹後用 scDNA 局部驗證。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：bulk 解不唯一，單細胞可縮小解空間。
