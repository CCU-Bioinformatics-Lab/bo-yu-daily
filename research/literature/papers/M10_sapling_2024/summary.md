# M10 Sapling（Qi, Schmidt, El-Kebir；Algorithms for Molecular Biology 2026，前身 WABI 2024）

閱讀日：2026-12-02。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析；〔未核對〕＝沒回原文。`[L.N]` 指本機 `fulltext.md` 的行號：PART 1 WABI（第 3 行起）、PART 2 bioRxiv（第 1082 行起）、PART 3 期刊版（第 1735 行起）。**以期刊版為準**，舊版只在比較差異時引用。

**收錄理由（使用者 2026-12-02）：** 找「像 PhyClone 一樣只輸入 bulk 就能建樹」的較新工具，Sapling 是候選之一。

**讀到哪裡：** 三版全文都讀完。期刊版的補充檔（Additional file 1，含附錄 A 指令與 TRACERx 處理、補充圖 S1–S4）沒取得。

## 一句話

- 真值來源：模擬（小規模可窮舉最佳解；大規模有真值樹距離）；真實資料 TRACERx 沒有真值。讀長：無關（輸入是讀數）。輸入：每份樣本、每個突變（或突變群）的 alt／total 讀數。生成程式：公開（`elkebir-group/Sapling`，資料與結果 `elkebir-group/Sapling-data`）。〔論文〕[L.2375–2376]
- 方法：bulk 資料常有很多同樣合理的樹。Sapling 用一小組「骨架樹」（只含部分突變的樹）總結整個解空間；另有 beam search 直接推完整樹，速度快、似然比 Orchard 高。〔論文〕[L.1735 起摘要、L.2097–2108]

## 三版差異（2026-12-02 逐項比對）

| 項目 | bioRxiv v1（2024-04）／WABI（2024-08） | 期刊版（AMB 2026，收稿 2025-02-19，接受 2025-12-27） |
|---|---|---|
| 標題、作者 | Sapling: Inferring and Summarizing Tumor Phylogenies from Bulk Data Using Backbone Trees；Qi、El-Kebir | Inferring and summarizing tumor phylogenies from bulk DNA data；**加 Henri Schmidt**（負責 fastppm） |
| 推完整樹 | 「骨架樹擴展」問題＋貪婪擴展（每輪留 1 棵） | **刪掉擴展問題**，改成 BackboneBeamEnumeration：每輪留似然最高的 w 棵（beam search） |
| 似然求解器 | cvxopt | **加 fastppm**，快好幾個數量級 |
| 加入新突變的方式 | 只有精簡版（3 種位置） | 精簡版 SmallExpand（預設）＋完整版 BigExpand（可選） |
| 完整樹比較對象 | Pairtree、Orchard，只比似然 | **Orchard、fastBE，比似然＋對真值樹的 4 種距離** |
| 小模擬數字 | 解空間 3–672 棵，中位 65 | 3–861 棵，中位 62.5（重跑過）；多一張 τ = 1 逐例表 |
| 未來方向 | 放寬 ISA、改進 τ = 1、從骨架樹抽樣 | 刪掉「從骨架樹抽樣」 |

WABI 和 bioRxiv 之間只差文法修正、定理編號（5、6 對 1、2）、WABI 多一段 CRUK0013 與 MCT 共識樹的對照與附錄圖。〔論文〕

## 模型

- **假設：** 無限位點（ISA），每個突變只出現一次、不會丟失。作者承認拷貝數丟失會違反，說應在前面的突變分群處理掉。〔論文〕[L.1820–1825]
- **似然：** a ~ Binomial(d, f)；f 是突變頻率（VAF 層級）。樹透過 sum condition 約束 f：父節點的 f ≥ 子節點 f 的總和。樹的似然 = 在滿足 sum condition 下讓 binomial 似然最大的 F（凸最佳化）。先驗是平的。〔論文〕[L.1876–1918]
- **沒有拷貝數、purity、multiplicity。** f 直接是 VAF，沒換成 CCF。〔論文，全文沒有拷貝數輸入〕
  - 〔推論〕只用 1+1 區段時 VAF = CCF × purity ÷ 2，所有突變乘同一個常數，sum condition 的不等式不變，所以對 HG008（只用 1+1、purity 約 1）不影響樹形；拷貝數變化區段的突變不能直接丟進去。
- **ρ：** 保留似然在最佳解 ρ 倍以內的所有樹，ρ ∈ [0, 1]。〔論文〕[L.1919–1927]

## 演算法（期刊版）

1. 依各樣本頻率總和由大到小排序突變（和 Orchard 相同）。〔論文〕[L.2037–2045]
2. 一次加一個突變。SmallExpand：新突變只能當新根、新葉，或插進一條既有的邊（O(n) 種）；BigExpand 另外允許把一個節點的任意幾個子節點改掛到新突變下（O(2ⁿ)）。〔論文〕[L.1978–2051]
3. 骨架樹模式（FastBackboneEnumeration）：每輪保留似然在最佳 ρ 倍以內的樹，停在 ℓ 個突變；或給上限 τ 棵，找能含最多突變的 ℓ。〔論文〕[L.1991–1995、L.2070–2084]
4. 完整樹模式（BackboneBeamEnumeration）：同樣流程，但每輪只留似然最高的 w 棵，ℓ = n 時就是完整樹。〔論文〕[L.2097–2126]
5. 輸入突變群時：群的深度 = 群內深度中位數；alt = 中位深度 × 平均頻率，四捨五入。〔論文〕[L.2130–2133]

- 定理：兩個骨架樹問題在 m ≥ 2 份樣本時就是 NP-hard。〔論文〕[L.1956–1976]
- 剪枝的理論根據：深度趨近無限時，頻率較大的突變不可能是頻率較小者的後代。〔論文〕[L.2060–2088]

## 實驗（期刊版）

模擬：樹用 Prüfer 序列隨機產生，每個節點一個突變；克隆比例從對稱 Dirichlet 抽；深度 Poisson(100)；沒有拷貝數、沒有定序錯誤。〔論文〕[L.2141–2149]

| 實驗 | 設定 | 結果〔論文〕 |
|---|---|---|
| 小模擬：骨架樹 | 20 組，n = 8、m = 2，ρ = 0.9；窮舉 8⁷ = 2,097,152 棵樹 | 解空間 3–861 棵（中位 62.5）。骨架樹對真值解空間 recall 完美（data not shown）。固定 ℓ 近似比中位 1、最差 7；τ = 1 時近似比中位 1、最差 0.25，20 組有 6 組 < 1 [L.2155–2229] |
| 大模擬：骨架樹 | 60 組，m = 10，n ∈ {20, 50, 100}，τ ∈ {1, 5, 10, 20, 50}，ρ = 0.9 | fastppm 比 cvxopt 快好幾個數量級；BigExpand 稍好但較慢（n = 20、τ = 1：骨架樹含 24% 對 27% 的突變）[L.2231–2240] |
| 大模擬：完整樹 | 同上，beam 寬 w ∈ {1, 10, 50, 100}，單執行緒；比 Orchard、fastBE | 似然：Sapling 明顯高於 Orchard，w = 1 就贏過 Orchard w = 100（n = 50、100），時間 27.91 秒對 641.12 秒；也高於 fastBE w = 100 [L.2241–2264] |
| 大模擬：對真值樹 | PC、AD、CASet、DISC 距離（0 = 完全相同） | n = 20、w = 50：Sapling PC 0.54／AD 0.25，Orchard 0.69／0.32，fastBE 0.54／0.25。n = 50 時三者 PC 都約 0.86–0.93、AD 約 0.51–0.56 [L.2265–2333] |
| TRACERx 肺癌 | 100 位病人，作者給的突變群（2–15 群），**每人 1–7 份樣本**，ρ ∈ {0.4, 0.9} | 解空間 ≥ 2 棵：26 位（ρ = 0.4）、14 位（ρ = 0.9）。τ = 1 的單一骨架樹中位含 75%、81% 的突變群。兩位病人的骨架樹是 MCT 共識樹的子樹 [L.2279–2339] |

- 〔推論〕Sapling 在真值距離上和 fastBE 差不多，主要勝過 Orchard；「似然較高」不等於「樹較對」。n = 50 時三個方法的親子關係（PC）大約九成都錯，說明 m = 10 份樣本、100× 下逐個突變建樹本身就很難。
- 圖 5a 文字寫「number of trees increased with decreasing τ」，按上下文應是 ρ（三版都一樣）。〔推論〕[L.2287]

## 單一 bulk 樣本

- 三版都沒有專門報告 m = 1 的結果。TRACERx 有 m = 1 的病人，但結果沒有依樣本數分開。〔論文〕[L.2281–2283]
- NP-hard 只證到 m ≥ 2。〔論文〕
- 〔推論〕m = 1 時，依頻率排成一條鏈永遠滿足 sum condition（和 T81 的推論一致），所以似然最高的樹常常是直線或和直線並列。Sapling 的骨架樹可以把「所有合理的樹都同意的關係」挑出來，但不能讓並列的樹分出高下。

## 對本研究的意義〔推論〕

- 可當 PhyClone／haploclone 的對照：同一份 HG008 1+1 區輸入（haploclone 的 `data.tsv` 改成 `sample_index, mutation_index, var, depth`），用 haploclone 的分群當 `cluster_index`，比兩者的樹。期刊版的 beam search 加 fastppm 很快，跑得動。
- 骨架樹可回答「單一 bulk 下哪些祖先關係是確定的」，再用 119 顆單細胞（同為 p23）檢查。Arborist（2026 預印本）就是接 Sapling 的候選樹再用單細胞排名。
- 限制：沒有拷貝數模型；模擬沒有拷貝數和定序錯誤；完整樹的真值距離只比到 n ≤ 50。

## 相關

- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：同一作者群，bulk 解空間非唯一（期刊版引用 [11]）。
- [M09](../M09_spruce_2016/summary.md)：同一實驗室，列舉全部候選樹。
- [M01](../M01_phyclone_2025/summary.md)：PhyClone，本研究的基礎。
- fastBE（Schmidt & Raphael，PLoS CB 2024）、fastppm（Schmidt et al.，bioRxiv 2025）：未收錄。
