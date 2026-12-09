# M33 SigTracer（Matsutani & Hamada；NAR Genom Bioinform 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。行內公式在 fulltext 中缺漏，模型細節以文字敘述為準；補充資料沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。SigTracer 是單樣本分群，重點在**每群各自估過度離散 ρ_j（有先驗）**與用 ELBO 選群數，對準本研究的 ρ 與群數問題。

## 一句話

- 真值來源：只有模擬（依自身生成模型產生 14 組、各 100 個樣本）；OV2295 單細胞合成 pseudo-bulk 與 PCAWG 血癌（CLL 95、BNHL 100）無真值。輸入：**單一 bulk 樣本**的 alt／total 讀數＋三核苷酸突變類型＋已知活躍 signature＋CN、major CN、purity。不建樹。程式公開（MIT）。〔論文〕[L.14、L.42、L.66–68、L.165]

## 方法〔論文〕

- 每個突變三個隱變數：來自哪個 signature、屬於哪個 clone、multiplicity M_n（在 1..major CN 均勻）。clone 與 signature 都由 Dirichlet 先驗的類別分布產生，每個 clone 有自己的 signature 組成。[L.16]
- 讀數：**beta-binomial，每個 clone j 有自己的 CCF λ_j 與過度離散 ρ_j**。[L.17]
- ρ_j 用固定點迭代最大化 ELBO 來估，並加**指數先驗 p(ρ|τ)** 讓估計穩定、避免發散。[L.27]
- 推論：collapsed VB 估參數；但 CVB 的 ELBO 不能直接算，所以另跑一次一般 VB 只為了算 ELBO **選群數 J**。[L.24、L.29]；初始化 5 次取最佳。[L.34]
- 和 CloneSig 的差別：Dirichlet 先驗（CloneSig 等於全部參數 = 1 的特例）、ρ 每群一個（CloneSig 全群共用）、ELBO 取代 BIC 選群數（BIC 對混合模型這種 singular model 不成立）。[L.10、L.31–32]

## 結果〔論文〕

- 群數（Table 2，每組 100 個樣本，正確群數的個數）[L.75–94]：
  - WGS-1（J=2，深度 5–50）：SigTracer 81 vs CloneSig 25。
  - WGS-3（J=3）：SigTracer 21 vs CloneSig 39；WGS-4（J=4）：SigTracer 5 vs CloneSig 38。→ 低深度、多 clone 時 SigTracer **少切**。
  - Ideal-1（J=3，深度 50–500，N=2000，clone 間 CCF 差 > 0.2）：SigTracer 78 vs CloneSig 21；Ideal-2（J=4）：39 vs 29。CloneSig 在高深度多切（Ideal-2 有 64 例選 J=5）。
- 低深度時，**少於真值群數的模型就已經達到比真值參數更高的對數似然** → 任何以似然為基礎的準則（BIC、ELBO）在低深度都難估對群數。[L.96]
- 每群 ρ 的效果：WES-1（ρ_j 各群不同）SigTracer CCF 明顯較準；WES-5（ρ_j 相同）幾乎無差。[L.104]
- CLL 實例：ρ 共用時，一個變異數小的 clone（VAF ≈ 0.1）被拆成兩個、還多出 VAF ≈ 0 的假 clone；每群 ρ 時得到直覺正確的 3 群（VAF 0.1／0.25／0.55）。換 10 次初始值結果相同。[L.113]
- 作者提醒：WGS 資料預測的群數可能比實際少。[L.112]

## 限制

- 〔論文〕沒有任何方法能對任意資料估對群數；低深度時資訊量不足，建議加入多區域資料。[L.159]
- 〔論文〕假設活躍 signature 已知；signature bleeding 風險。[L.14、L.160]
- 〔推論〕模擬由 SigTracer 自己的生成模型產生，ρ_j ~ Uniform(5, 100) [L.47]——每群 ρ 有利於自己；沒測 ρ 真的相同、但被每群估時會不會多切。
- 〔推論〕CN 是整數輸入，沒有 subclonal CN。

## 對本研究的意義〔推論〕

- **問題 3（ρ 要外部給）**：SigTracer 是目前看到的「單樣本、自動估 ρ」最直接的做法：每群一個 ρ_j＋指數先驗＋固定點更新 [L.27]。haploclone 已有 beta-binomial ρ 與 EM，加上「每群 ρ＋指數先驗」是小改動。CLL 例子 [L.113] 也說明：真實資料若 ρ 共用，會為了吸收變異數差異而**多切出假群**——這可能也是 HG008／HCC1395 上需要外部 ρ 的原因。
- **問題 1（5 clone 少切）**：Table 2 與 [L.96] 給了重要的外部參考：深度 5–50 時，連真值參數的似然都輸給少一群的模型，表示 40× 單樣本下 CCF 差 < 0.05 的 clone 被併掉，很可能是資訊極限而不是我們的 LRT 有錯。這可以寫進結論當「預期上限」的佐證。
- signature 當第二特徵分群需要 diplosim 每個 clone 有不同突變譜，目前沒有 → 不建議現在做。

## autoexp 可能方向

1. **（問題 3）每群 ρ_j＋指數先驗。** 做法：在 haploclone 截斷二項混合 EM 的 M 步，把共用 ρ 改成每群 ρ_j，加 log p(ρ_j) = log τ − τρ_j 的懲罰，用一維數值最佳化更新；比較 HG008、HCC1395 上「每群 ρ」「共用 ρ」「外部 ρ」三者的群數。需要：haploclone EM 程式（Rust）或先用 Python 原型。便宜第一步：在 HG008 hVAF 上，固定 haploclone 現在的分群，只對每群各估一個 ρ，看各群 ρ 差多大；差不到 2 倍就不必做。
2. **（問題 1）「真值參數似然 vs 少一群似然」診斷。** 做法：照 [L.96] 的方法，在 40 棵 5-clone 樹上算「真值分群＋真值 CCF」的對數似然，與 haploclone 選出的少群模型比；若少群模型的似然已更高，就證明是資訊極限，停止在 LRT 上找原因。需要：diplosim 真值、haploclone 似然函式。便宜第一步：只跑那 6 棵以外、CCF 差 < 0.05 的 3–5 棵。
3. **（問題 5）每群 ρ 當模擬雜訊模型的候選。** 做法：若方向 1 在 HG008 上估出明顯不同的每群 ρ，就記為 diplosim 雜訊模型的一個可選設定（預設關閉；使用者 2026-12-09 已允許 diplosim 再模擬雜訊）。便宜第一步：只記錄方向 1 的估計值，不改模擬器。

## 相關

- [M29](../M29_pyclone_vi_2020/summary.md) PyClone-VI：ρ 全域固定、不估，對照組。
- [T25](../T25_caravagna_mobster_2020/summary.md) MOBSTER：另一種單樣本群數偏差（neutral tail 造成多切）。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)：單樣本低估 subclone 數，與本篇低深度少切一致。
- [M11](../M11_myclone_2025/summary.md) MyClone：同樣變分貝氏分群、作者自認只適合高深度。
