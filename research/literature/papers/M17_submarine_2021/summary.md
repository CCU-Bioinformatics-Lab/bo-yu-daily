# M17 SubMARine（Sundermann, Wintersinger, Rätsch, Stoye, Morris；PLoS Comput Biol 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。S1 Text（crossing rule、Subpoplar、noise buffer、extended 版規則與證明）沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得。

## 一句話

- 真值來源：無誤差模擬（600＋1800 組）與加讀數噪音模擬（5400 組）；真實資料 TRACERx 88 人、前列腺癌 10 人，比對專家／CITUP 樹（不是真值）。輸入：已分好群的 subclonal 頻率矩陣 φ（可加 CNA、SSM 的 segment 與親代 allele、使用者給的祖先關係與 SSM phase）。單樣本：可跑。程式公開（Python）。〔論文〕[L.9, L.29, L.62, L.70, L.81, L.93]
- 方法：不求單一樹，而是多項式時間算出「所有合法樹都共有的成對祖先關係」（partial clone tree），近似 MAR。〔論文〕[L.7, L.24–25]

## 方法〔論文〕

- Partial clone tree：祖先矩陣 Z ∈ {1, 0, −1}（是祖先／不是祖先／未定），代表所有與已定關係一致的完整樹 [L.35–36]。
- MAR：所有合法樹共有的關係全部定下、有分歧的留未定；subMAR 是 MAR 的子集，保證所有合法樹都是它的補全 [L.38, L.51, L.84]。
- 推論規則：germline、廣義 sum rule（只對「確定子節點」加總）、crossing rule、partial tree rule（傳遞性與單一父節點），反覆傳播到收斂 [L.43–46, L.52–79]。
- 有噪音時找最小的均一或逐群逐樣本 noise buffer，讓 sum rule 可滿足 [L.22, L.80]。
- **Extended 版**：輸入 subclonal CNA（gain／loss、segment、親代 allele）與 SSM 的 segment；subclonal CNA 只在「CNA 在 SSM 群的後代、同 segment、**同 phase**」時改變 SSM 的突變拷貝數，因此祖先關係會影響擬合；用 impact matrix M 定義「等價樹」，並推得部分 SSM 的 phase [L.87–93]。限制：CNA 需單調（同 segment 同 allele 只增或只減），排除 clonal WGD [L.92, L.128]。

## 結果〔論文〕

- 每組 < 70 秒、< 1 GB，含 50 群 [L.8, L.98]。
- 無誤差：2400 題中 1795 題 subMAR 完全確定，且這些都恰為唯一解（100%）；541 題可完整列舉的多解題中 70.9% subMAR = MAR [L.99–100]。樣本 ≥ 10（無 CNA）或 ≥ 11（有 CNA）時 recall 100%；加入 CNA 會減少不確定性 [L.98, L.100]。
- **單一樣本永遠不需要 noise buffer，因為一條直鏈的樹總是合法** [L.106]。
- 有噪音：有效深度低於某門檻時，加樣本也不降低不確定性（50 群、有效深度 100 時如此）[L.107]。
- TRACERx：42/88 人不需 buffer（37 人唯一樹）；46 人需 buffer，最大 buffer 中位 0.14 [L.112]。
- 作者明寫：使用者可輸入祖先關係與 **SSM phase，可來自單細胞或 long read** [L.122]。

## 限制

- 作者：輸入是已分好群的頻率，不處理分群錯；noise buffer 可能過度自信；沒有近似比保證 [L.123, L.126, L.129]。〔論文〕
- 〔推論〕單樣本時直鏈恆合法，subMAR 只靠頻率幾乎定不出「分支」關係；需要外部關係證據（例如 read 共現）才有用。

## 對本研究的意義〔推論〕

- 問題 4：MAR／subMAR 就是「相容集合」的精確多項式摘要；12-08 的相容集合計分可改成「真值關係是否落在 subMAR 已定或未定項」，不必列舉。
- 問題 4：pair-pool 判出的「祖先」「分支」可當使用者給的 Z 項，再由 partial tree rule 傳播，看 HP 證據能把未定項減少多少——這是 HP 價值的直接量化。
- 問題 2：extended 版的條件（後代＋同 segment＋同 phase）正是 HP 資料能直接觀測的；subclonal CNA 下 SNV 的 hVAF 偏移可由樹關係解釋，而不是開新群。

## autoexp 可能方向

1. **共現約束能縮小多少相容集合（問題 4）**
   - 做法：對每棵 diplosim 樹，用真值群頻率（單樣本）跑 SubMARine 得 subMAR；再把 pair-pool 判定的群間關係當 Z 輸入，比較未定項數與可補全樹數。
   - 需要：SubMARine 程式、40 棵樹的群頻率與 pair-pool 判定。
   - 第一步：只跑無共現版，記錄 40 棵樹的未定項數，確認單樣本下 subMAR 幾乎全未定（預期），作為基線。
2. **用 phase 已知的 extended 模型解釋 subclonal CN（問題 2）**
   - 做法：在分群前先問「這批 hVAF 偏移的 SNV 是否同 HP、同 segment，且可由某個 subclonal CNA 在其後代解釋」；能解釋者不開新群。
   - 需要：diplosim 真值 CNA（segment、HP、所屬 clone）、haploclone 多切的群。
   - 第一步：列出多切 run 中多出的群，統計其 SNV 是否集中在同一 HP 的 subclonal CNA 區段（impact matrix 非零）。

## 相關

- [M13](../M13_pairtree_2022/summary.md) Pairtree：同實驗室，成對關係機率版。
- [M10](../M10_sapling_2024/summary.md) Sapling：另一種解空間摘要（骨架樹）。
- [M14](../M14_calder_2019/summary.md) CALDER、[M09](../M09_spruce_2016/summary.md) SPRUCE：ancestry graph 列舉，SubMARine 推廣了它。
- [T81](../T81_qi_ppm_nonuniqueness_2019/summary.md)：非唯一解；TRACERx 多解。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：可用 SubMARine 把單一取樣樹擴成等價集合 [L.125]。
