# M19 DeCiFer（Satas, Zaccaria, El-Kebir, Raphael；Cell Systems 2021）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。補充圖 S1–S4 沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組關注有拷貝數時的 CCF、multiplicity、突變流失（對應問題 2）。

## 一句話

- 真值來源：模擬（自寫 SNV＋CNA 演化，3 個 CN clone）＋49 份前列腺癌轉移樣本（無真值，只比「解釋是否更簡約」）。輸入：每個 SNV 的 alt／total 讀數＋該位點各 allele-specific CN 的細胞比例 μ（HATCHet 給）＋purity。單樣本：可以，模擬掃過 1／3／5／7 份樣本 [L.61]。程式公開（BSD-3）[L.80]。〔論文〕
- 核心：不先替每個 SNV 定死 multiplicity，而是「每個 SNV 從幾種合理的基因型樹裡挑一個」和「分群」一起做；分群用的量是 DCF（含後來把突變弄丟的細胞），不是 CCF。〔論文〕[L.19、L.45–53]

## 方法〔論文〕

- 舊假設「constant mutation multiplicity」：帶突變的細胞 multiplicity 都一樣 [L.23–25]。Sclust（M22，Cun 2018）、PyClone 等都屬這一類 [L.16]。
- 新假設「single split copy number」：一個位點只有一種 CN (x*,y*) 同時存在「有突變」和「沒突變」兩種細胞 [L.30–31]。在此假設下，給定 μ 和 VAF，CCF 有唯一解（Theorem 1）[L.35]；但 Γ* 本身無法從資料決定，CCF 仍不可識別 [L.15、L.36]。
- DCF：突變發生那個細胞的所有後代所占比例（含後來因缺失失去突變的細胞）。同一分支上的 SNV 有相同 DCF；沒有缺失時 DCF＝CCF [L.39–42]。
- 演化限制：SNV 用 Dollo（只出現一次、可被刪），每個 CN 狀態只出現一次，multiplicity 只能隨 CN 改變而改變 [L.54]。
- 演算法：座標上升，交替做 (i) 每個 SNV 同時選群與基因型樹、(ii) 用 Brent 法更新每群 DCF；多次隨機重啟 [L.149–150]。
- 似然：二項或 beta-binomial；VAF 先驗是可行範圍內均勻 [L.137]。beta-binomial 精度 s 不設先驗，**用 germline SNP（BAF 已知）擬合**，假設體細胞 SNV 離散程度相同 [L.191]。
- 群數：固定 p+2 群（truncal 固定＝purity、absent 固定＝0、每樣本一個 private 群）＋可變群數用 elbow 選 [L.152–155]；模擬參數 k 2–15、elbow 0.2 [L.199–206]。

## 結果〔論文〕

- 模擬：1000 SNV、5 樣本、100×、2／4／8／12 群，各 20 組 [L.58]。PyClone 在部分組推出 40–120 群；DeCiFer 群數最準，12 群時略低估 [L.59]（只有圖，文中無數字）。
- k=2 的例子：PyClone 把 truncal 群拆成 3 群、adjusted PyClone 拆成 4 群；多出的群來自「突變流失」和「multiplicity 選錯」[L.60]。
- 小群：最小群占 40%→5% 突變時，誤差上升但幅度小 [L.62]。PhyloWGS 在 100 SNV 表現最差、1000 SNV 3 天跑不完 [L.61]。
- 模擬生成：樹 k+4 節點、truncal 占 40% SNV、3 組 CN 事件；樣本內 clone 比例 < 10% 一律調到 10% [L.193–195]。
- 前列腺癌 10 人 49 樣本：> 23000 個 SNV 分類改變 [L.66]；因缺失而「subclonal→truncal」的 SNV 占各病人 5–32% [L.66]；1560 個原判「不存在」的 SNV 改判 truncal／subtruncal [L.67]。A17：5q 有 61% 細胞 CN-LOH，兩群 VAF 不同的 SNV 都是 truncal，一群在被放大的 allele、一群在被刪的 allele [L.68–69]。

## 限制

- 〔論文〕把輸入的 CN 與比例當成正確；neutral 低頻尾巴沒模型；每個 SNV 的基因型樹還沒合成完整演化樹 [L.74]。
- 〔推論〕模擬的 clone 比例下限 10%、以多樣本為主，和我們「單樣本、CCF 差 < 0.05」不同；群數準確度文中沒數字。

## 對本研究的意義〔推論〕

- **問題 2**：haploclone 現在「只用 CN 1 的 HP 擬合、其他 SNV 依 m 分派」，m 逐 SNV 決定；[L.60] 正好顯示逐 SNV 先定 m 會多切。把「選基因型」放進 E-step、和選群一起做是直接對應。HP 讓它更簡單：哪條 HP 被放大／刪除已知，每條 HP 的候選基因型只有 2–4 種。
- **問題 2（流失）**：subclonal 缺失讓部分 SNV 的 CCF 下降，形成假的新群；改用 DCF 可把它們併回原群。
- **問題 3**：用 germline 位點擬合 beta-binomial 精度，是自動估 ρ 的現成做法。
- **問題 1**：固定 truncal＝purity 可省一個自由度；但 elbow 在 12 群已低估，不能指望它解少切。

## autoexp 可能方向

1. **（問題 2）E-step 同時選群與基因型。** 做法：subclonal CN 那條 HP 上的每個 SNV 列出候選（CN 改變前發生→改變的細胞 m=2 或 0；改變後發生→m=1），E-step 對（群 × 候選）取最大或加總。需要：haploclone EM、diplosim 真值 m。第一步：在已有、含 subclonal CNA 的模擬上，用真值群中心當 oracle，數「允許逐 SNV 選基因型」後還剩幾個多切的群。
2. **（問題 3）用 germline 雜合位點估 ρ。** 做法：CN 1+1 片段裡，每個 germline het 位點的 HP1／(HP1+HP2) 讀數比期望 0.5，以 beta-binomial 擬合精度當 SNV 的 ρ。需要：HG008／HCC1395 BAM 的 HP tag、CN 片段。第一步：只跑一條染色體，和目前外部給的 ρ 比。
3. **（問題 2）DCF 取代 CCF 處理突變流失。** 做法：subclonal 缺失那條 HP 上的 SNV，可行 DCF 範圍納入「缺失前所屬群」。第一步：先查 diplosim 會不會刪到已發生的 SNV，以及 40 棵樹裡多切的群有多少落在這種片段。

## 相關

- [M01](../M01_phyclone_2025/summary.md) PhyClone：用 outlier／mutation loss 處理同類問題，haploclone 的基底。
- [M22](../M22_sclust_2018/summary.md) Sclust：本文歸為 constant multiplicity 方法 [L.16]。
- [M20](../M20_detopt_2024/summary.md) DETOPT：同樣處理 CNA 影響的 SNV，但先有樹再放 SNV。
- [M23](../M23_cnaqc_2024/summary.md) CNAqc：同樣明講 m 的不確定，但用熵而不是基因型樹。
- [T25](../T25_caravagna_mobster_2020/summary.md) MOBSTER：本文限制提到的 neutral 尾巴。
