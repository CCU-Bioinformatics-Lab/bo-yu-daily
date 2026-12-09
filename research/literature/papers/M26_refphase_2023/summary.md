# M26 Refphase（Watkins et al.；PLoS Comput Biol 2023）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。補充圖沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組看單倍型／allele-specific 拷貝數，對應「subclonal CN 讓分群多切」（問題 2）與真實資料問題（問題 3）。

## 一句話

- 真值來源：沒有完整真值；CNLOH 的 BAF 模擬（偵測下限）[L.85]、人工正常樣本（特異度）[L.129–131]，其餘和 ASCAT／HATCHet／Battenberg 比一致性 [L.113–125]。輸入：每份樣本已有的 CN 分段（如 ASCAT）＋異型合子 SNP 的 BAF／LogR [L.23、L.33]。**必須多樣本**（同一病人多份 bulk）。程式公開（R，Bitbucket）。〔論文〕
- 方法核心：同一病人各樣本的 germline 相位一樣；挑 allelic imbalance 最強的樣本當參考，用 BAF 高於或低於段平均把 SNP 分到 A／B，再套到其他樣本，得到 haplotype-specific CN（如 1|2 對 2|1）[L.39、L.189]。

## 方法〔論文〕

1. 各樣本分段取聯集，成為最小一致分段（間距 < 100 kb 合併）[L.37]。
2. 每段挑 mirrored mean BAF 最大的樣本當參考，定相後套到其他樣本，重算 BAF 與 CN [L.39、L.185–193]。
3. 跨段（水平）定相：同一染色體上，選讓所有樣本 CN 斷點最少的相位 [L.41]。
4. 依樣本 ploidy 把每段判為增、減、中性、LOH、CNLOH [L.43]；最後跨樣本判 clonal／subclonal 並找 MSAI（不同樣本由不同 haplotype 當 major）[L.45]。

## 結果〔論文〕

- 99 個腫瘤、334 份樣本（WES／SNP array 為主）：65%（64/99）有 MSAI，最多占基因組 34% [L.79]；77%（256/334）樣本找到 ASCAT 沒偵測到的 allelic imbalance，且 purity 越低新增越多 [L.79–81]。
- CNLOH 模擬（200×）：ASCAT 在 CCF ≥ 15% 才全偵測到，Refphase ≥ 4% [L.85]。
- 定相後，整體 SCNA 異質性反而**下降**：以前判 subclonal 的段，很多其實是所有樣本都有的 clonal 事件 [L.97]。
- 2|1 與 1|2 同時出現的 22 個腫瘤中，21 個有 WGD（從四倍體平行丟失到近三倍體）[L.107]。
- 和 HATCHet、Battenberg 比：clonal 段 total CN 三者一致 90.2%；within-sample subclonal 段只有 38.4% [L.123]；除 A31-C 外，Refphase 和任一工具不同的比例 < 0.5% 基因組 [L.125]。
- 人工正常樣本：12,778 段中 71 段誤報 allelic imbalance，特異度 99.4% [L.131]。
- 定相出的 allelic imbalance 段平均 15 Mb，長度只受 CNA 範圍限制，不受 read 長度或重組限制 [L.139]。

## 限制〔論文〕

- 不推論 within-sample subclonal CN；依賴輸入的 purity、ploidy、分段 [L.145]。
- 同一條 haplotype 上的平行事件看不到 [L.147]；MSAI 只有少數顯著高於無選擇的隨機模型 [L.143]。

## 對本研究的意義〔推論〕

- 本研究是單一樣本，Refphase 的「參考樣本」步驟不能直接用。但它的核心判準「在 allelic imbalance 的段，major haplotype 的 BAF 高於段平均」[L.189] 在**單一樣本**也成立：可用來把 long read 的 PS block 接成整條染色體的 HP（`hp-extension-open-questions` 記的「短 PS block」問題）。
- **問題 2：** 「定相後 subclonal 判定減少」[L.97] 和 HATCHet 的結論同方向：unphased 的 CN 呼叫容易把雜訊判成 subclonal CN。haploclone 吃的 CN 若來自 unphased 工具（ASCAT），多切可能有一部分源自上游。
- **問題 2：** phased BAF 讓低比例 CNLOH 偵測下限從 15% 降到 4% [L.85]；HP 分開的深度可以同理找出「CN 輸入說 1+1、其實有低比例 subclonal CN」的位置。
- **問題 3：** 若 HG008／HCC1395 的過度離散有一部分來自 CN 沒建模的 allelic imbalance，就該修 CN，不是加大 ρ。
- 資料是短讀長 WES／SNP array。使用者 2026-12-09 已允許 short read 當驗證參考，數字可以拿來比；要問的是 long read 能否做得更好。

## autoexp 可能方向

1. **過度離散是否集中在 HP 深度不平衡的區塊（問題 3）**
   - 做法：在 HG008（或 HCC1395）每個 PS block 算 HP1／HP2 總深度比；把 block 分成「平衡」和「不平衡」兩組，各自估 hVAF 的 beta-binomial ρ。若 ρ 主要來自不平衡組，改成依 HP 深度修正 CN，而不是全域外給 ρ。
   - 需要：HG008 haplotag 後的 BAM（`docs/index.md`）、現有 hVAF 計數表。
   - 第一步：只取一條染色體，算 block 層級深度比與 ρ，看兩組差多少。
2. **用 HP 深度標出「CN 輸入漏掉的 subclonal CN」，先排除再擬合（問題 2）**
   - 做法：照 Refphase 的低 CCF 偵測想法，把 HP1／HP2 深度比明顯偏離輸入 CN 期望值的位置標記為可疑，EM 擬合時排除（和目前「只用 CN = 1 的 HP」同一機制），擬合完再依 m 分派。
   - 需要：diplosim 含 subclonal CNA 的設定；haploclone 預先分群的輸入篩選。
   - 第一步：在 20261208b 多切的模擬上，用真值 `CN_PREVALENCE` 介於 0 與 1 的位置當「應排除」，算排除後多切是否消失；若會，再測 HP 深度在深度 40 下能抓到幾成。

## 相關

- [B05](../B05_medicc2_2022/summary.md) MEDICC2：同一實驗室（Schwarz），Refphase 輸出直接接 MEDICC2 判 WGD [L.103、L.141]。
- [M24](../M24_hatchet_2020/summary.md) HATCHet：基準比較對象 [L.113]。
- [M25](../M25_chisel_2021/summary.md) CHISEL：單細胞的 haplotype 定相。
- [M27](../M27_alpaca_2025/summary.md) ALPACA：同為 TRACERx 團隊，clone 層級 allele-specific CN。
