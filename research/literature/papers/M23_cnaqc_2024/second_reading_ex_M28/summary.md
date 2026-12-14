# M28 CNAqc（Househam／Antonello … Caravagna；bioRxiv 2021–2023 → Genome Biol 2024）

閱讀日：2026-12-09。標記：〔論文〕＝原文明寫；〔推論〕＝我的分析。`[L.N]` 指本機 `fulltext.md` 行號。**讀的是 Genome Biology 2024 期刊版**（使用者給的題名是 bioRxiv v2／v3，版本對照見 `source.md`）。補充圖沒讀。

**收錄理由（使用者 2026-12-09）：** 從 Connected Papers 以 PhyClone 為中心搜得；這組看單倍型／allele-specific 拷貝數，對應「subclonal CN 讓分群多切」（問題 2）與真實資料問題（問題 3）。

## 一句話

- 真值來源：合成資料（約 20,000＋35 萬組，深度 30–120×、purity 0.4–0.95）[L.57]，以及單細胞低深度資料混成的 pseudo-bulk（已知 purity 100%）[L.61]；PCAWG 2,589、TCGA 1,464、Genomics England 235 份沒有真值，只看 QC 通過率 [L.77、L.89、L.97]。輸入：一份 bulk 的 SNV／indel 讀數＋allele-specific CN 分段＋purity [L.13]。**單一樣本**。程式公開（R）[L.381]。〔論文〕
- 方法核心：給定 CN（nA:nB）、purity π、multiplicity m 與 CCF c，SNV 的 VAF 峰值有封閉式 v = m·c·π／[2(1−π) + π(nA+nB)]；拿實際 VAF 峰和期望峰比，判 CN 與 purity 是否錯 [L.27]。

## 方法〔論文〕

- 簡單 CN（1:1、1:0、2:0、2:1、2:2，一次事件可達）占 PCAWG 約 80% 分段、93% 鹼基，且占 subclonal 段約 70% [L.23]。
- 峰值偵測用 KDE 與二項混合；誤差容忍 ε 換算成 purity 單位（例：π = 0.6、ε = 0.025 → 接受峰 27.5–32.5%）[L.29–31]。
- CCF：解上式得 c；用二項混合估 m，並用混合潛變數的熵標出「m = 1 或 2 都可能」的 VAF 區間，這些突變的 CCF 標為不可靠 [L.35–39]。
- Subclonal CN（兩個 subclone，比例 ρ1 + ρ2 = 1）：列出從 1:1 到兩個狀態的最短路徑，分「線性（A→B→C）」與「分支（A→B | C）」兩種，各算共享突變與私有突變的期望峰 [L.183–199]。例：2:1 與 2:0 兩 subclone（π = 0.8、ρ = 0.75／0.25），分支 AB→AAB | BB 的共享峰 0.38，分支 AB→ABB | BB 的共享峰 0.61，線性 AB→AAB→AA 有兩個共享峰 0.61、0.31 [L.197–199]。

## 結果〔論文〕

- 合成資料：輸入 purity 的誤差超過 ε 時，QC 失敗率接近 100%；用回歸依深度、purity 建議 ε 以控制偽陽性 [L.57]。
- 單細胞 pseudo-bulk：建議的 purity 修正量與人為誤差 R² = 0.88 [L.61]；mirrored allelic imbalance（AAB 對 ABB）可辨認出 AB→AAB | ABB 的分支模式 [L.61、L.69]。
- CCF 的不確定度標記能找出「由錯誤 CCF 造成的假 subclonal 群」[L.71]。
- PCAWG：約 90%（2,339/2,589）通過；subclonal 組合最常見 1:0–1:1（約 33%）、1:1–2:1（約 31%）；1:0–2:0、1:1–2:1、2:1–2:2 中 39–52% 較支持線性 [L.77–79]。purity 越低，無法指派 CCF 的突變比例越高 [L.81]。
- TCGA：60%（901/1,464）的共識 purity 未通過；改用 CNAqc 挑的 purity，約 88% 可通過 [L.97]。
- 和 Sequenza 串成自動迴圈：CN 呼叫到 QC 通過為止 [L.101–103]。

## 限制〔論文〕

- purity < 20%、深度 < 30×、突變少時峰值難偵測 [L.113]。
- subclonal 只支援兩個 subclone 與簡單 CN；演化模型簡單，未支援多區域 [L.109、L.183]。

## 對本研究的意義〔推論〕

- **問題 2：** CNAqc 的 subclonal 公式 [L.189–193] 正是「subclonal CN 下 SNV 會落在哪裡」的封閉解。haploclone 換成 HP 版只要把分母換成該 HP 的小數 CN、分子換成該 HP 上的突變份數。多出來的 SNV 群若剛好落在某個期望峰，就是 CN 造成的假群，不是新 clone。
- **問題 2：** 「用 m 的熵標出不可靠突變」[L.39] 可直接加到 haploclone 依 m 分派的步驟：分派不確定的 SNV 不參與後續共現與建樹。
- **問題 4：** 線性與分支的共享峰位置不同 [L.197–199]，是 sum rule 以外的拓樸證據，但只有在該段有 subclonal CNA 且 SNV 夠多時才有用。
- **問題 3：** CNAqc 用 purity 單位的 ε 判斷 CN／purity 是否錯 [L.31]；HG008／HCC1395 在估 ρ 之前，可先用峰值 QC 排除 CN 或 purity 錯的分段，免得把 CN 錯誤當成過度離散吸收掉。
- 資料多為短讀長（PCAWG、TCGA）；使用者 2026-12-09 已允許 short read 當驗證參考，通過率等數字可以拿來比。

## autoexp 可能方向

1. **多出來的群是否落在 CN 期望峰上（問題 2）**
   - 做法：對 20261208b 多切的每個多餘群，用其 SNV 的真值 HP CN 與群 CCF，照 CNAqc 公式（HP 版）算所有可能的期望 hVAF 峰；若群中心落在某峰的 ε 內，判為 CN 假群並併回。之後把這個判斷做成 haploclone 的合併規則（ε 用 purity 單位、先定好不再調，遵守 no-threshold-iteration）。
   - 需要：`autoexp/20261208b/run_bootcn_*` 結果與對應 diplosim 真值。
   - 第一步：Python 計算命中率（多餘群中有多少落在期望峰上）；不改 Rust。
2. **CN 峰值區分線性與分支（問題 4）**
   - 做法：兩個群若共享一個 subclonal CNA 位置，用 CNAqc 的線性／分支期望峰算兩種拓樸的 hVAF 似然，當成 `--pair-pool` 以外的另一種邊證據。
   - 需要：diplosim 含 subclonal CNA 的樹；haploclone 相容集合列表（`scoring-compatible-set`）。
   - 第一步：在真值上數「相容集合大於 1 的樹中，有多少棵在相關兩群間有 subclonal CNA 且該處 SNV ≥ 10 個」，決定這條證據的涵蓋率。
3. **真實資料先做峰值 QC 再估 ρ（問題 3）**
   - 做法：HCC1395 用 ASCAT CN＋purity，跑 CNAqc（R）或照公式自寫，只留通過的分段，再估 hVAF 的 ρ，和目前外給的 ρ 比。
   - 需要：`lab_report/hcc1395/2026-10-30_ascat_hcc1395_5khz` 的 ASCAT 結果、HCC1395 SNV 計數；R 環境（未確認是否已裝 CNAqc）。
   - 第一步：只算 1:1 與 2:0 分段的期望峰和實際峰差多少 purity 單位。

## 相關

- [T25](../T25_caravagna_mobster_2020/summary.md) MOBSTER：同一實驗室（Caravagna），VAF 峰值與中性尾。
- [T24](../T24_tarabichi_practical_guide_2021/summary.md)、[T23](../T23_liu_pipeline_variability_2020/summary.md)：上游呼叫偏差會移動 clone 數與 clonal／subclonal 切分，CNAqc 是檢查這種偏差的工具。
- [M24](../M24_hatchet_2020/summary.md) HATCHet：同樣用「是否解釋 SNV 的 VAF」檢查 CN [M24 L.71]。
- [M01](../M01_phyclone_2025/summary.md) PhyClone：吃 CN 與 purity 輸入，CNAqc 可當前置 QC。
