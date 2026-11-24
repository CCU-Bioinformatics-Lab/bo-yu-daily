# diplosim 每個假設有沒有文獻根據（2026-11-19）

問題（使用者 11-19）：有沒有論文能同時證明 diplosim 的標準：bulk 定序計數該長怎樣、clone 群與演化樹拓樸怎麼產生才有根據？
做法：4 個 subagent（F 計數模型、G 樹拓樸、H clone 比例與枝長、I benchmark 標準），原始報告在 `subagent_reports/`（AI 摘要，不算證據）。標〔核對〕的是主 agent 回原文或程式確認過的。用到的會議：11-18（待辦 1、P3、P4、P7）。

## 結論

1. **沒有一篇論文能整套證明 diplosim 的標準，領域裡也還沒有公認標準。** Lai 2024 回顧 51 個腫瘤模擬器，建議第 1 條就是需要標準化 protocol（I §2，arXiv 2402.09599）。所以能做的是：每個假設各自交代來源，並寫出已知缺口。
2. **diplosim 的每個假設都是「同領域常見做法」，不是「已用真實資料驗證」。** 這和其他模擬器一樣（PhyloWGS、CONIPHER、Pairtree）。
3. **最重要的風險是 inverse crime：** 模擬用 binomial 產生計數，haploclone 的 HP 模式也只用 binomial 擬合〔核對〕`haploclone/rust/src/main.rs:447-448`（a1/a2 只支援 `-d binomial`）。真實資料比 binomial 散（HG008 HP read 分配 2.93×、深度 VMR 4.66〔核對〕`../../../../lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/`），所以模擬驗證可能高估 haploclone 在真實資料上的表現（P3）。

## 逐項對照

| diplosim 假設 | 程式 | 文獻根據 | 和真實資料的關係 | 缺口 |
|---|---|---|---|---|
| 深度 ~ Poisson | `sequencing.rs` | 常見做法：PhyloWGS 模擬、CONIPHER、Pairtree（深度固定）（F §1） | 真實 long read 也不是 Poisson：T2T-CHM13 HiFi VMR 1.42、ONT 2.48（F，未核對）；HG008 4.66〔核對〕 | 偏乾淨；屬觀測面（N1） |
| alt ~ Binomial | `sequencing.rs` | 同上；PyClone-VI、PCAWG、TRACERx 也用 binomial 擬合（F §3） | short read 估的 overdispersion 小（Williams 2018 換算 1.0–1.56×；Heinrich 2012 1.4×，F，未核對）；long read 的 ρ 在搜尋範圍內沒找到 | **inverse crime**（見結論 3） |
| 樹形：Yule 式二分＋隨機剪葉，每節點 ≤ 2 子 | `topology.rs:57-112` | CONIPHER 原文理由是組合學：「every tree with n nodes can be equivalently expanded and refined into a full binary tree」〔核對〕Frankell 2023 Methods（PMC10115649，引 El-Kebir 2015）。不是生物學依據 | 3 群時 linear 68%、分岔 32%〔核對：diplosim 本體 300 seed，205／95〕。單細胞 AML 123 人 55% linear（Morita 2020，G，**全文下載失敗，未核對**）。PCAWG 兄弟／祖孫比 3.11（背景） | 產生不出 ≥ 3 子的節點；但 3 群時這不排除任何樹形（需 ≥ 4 群） |
| clone 數（使用者固定 3） | 參數 | clone 數依解析度而定：Minussi 2021 TNBC 3–5 superclone、7–22 subclone（G、H，未核對） | 3 群約在 superclone 層級 | 沒有「正確」clone 數 |
| clone 比例 ~ Dirichlet(1)，全部存在 | `sequencing.rs:59-66` | 搜尋範圍內沒找到支持或否定的比例分布（H §1）。Pairtree 用 Dirichlet(α)〔核對〕`pearsim/simulator.py:49`，理由是可解析性，不是擬合真實 | Dirichlet(1)、3 群時約 10% clone < 0.05（H，推論）→ 60× 下多半測不到 | 這部分群數找回失敗不該算方法的錯 |
| truncal 比例固定 0.5 | `params.rs:16` | CONIPHER 的批次模擬從病人摘要表抽（只取 < 0.90）〔核對〕`TRACERx_simulation_tool/src/make_simulation.py:90-92`，附帶的 `TRACERx_data.tsv` 是 2024-01-08 換上的真實 TRACERx 資料（README:48 的「randomly simulated dataset」沒更新；2026-11-21 更正，見 `../truncal_fraction_2026-11-21/summary.md`），H 報告算的中位數 0.69 可以用；0.5 是 `simulate.py` 預設 | HG008 8 株 0.62；Laks 2019 OV2295 28%（H，未核對）→ 隨取樣設計變 | 不是常數 |
| 枝長：subclonal SNV 隨機切段，和位置、clone 大小無關 | `evolution.rs:255-285` | 搜尋範圍內沒找到支持或否定（H §9）；Petljak 2019：姊妹株 APOBEC 突變量差 > 100 倍（H，未核對） | HG008 末端枝 CV 落在第 1.2 百分位〔核對，11-07〕 | 已有一個不一致例子 |
| 沒有 neutral tail | — | MOBSTER、Williams 2016／2018：每個 clone 有 1/f 低 VAF 尾巴，約 100× 才測得到（H §10，未核對） | 60× 下影響可能小 | 群數找回可能偏樂觀 |
| HP 50% 獨立 | `hp.rs` | 見 `../sim_validation_methods_2026-11-18/`、`lab_report/sim_vs_real/2026-11-19_hg008_vs_diplosim_hp_basic/` | 平均一致；PRCGAP 區段間變異偏大 | 原因未查 |

## 一般準則能怎麼用（I 報告，未逐篇核對）

- Morris 2019 ADEMP：事先寫好目的、資料生成機制、估計目標、方法、指標；用多個生成機制；報告 Monte Carlo SE。
- Weber 2019、Crowell 2023：用經驗摘要統計量比較模擬與真實。Crowell 2023 也發現「最像真實的模擬器，方法排名反而和真實不一致」→ 支持 N3、P3（未核對原文）。
- Boulesteix 2013 中立性：diplosim 和 haploclone 同一作者，應寫成「新方法的示範」，不寫成中立比較。

## 下一步候選（依 M1 帶到週會，未實作）

1. 不改程式：在報告逐項寫上表的來源與缺口（成本最低）。
2. inverse crime：(a) haploclone 加 beta-binomial 的 HP 模式；(b) 模擬端加 overdispersion（牽涉 N1 與 11-06 移除 `depth_dispersion` 的決定）；(c) 不改，只把模擬結果寫成上限。
3. 樹形：按樹形分開報告重建結果（3 群只有 linear、分岔兩種）。
