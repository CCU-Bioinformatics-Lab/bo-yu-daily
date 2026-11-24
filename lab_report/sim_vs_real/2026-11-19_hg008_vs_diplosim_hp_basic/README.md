# 1+1 區 SNV：真實 HG008 對 diplosim 的 HP 分配與計數特徵（2026-11-19）

問題：(1) 真實 1+1 區的 SNV 是否約一半在 HP1、一半在 HP2？(2) diplosim 產生的 SNV 計數，和真實 BAM 換算的計數接近，還是誇大？

真值來源：真實端沒有真值，是 HG008 ONT bulk 的觀測（`/bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv`，5,816 個 SNV，NIST 1+1 區，haplotag 後計數，來源 `../../hg008_tree/2026-11-13_hg008_bulk_rebuild/`）。模擬端：diplosim `--n-clones 3 --n-snv 5816 --coverage 54 --min-tumour-purity 1 --max-tumour-purity 1 --seed 1..5`，再跑 `tools/diplosim_to_haploclone.py`。讀長：ONT。用到的會議：2026-11-18（待辦 1、P3、P4）。

![真實 HG008 對 diplosim](hg008_vs_diplosim_hp.png)

## 結論〔實測〕

| 統計量 | 真實 HG008 ONT | diplosim（seed 1–5） | 判斷 |
|---|---|---|---|
| 判得出 HP 的 SNV 中 HP2 占比 | 0.500（2,432／2,428） | 0.490–0.507 | 一樣 |
| 每位點 HP1 read 占比平均（HP1＋HP2 ≥ 10） | 0.509 | 0.499–0.501 | 一樣 |
| 有 HP 標籤的 read | 77.2% | 100% | 模擬偏多 |
| 已 phase 的 alt read 在同一條 HP | 98.9% | 100% | 模擬略多 |
| 判不出 HP 的 SNV | 956（16.4%） | 0–157 | 模擬偏少 |
| 深度 VMR（Poisson＝1） | 4.66 | 1.01–1.03 | 真實起伏大 |
| 每位點 HP1 占比的 z 變異（binomial＝1） | 2.93 | 0.99–1.02 | 真實較散；真實有 171／4,909 個位點 ≥ 95% read 在同一條 HP（圖④兩端） |

- 能支持：1+1 區 SNV 約各半在兩條 HP；diplosim 的 HP 結構（各半、alt 只在一條 HP）和真實一致。
- 不能支持：每個 SNV 完全獨立（PRCGAP 7／8 株區段間變異大於隨機，`../../hp_snv_ratio/2026-11-06_prcgap_hap_snv_ratio/`）；演化樹正確（N3）；只有一株細胞株。
- 模擬比真實乾淨：每條 read 都有 HP、深度與 HP 分配起伏小。這些是刻意不模擬的觀測限制（N1），所以模擬中 HP 帶來的資訊是真實的上限。圖④兩端的位點原因未查（可能是 1+1 標註不準或定位問題）〔推論〕。
- VAF 分布不比較：它依樹形與 clone 比例而變，用 HG008 對它會過擬合。

## 重現

```
python3 make_figure.py /bip8_disk/boyu114/hg008_haploclone/input/data_hp.tsv <SIM_DIR> hg008_vs_diplosim_hp.png
```
`SIM_DIR` 內放 `in1..in5/data_hp.tsv`（指令見上）。模擬輸出放在 scratchpad，不進 repo；重跑幾秒。

## 假設對照圖（文獻 × HG008）

![diplosim 假設對照](assumptions_scorecard.png)

`python3 make_scorecard.py assumptions_scorecard.png`。數字固定寫在腳本裡並附來源；空心點是只有 subagent 讀過、主 agent 未核對的文獻值。文獻整理見 `../../../research/literature/surveys/sim_standards_2026-11-19/summary.md`。② 的 Dirichlet(1) 期望值是 4 群排序後的期望（最大群 = (1+1/2+1/3+1/4)/4）；HG008 是 119 顆單細胞的 4 個互斥群（`../../hg008_tree/2026-11-07_hg008_sc_check/`）。
