# HP 預先分群工具（原型，autoexp 2026-12-08）

用途：把 long read bulk 的 SNV 依「自己那條 HP 的 VAF」分群，輸出 haploclone 的 cluster file，再列出所有和資料相容的樹形。

## 指令（從 repo 根目錄；不要加 `python3 -I`，否則讀不到 numpy、會退回慢版）
```
python3 autoexp/20261208/hp_precluster.py --zero-trunc --restarts 5 IN/data_hp.tsv OUT/clusters.tsv
python3 autoexp/20261208/feasible_trees.py IN/data_hp.tsv OUT/clusters.tsv          # 列出相容樹形
haploclone run -i IN/data.tsv -c OUT/clusters.tsv -o RUN -d binomial -b 1000 -n 30000 --num-chains 8 --seed 1
haploclone map -i RUN -o RUN_map.tsv -t RUN_map.nwk                                   # 需要單一樹時
```

## 做法
1. 每個 SNV 取自己那條 HP 的 alt／depth（1+1、purity 1 時期望值＝CCF）。
2. 自己 HP 上 alt＝0 的 SNV 不參與擬合（零截斷 binomial），擬合後再指派。
3. K＝1…8 各跑 EM（分位數起點＋不重複值分位數＋5 個固定亂數起點，取最高似然），用 BIC 選 K。
4. 相容樹形：以最大 CCF 的群為根，每個節點的子節點 CCF 和 ≤ 自己 CCF＋2 SE。

## 前提與限制
- 只處理 1+1、已知 purity 1；有 CNA 或 purity < 1 時，hVAF 期望值不再等於 CCF，要先改第 1 步。
- 只有一個 bulk sample。
- `--aic`、`--icl` 是試過但沒採用的選項（見 LOG 嘗試 5、12）。
