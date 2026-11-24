# diplosim 照 HG008 設定：模擬樹哪裡像 HG008、哪裡不像（2026-11-24，已被 11-23 方案 C 取代）

**更正（同日）：** 這份只跑 20 個 seed，結論「subclone SNV 分配相反」說過頭。`../2026-11-23_hg008_params_diplosim/` 方案 C 已跑 10,000 個 seed：subclone SNV 數每次隨機切段，用事先定好的規則挑得到 SNV 71／5／4、CCF 0.93／0.41／0.21 的 seed 5825（HG008 72／5／2）。投影片第 20、21 頁改用 11-23 的結果；本份只保留作紀錄。

**結論：** 照 HG008 設定 4 群、3,988 個 SNV、main clone 比例 96.4% 後，20 棵中 7 棵是直線樹；最像的一棵（seed 15）CCF 是 1.0／0.96／0.50／0.17，HG008 是 1.0／0.93／0.40／0.13，接近。但 main clone 以外的 SNV 分配相反：HG008 是 136／5／2（幾乎都在 clone 2），模擬是 8／39／96。〔實測〕

真值來源：模擬（diplosim，branch `diplosim-v1`）。讀長：diplosim 直接產生 ref／alt 計數（含 HP），不產生 read。輸入：無。生成方法：見「重跑」。使用者問題（2026-11-24）：投影片第 20 頁右邊換成接近 HG008 的模擬樹，看演化樹模擬得好不好。用到的會議：2026-11-18（主軸第 1 項：模擬器和真實資料怎麼比）。

## 做法（規則在看結果前寫在 `tools/diplosim_hg008_like_pick.py` 檔頭）

1. `diplosim --n-clones 4 --n-snv 3988 --prop-truncal-snvs 0.964 --coverage 40 --min-tumour-purity 1 --max-tumour-purity 1 --seed 1..20`。3,988＝HG008 1+1 區畫在參考樹上的 SNV（3,845＋136＋5＋2）；0.964＝3,845／3,988。其餘 diplosim 預設（只有 SNV、HP 各 50%）。
2. 只留直線樹；以 subclone CCF 和 HG008（0.93、0.40、0.13，帶各層的單細胞比例）的絕對差總和最小者為準。

## 結果〔實測〕`tables/seeds.tsv`、`tables/picked.tsv`

| | HG008（1+1 區） | 模擬 seed 15 |
|---|---|---|
| 樹形 | 4 群直線 | 4 群直線（20 棵中 7 棵直線） |
| CCF | 1.0／0.93／0.40／0.13 | 1.0／0.964／0.495／0.173 |
| main clone SNV | 3,845（96.4%） | 3,845（96.4%，設定值） |
| subclone SNV | 136／5／2 | 8／39／96 |
| HP1／HP2（main clone） | 1,746／1,676（另 423 未知） | 1,943／1,902 |
| HP1／HP2（clone 2） | 37／78（另 21 未知） | 5／3 |

## 能證明什麼、不能證明什麼

- 能：diplosim 能產生和 HG008 同樣樹形、相近 CCF 的樹；但在同樣總數下，SNV 分到各 subclone 的方式和 HG008 不同（模擬偏向後面的 subclone）。
- 不能：樹形、群數、main clone 比例是照 HG008 設定的，CCF 相近的那棵是 20 棵中挑出來的，所以「像」不代表模擬器自然會產生這種樹。只比一個細胞株、一棵挑選的樹。HG008 是細胞株，不是病人腫瘤。

## 這個結果會改變什麼決定

可能影響「模擬器怎麼驗證」（11-18 第 1 項）：subclone 之間的 SNV 分配是 diplosim 和真實資料不一致的一項，可以列入比較指標。是否要改模擬器的分配方式，要先查相關假說，帶到週會（M1、N2）。

## 重跑

```bash
cd diplosim && cargo build --release
for s in $(seq 1 20); do ./target/release/diplosim --n-clones 4 --n-snv 3988 --prop-truncal-snvs 0.964 --coverage 40 \
  --min-tumour-purity 1 --max-tumour-purity 1 --seed $s --out ../../lab_report/sim_vs_real/2026-11-24_diplosim_hg008_like/runs/seed$s; done
cd .. && python3 -I tools/diplosim_hg008_like_pick.py lab_report/sim_vs_real/2026-11-24_diplosim_hg008_like/runs lab_report/sim_vs_real/2026-11-24_diplosim_hg008_like/tables
```
