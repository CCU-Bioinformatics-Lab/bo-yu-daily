# 聯合分群移進 haploclone（Rust）：和 Python 版比對（2026-12-20）
**使用者：**「好，幫我用 Rust 移進 haploclone」。程式在 haploclone branch `joint-precluster-20261220`（worktree `/bip8_disk/boyu114/haploclone_joint`），選項都預設關閉。

`haploclone --pairs pairs.tsv --hp-data data_hp.tsv --segments segments.tsv run -i data_hp.tsv -o OUT --precluster-joint --precluster-joint-rule --own-hp-counts -d binomial`
（`--precluster-joint` 聯合分群；`--precluster-joint-rule` 10／01 不能同群，只限無讀錯；`--own-hp-counts`＋讀數配對權重 1＝聯合排樹）

## 結果（`summary.txt`，原 50＋新 50 棵 × 5 次，0 失敗）〔實測〕
| | Python | Rust | 群數相同 | 樹形相同 |
|---|---|---|---|---|
| 規則開 | 423／500（206＋217） | 423／500（204＋219） | 497／500 | 496／500 |
| 規則關 | 416／500（202＋214） | 416／500（201＋215） | 494／500 | 494／500 |

- 對錯不同：規則開 4 次（2 次變對、2 次變錯）、規則關 6 次（3、3）。檢查過的 5 個案例，前兩步的 LR 都相同；差別來自 bootstrap 亂數，p 剛好落在 1% 門檻兩側，或分不清的少數 SNV 分法不同。全部比對中，前兩步 LR 差 > 0.1 的有 26／2000（每次的隨機起點不同）。
- 5 次中至少 3 次正確：規則開，原 50 棵 43 → 42（42 號 3 → 2）、新 50 棵 44 → 44。
- `--own-hp-counts` 的表和原本 Python 產生的相同（檢查 332 次，0 次不同）。haploclone 完整測試 135 通過、0 失敗、1 略過。
- 速度（q4 的 39 號，單執行緒）：分群 Python 221 秒，Rust 67 秒（含極短的排樹），3.3 倍；bootstrap 可用 `--num-chains` 個執行緒，結果不受執行緒數影響（每個重複有自己的亂數流）。
- 限制：只接受 1+1、purity 1（否則報錯）；誤差參數固定為無讀錯。
