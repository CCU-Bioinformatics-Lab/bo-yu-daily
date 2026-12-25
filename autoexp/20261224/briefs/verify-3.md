# 獨立驗證：保留組 hold2、hold3 的數字與資料

你沒有參與這個實驗。請從檔案重算，並找錯。專案根目錄 `/bip8_disk/boyu114/main_work`，實驗資料夾 `autoexp/20261224`（下稱 O），資料在 `/bip8_disk/boyu114/autoexp_runs/data/autoexp_20261224`（下稱 D）。

## 背景（只有事實）
- 每棵樹是 `D/<組>/s<seed>/in/`：`truth_tree.tsv`（真樹與 CCF）、`truth.tsv`（每個 SNV 屬於哪個 clone；若有第 5 欄或尾巴標記，那些 SNV 不屬於任何 clone）、`data_hp.tsv`（讀數）、`reads.tsv`（一條 read 蓋到多個 SNV 的樣式）、`found.tsv`（第一段定序的深度，有的組才有）
- 方法的答案在 `D/<組>/s<seed>/<做法>/`：`clusters.tsv`、`tree.tsv`、`post.tsv`。做法 `now`＝現有方法，`F`、`L3b`＝新方法
- 評分：答案的群數等於真值群數才算對。正式真值接受「清單裡 ≥ 5 個 SNV 的 clone 數」或「≥ 1 個 SNV 的 clone 數」其中一個。評分程式在 `O/exp/src/score.rs`、`O/exp/src/bin/{score,truths,pair}.rs`
- 工作紀錄：`O/jobs/aud-hold-hold2-A01.log`、`O/jobs/aud-hold-hold3-A01.log`

## 要做的事
1. **自己寫一支 Rust 小程式**（不要用或抄 `O/exp` 的評分函式）重算群數對、最多差一群、和現有方法的配對好壞數：hold2 的六組（做法 `F`）、`hold3.tm3.off`、`hold3.tm3.on`、`hold3.t5m3.on`（做法 `now`、`L3b`）。和上面兩個 log 比，列出不一致
2. **查 hold3 資料對不對**：`hold3.tm3.on/.off` 是由 `O/exp/src/bin/probe.rs` 從 `hold3.pe4` 做出來的。確認：on、off 是同一批樹；留下的 SNV 在自己 HP 上都 ≥ 3 條突變 read；`reads.tsv` 和 `data_hp.tsv` 的數字對得起來；同一個 SNV 在所有檔案的位置一致；尾巴 SNV 有沒有從任何方法讀得到的檔案洩漏（例如編號、順序）
3. **查方法有沒有看到真值**：`O/exp/src/{mix,smc}.rs`、`O/exp/src/bin/bayes.rs`；現有方法的入口 `O/exp/src/bin/now.rs`（如果有）
4. **查對照公不公平**：hold3 上新方法知道「至少 3 條才收」（`--min-seen 3`），現有方法知不知道？新方法的群數上下限、先驗有沒有偏向 3–5 群
5. 讀 `O/REVIEW.md` 的「結果」「主張表」「審查與補充實驗」「誠信稽核」，抽查至少 25 個數字，對回 log 或結果檔；列出對不上的

## 規則
- 只讀 `/bip8_disk/boyu114/`；不要對 `/`、家目錄或整個磁碟下 `find`。不刪檔、不改既有檔案、不 commit、不下載
- 程式一律 Rust，放 `/bip8_disk/boyu114/main_work/autoexp/20261224/verify_3/work/`；不用 Python。最多用 8 個執行緒
- 每個指令控制在 1 分鐘內。整件事 25 分鐘內交回
- 如果某個指令被 hook 或權限擋下，照訊息的做法改，不要繞過

## 回報
用繁體中文，結論先講。依嚴重程度列：錯誤（附檔案與行號或 seed）、可疑、確認無誤。數字附分母。報告直接寫在最後的回覆裡，不要另外寫報告檔。
