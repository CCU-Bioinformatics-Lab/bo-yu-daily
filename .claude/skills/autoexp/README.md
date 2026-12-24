# autoexp

讓 Claude Code 在一段時間內（例如一整夜）自主做研究迭代的 skill：自己發想、實驗、判斷、記錄，人只在開場定範圍、收尾看結果。

設計上盡量少規則，只補上實際跑過後發現 agent 自己會漏掉的事：
- 開場前把評估規則寫定，之後不偷換指標
- 區分「階段性限制」與「硬限制」，前者可以在條件達到時自己放寬
- 重要結論交給不帶 context 的 subagent 獨立驗證（自評會偏向正面）
- 規則、門檻由程式執行，不靠 agent 記得：`flow`（自動流程，`flow next` 告訴它下一步）、`gate`（登記與判定）、`hook`（工具執行前擋下走偏的動作）、`limits.conf`（所有數字門檻）
- 背景工作用 `job` 指令管理，看得出卡住的工作，不用 ps 比對字串
- 狀態都在檔案與 git，context 被壓縮也能接回來
- 內圈沿瓶頸做深，外圈定期依資料裡的「意外」選方向；選方向交給不讀紀錄的新 subagent，避免接著自己的思路越走越窄（語意收斂，見 Kong et al. 2026, *Nature Machine Intelligence*, arXiv 2605.17193）

## 本 fork（paulboul1013）

- 來源：`/big8_disk/pingting114/autoexp`，2026-12-08 複製（原 repo 的 git 歷史因權限無法 clone，從檔案重建）。
- **修改流程：** 只改本 repo（`/bip8_disk/boyu114/auto_exp`），commit 後執行 `./install.sh` 套用到 `main_work/.claude/skills/autoexp`；不要直接改專案裡那份。
- 和原版的差異：
  - 2026-12-09：trace 放 `run_*/<子目錄>/`，專案 `.gitignore` 忽略 `autoexp/*/run_*/*/`（`score/` 例外），commit 前查大檔。
  - 2026-12-09：開場讀專案知識庫（`research/findings.md`、`research/index.md`），README 模板加「已知背景」；外圈篩選時每個候選查知識庫並寫進方向卡（提方向的 subagent 仍不看知識庫）。
  - 2026-12-17：收尾加「歸檔」：實驗索引（本專案 `lab_report/autoexp/README.md`）加一列、列出專案外資料夾的路徑與大小、知識庫加一段；REVIEW 模板加對應兩行。
  - 2026-12-18：刪中間檔被權限擋下時不繞過，記路徑與大小交給使用者刪；安裝說明改為 `./install.sh`。
  - 2026-12-22：加強制關卡 `scripts/gate`，由 `job run` 執行（autoexp 20261221 的四個錯：輸入錯誤太晚發現且只繞過、22 個嘗試 16 個改同一個模型、規則觸發 0 次沒追查就判資訊上限、多個困難因素混在一起）。測試：`bash tests/test_gate.sh`。
    它擋的是疏漏，擋不了刻意繞過（直接用 bash 跑、把嘗試取名 `diag-`）；`gate audit` 會列出沒登記的工作供稽核。
    專案的 pre-commit 可加：commit `autoexp/<日期>/REVIEW.md` 時執行 `gate audit autoexp/<日期>`。

  - 2026-12-22：實驗與測試一律用 Rust（使用者決定，Python 太慢）。`job run`、`gate input` 擋下 Python／R／Perl／Julia，`gate audit` 檢查執行資料夾；例外只有畫圖與登記過的第三方工具。
    限制：看不到執行檔自己呼叫的程式，也看不懂用變數組出來的程式名稱（例如 `$PY x`，但 `x.py` 會被抓到）。關卡腳本本身仍是 Python（每次約 0.05 秒，不算實驗）。

  - 2026-12-22：探索線加「探勘」（使用者指出探索不夠廣；16 次執行只提過 129 篇論文中的 7–21 篇、122 個舊實驗中的 44 個）。`autoexp/sources.conf` 列來源，`gate sources` 看覆蓋與抽籤，`gate scout` 登記，`gate new` 沒探勘或探索線不到四分之一就擋。
    限制：「用過」是用名稱在紀錄裡有沒有出現來估，用編號或簡稱引用的會漏算；關卡只能確認有證據檔，不能確認看得夠不夠仔細。

  - 2026-12-24：依 prompt 稽核精簡。中間檔改成只列清單、由使用者刪（專案權限擋下所有刪除指令）；刪掉容忍差距 T 與地形 r（20261212～20261221 的 8 份 REVIEW 都寫 T 沒用到，其中 4 份也寫地形沒用到），
    「不要一次就判死」改用 PROTOCOL 的雜訊判斷；寫明本專案的進度檔是哪幾份；`install.sh` 不再複製 `prompt.md`（最初的設計提示，已過時）。

  - 2026-12-24：規則改由程式帶著走（使用者要求：照檢查出的 8 個問題修改、自動化、把限制與門檻做成 hook）。共用規則 `scripts/rules.py`，數字全在 `limits.conf`。
    **廣度**：外圈由 `gate outer` 登記，連敗 3 次、滿 3 小時或 3 條新意外沒做就擋主線；元件清單開場宣告，開跑後做過外圈才能加；探索線另計名額，題目可來自探勘、意外、外圈候選、跨次點子，成功用「升級」結案且下一個主線必須接手；`autoexp/ideas.tsv` 跨次點子，最多延後 2 次。
    **深度**：分數、採用門檻、p 值由逐單位結果表算，不手填；中間量必填，有進步的嘗試可以繼續往下挖、不計入同元件上限；`--parent` 記錄親代；小組單位只能淘汰；開場逐段換成真值，主線先打損失最大的一段。
    **開場防錯**：`flow measure` 一次量齊；輸入欄位加上真實誤差後分數垮掉就擋；`autoexp/blocked_params.conf` 擋下已更正的錯誤設定；採用前要贏過不看讀數的基線、跑過兩種對照、附獨立驗證。
    **hook**（`scripts/hook`，`install.sh` 寫進專案的 `.claude/settings.json`）：只在 `flow open` 到 `flow close` 之間、只對綁定的 session 生效；程式出錯時放行並記在 `gates/hook_errors.log`。
    限制：擋的是疏漏，刻意繞過（例如把實驗包進名稱無關的執行檔）看不出來；中間量、誤差大小、元件怎麼分仍靠 agent 判斷，程式只查有沒有做、數字對不對得上。

## 安裝

```bash
./install.sh <你的專案根目錄>   # 複製到 <專案>/.claude/skills/autoexp，並把 hook 併進 .claude/settings.json；不給參數就用腳本裡的預設專案
bash tests/test.sh             # 改過 scripts/ 就跑：在暫存的假專案裡從開場跑到收尾（約 15 秒）
```

調整門檻：改 `limits.conf` 後重裝。執行中要停用 hook：在 Claude Code 輸入列打 `! .claude/skills/autoexp/scripts/flow off`（恢復用 `flow resume`）。

## 過夜執行的前提（skill 管不到，要先設好）

- **權限不會跳確認**：專案的 `.claude/settings.local.json` 設 `"defaultMode": "bypassPermissions"`（或啟動時用對應的權限模式）。危險指令改用 PreToolUse hook 擋，不靠確認提示
- **hook 不回 ask**：bypassPermissions 下，hook 回 `permissionDecision: "ask"` 仍會停下來等人。回 ask 的 hook 要在 `$CLAUDE_PROJECT_DIR/autoexp/.unattended_until`（epoch 秒，開場時寫入）未過期時改回 `deny`：
  ```bash
  U="$CLAUDE_PROJECT_DIR/autoexp/.unattended_until"
  [ -f "$U" ] && [ "$(date +%s)" -lt "$(tr -dc 0-9 < "$U")" ] && DECISION=deny
  ```
  直接擋下（exit 2 或 deny）的 hook 不用改。把 `autoexp/.unattended_until`、`autoexp/.active` 加進 `.gitignore`
- **專案端的清單**：`autoexp/blocked_params.conf`（已更正的錯誤設定，`正則<TAB>訊息`）、`autoexp/ideas.tsv`（跨次點子，由 `gate` 維護）
- **探勘清單**：`autoexp/sources.conf`，每行 `<類別><TAB><路徑，可用 *>`；新增資料時補一行
- **Rust 工具鏈**：`cargo --version` 要能跑；專案的 `.gitignore` 要有 `target/`
- **會跳確認的工具加進 allow**：至少 `Monitor`、`ScheduleWakeup`
- **session 不會被關掉**：在 tmux／screen 裡開 Claude Code，SSH 斷線也不影響

## 使用

1. 在專案中輸入 `/autoexp`：agent 擬好範圍（README）與評估規則（PROTOCOL），只問截止時間、目標等必要的事；之後開 branch、打 tag
2. 開場完成後 agent 會自己啟動 `/loop`，之後不用再輸入任何指令，跑到截止或 token 用完為止
3. 回來看 `autoexp/<日期>/REVIEW.md`，決定要合併哪些成果

每次執行的紀錄放在專案的 `autoexp/<日期>/`（README、PROTOCOL、LOG、REVIEW、jobs/），屬於專案，不屬於本 repo。
