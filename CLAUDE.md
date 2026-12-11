# CLAUDE.md

研究：用模擬器 diplosim 產生帶 HP1／HP2 的 long read bulk 腫瘤資料與真值演化樹，測試 long read 的特徵（不限定序平台；HP 分相只是其中一種，另有同讀數共現、分相拷貝數、SV 與 SNV 同讀數、甲基化等）能否改善樹重建（haploclone）。舊版規則全文備份在 `docs/claude_md_backup_2026-12-08.md`，只當背景參考，不是限制（使用者 2026-12-08）。Claude 自行判斷、直接動手。

## 去哪裡找

研究知識庫入口是 `research/index.md`。

| 要找 | 先看 |
|---|---|
| 資料路徑（BAM、CRAM、VCF、HG008） | `docs/index.md` |
| 某個研究問題目前知道什麼 | `research/findings.md` |
| 實驗結論與狀態 | `lab_report/INDEX.md` |
| 腳本與主流程指令 | `tools/README.md` |
| 會議需求、決議、待辦 | `meeting_record/index.md` → 最新一次 `_summary.md` |
| 模擬器 diplosim | `diplosim/`（獨立 repo，GitHub private `paulboul1013/diplosim`）；`diplosim/DECISIONS.md`；測試 `cd diplosim && cargo test` |
| 樹重建 haploclone | `/bip8_disk/boyu114/haploclone/`（獨立 repo，GitHub private `paulboul1013/haploclone`）；`docs/PORTING.md`、`docs/decisions.tsv` |
| autoexp skill 原始檔 | `/bip8_disk/boyu114/auto_exp/`（獨立 repo，GitHub `paulboul1013/auto_exp`）；改那份、commit 後跑 `./install.sh` 套用到 `.claude/skills/autoexp`，不直接改專案裡那份 |
| 投影片 | `report/` |

## 硬規則（只有這些）

- **repo 是公開的**（GitHub `CCU-Bioinformatics-Lab/bo-yu-daily`）。不要 commit 論文 PDF、論文全文、論文補充表格、金鑰或個人資料；`.gitignore` 已擋 `research/**/*.pdf`、`*.xlsx`、`research/literature/papers/*/fulltext.md` 與 `lab_report` 的大型輸出。只在使用者要求時 commit 或 push。
- **投影片與 artifact 發佈：** 原始檔放 `report/<簡報名稱>/`，做法照 `report/report_rule.md`。本地改完、過了 `tools/check_slides.py`，立刻發佈，不問「要發佈嗎」。發佈失敗（版本衝突、錯誤）就照錯誤訊息修正再發佈，直到成功。被權限檢查擋下時，告訴使用者「本地已改、線上未更新」，請使用者核准；不要繞過權限。留言串等發佈成功後才標「已解決」。
