# CLAUDE.md

研究總目標：從定序資料更準確地還原腫瘤的演化歷史，包括有幾個 clone、各佔多少細胞、突變的先後與親緣關係，並弄清楚哪些資訊在什麼條件下有用、極限在哪裡。

- 主軸是 long read 帶來的額外資訊，例如 HP 分相、同讀數共現、分相拷貝數、SV、甲基化；這些是例子，不是範圍。不限定序平台，也可以和 short read、單細胞資料比較或結合。
- 模擬和真實資料都用：模擬有真值，用來量準確度；真實資料用來確認結論是否成立。
- 開發新方法、改進現有工具、找出資訊極限都算成果，沒有改善的結果也要記錄。
- 目前主要工具是 diplosim（模擬）和 haploclone（重建），可以換，也可以加別的。

目前階段的重點看最新一次會議紀錄和 `research/findings.md`，那不是對總目標的限制。Claude 自行判斷、直接動手。

## 去哪裡找

- 研究問題目前知道什麼：`research/findings.md`；論文與調查：`research/index.md`
- 實驗結論與狀態：`lab_report/INDEX.md`
- 資料路徑（BAM、CRAM、VCF、HG008）：`docs/index.md`。大型公開資料先查這裡有沒有共用副本，因為重複下載會用完 server 硬碟
- 會議需求、決議、待辦：`meeting_record/index.md` → 最新一次 `_summary.md`
- 腳本與主流程指令：`tools/README.md`

## 獨立的 repo（各自 commit，不進 main_work）

- diplosim：`diplosim/`，被本 repo 的 `.gitignore` 忽略；設計決定以 `diplosim/DECISIONS.md` 為準；測試 `cd diplosim && cargo test`
- haploclone：`/bip8_disk/boyu114/haploclone/`；決定記在 `docs/decisions.tsv`
- autoexp skill：改 `/bip8_disk/boyu114/auto_exp/`，commit 後跑 `./install.sh`。不直接改 `.claude/skills/autoexp`，因為下次安裝會蓋掉

## 規則

- 只在使用者要求時 commit 或 push，因為本 repo 是公開的（`CCU-Bioinformatics-Lab/bo-yu-daily`），push 就等於發表。例外：`/autoexp` 執行期間在自己的 branch 上每步 commit，但不 push。
- 不 commit 論文 PDF、論文全文、論文補充表格、金鑰或個人資料，因為公開後收不回來。
- 投影片放 `report/<簡報名稱>/`，做法照 `report/report_rule.md`。過了 `tools/check_slides.py` 就直接發佈，不用問，因為使用者看的是線上版；失敗就照錯誤訊息修正再發佈，直到成功。
- 發佈被權限擋下時不要繞過，告訴使用者「本地已改、線上未更新」並請使用者核准。留言串等發佈成功後才標「已解決」。
