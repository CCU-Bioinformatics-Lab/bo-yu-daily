（子代理原文，diplosim branch `badreads-20261214` 9dd931a，2026-12-14；主代理未改寫）

## diplosim 加入壞 read 模型：完成

功能已做完，50 個測試全過。F = 0 時輸出和舊版逐位元相同，F = 0.07 一次模擬約 0.1 s。

**Commit 與 binary**
- branch `badreads-20261214`，worktree 在 `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_bad`。
- 由 `reads-20261214` 0e3cdde 開出，新 commit 是 `9dd931a`，訊息沒有 co-author 行。未合併到 main，未 push。
- binary：`/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_bad`，md5 `2d6b667b9eb41a906589dd27e100a60c`。

**運作方式**
- 新旗標：`--bad-read-frac F`（預設 0，即關閉）、`--bad-read-alt-to-ref A`、`--bad-read-ref-to-alt B`、`--drop-bad-reads`。
- 每條 read 以機率 F 標為壞 read，用獨立的 RNG stream 17。壞 read 上每個 SNV 都用 A/B，好 read 用 `--read-alt-to-ref` / `--read-ref-to-alt`，鹼基錯誤沿用 stream 15。
- F > 0 時進入「完整模式」：
  - 只蓋到 1 個 SNV 的 read 也保留。
  - 一條 HP H 的 read 也會列出它蓋到的另一條 HP 的 SNV（真值是 ref，一樣會讀錯）。
  - `<out>.tsv` 的 HP*_REF/ALT、REF_COUNT、VAR_COUNT、DEPTH 改成由這些 read 依觀測到的 HP 標籤加總。原本的計數抽樣（stream 7 讀錯、stream 6 HP 錯標）被取代；假 SNV（artefact）照舊由 stream 6 產生。
  - 因此計數表、`_pairs.tsv`、`_sv_pairs.tsv`、`_read_patterns.tsv` 都來自同一批 read。
- `_read_patterns.tsv` 在 F > 0 時寫出每條蓋到至少 1 個被呼叫標記的 read，多兩欄：`OTHER_HP_SNVS`（另一條 HP 的 SNV）和 `bad`（0/1）。`truth/read_patterns.tsv` 也有這兩欄。`_info.tsv` 多記 bad_read_*、n_reads、n_bad_reads。
- `--drop-bad-reads` 從所有輸出移除壞 read；剩下的 read 和不濾時的好 read 逐條相同。
- 以下情況會直接報錯：F > 0 但沒加 `--read-patterns`；F > 0 搭配 `--pair-read-error` 或 `--hp-rho`；加了 `--drop-bad-reads` 但 F = 0。
- 現有的 `/bip8_disk/boyu114/main_work/tools/diplosim_to_haploclone.py` 可以直接轉換輸出（它的 REF = HP1+HP2 檢查成立），所以沒有另寫 convert_bad.py。
- DECISIONS.md 已加 2026-12-14c 列，`--help` 已更新。

**測試結果**
- `cargo test --release`：50 個全過（原有 45 個，新增 5 個）。
- **F = 0 逐位元相同：** 用你指定的參數，和 `bin/diplosim_reads`（md5 01997ff7…）比對 3 個 seed，加不加 `--read-patterns` 都相同。用 `diff -r` 確認過，測試裡也用 FNV 雜湊鎖住。
- **各類 read 的錯誤率在 4 SD 內：** seed 1 實測：

| read 類別 | alt→ref | ref→alt |
|---|---|---|
| 好 read | 0.0134 | 0.0031 |
| 壞 read | 0.203 | 0.057 |

  - 壞 read 比例 0.071。
  - 改錯誤率時，read 本身和 bad 標記都不變。
  - 1+1 時平均深度和 coverage 差在 ±2% 以內。
- **一致性：**
  - 從 patterns 加總出的每個 SNV 各 HP 計數等於 `<out>.tsv`。
  - patterns 裡的同讀數配對等於 `_pairs.tsv` 和 `_sv_pairs.tsv`。
  - 測了 3 組：基本參數＋SV；CN＋WGD＋純度 0.6＋SV＋HP 錯標＋`--keep-zero-alt`；加 `--drop-bad-reads`。
- **`--drop-bad-reads`：** 只剩好 read，深度約為原本的 93%。

**範例指令**
```
/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_bad --n-clones 4 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.014 --read-ref-to-alt 0.003 --read-patterns --bad-read-frac 0.07 --bad-read-alt-to-ref 0.20 --bad-read-ref-to-alt 0.05 [--drop-bad-reads] --seed 1 --out OUT
```

**執行時間**：3 個 seed 各 0.09–0.10 s，記憶體約 11 MB，不需要優化。

**限制**
- F > 0 時，深度是每條 HP coverage/2 × 拷貝數，不再除以平均拷貝數正規化。1+1 時和舊版相同，有 CN 時會不同。
- F > 0 不支援 `--hp-rho`。
- `_sv.tsv` 的 SV 支持數仍是另外抽樣，SV 支持也不會讀錯。
- 壞 read 只改鹼基錯誤率，不改 HP 錯標率，也不模擬 read 斷裂。
- A、B 預設是 0：這兩個值只來自 HG008 一個資料集，照專案原則不設成預設，HG008 的數值寫在 `--help` 裡。
- read 長度固定；起點在染色體開頭附近時可以是負數（舊行為，沒有改）。

**留下的檔案**（照規則沒有刪）
- `/bip8_disk/boyu114/autoexp_20261214_data/bad_tmp/` 底下有 old_s*、new_s*、bad_s1、drop_s1、fin_*、*_hc 輸出目錄，以及 `hashes.rs`（產生測試用雜湊的中間檔）。
- 新的 worktree `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_bad`，含 `target/`。
