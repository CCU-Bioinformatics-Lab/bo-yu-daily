（子代理原文，diplosim branch `reads-20261214`：逐 read 型樣＋SV 連結＋讀錯，2026-12-14；主代理未改寫）

## 結果
`reads-20261214` branch 做完了，`cargo test --release` 45 個全過。`--read-patterns` 不開時，輸出和 `read-error-20261214` 逐位元相同。

**位置與 commit：** worktree 在 `/bip8_disk/boyu114/autoexp_20261214_data/src/diplosim_reads`，branch 從 d058c8d 開出。沒有 merge 進 main，沒有 push，commit 裡沒有 Claude co-author。
- `782687c`：合併 `sv-link-20261213b`。
  - 衝突在 params、output、pairs、DECISIONS，兩邊都保留。
  - `pairs::read_errors` 改成兩側可以給不同錯誤率（`read_errors_sides`）。
  - `--read-alt-to-ref` / `--read-ref-to-alt` 現在也套在 `_sv_pairs.tsv` 的 SNV 那一側，用 stream 13。SV 支持不是鹼基，所以不翻。
  - `--pair-read-error` 在 SV pair 上照舊（stream 12），抽法逐位元不變。
- `0e3cdde`：新增 `--read-patterns`（新檔 `src/reads.rs`）。`--help` 的說明和 DECISIONS 2026-12-14b 列都已加上。

**亂數 stream：** 6 noise、7 計數表讀錯、8 pair 讀錯、10–12 SV、13 SV–SNV 讀錯、14 read 本身、15 read 讀錯、16 HP 錯標，各功能一條。

## patterns 怎麼產生
- 原本的 pair 表是每對 SNV 各自抽計數，不是模擬 read，所以照指示在旗標後改成顯式模擬 read。
- 每條染色體、每個 HP，read 起點是 Poisson 過程，速率為每 bp coverage/2/L。read 長度固定 L，只抽會蓋到標記（SNV 或 SV）的起點。
- 每條 read 來自一個細胞：依「clone 比例 × 該 clone 在這條染色體標記上的最大 HP 拷貝數」抽，再以「read 上最小拷貝數 / 最大拷貝數」決定留不留（thinning）。1+1 時全部留下。
- read 上每個 SNV／SV 為 alt 的機率是「突變拷貝 / HP 拷貝」。接著套讀錯（只動 SNV；有 `--pair-read-error` 時改用它，只做 alt→ref），再依 noise profile 的錯標率翻觀測 HP。
- `_pairs.tsv` 和 `_sv_pairs.tsv` 改由這批 read 的所有同讀數配對計數。列集合和舊法相同，0 計數的列也保留。
- `<out>_read_patterns.tsv` 的欄位：READ_ID、CHR、START、END、HP（觀測）、SNVS（`VAR_POS:0/1`，讀錯後）、SVS（`SV_ID:0/1` 或 `.`）。只列蓋到至少 2 個標記（被呼叫的 SNV 加 SV）的 read。
- 另外寫 `truth/read_patterns.tsv`：細胞 clone、真 HP、無錯等位。

## 測試
新增 5 個測試：
- **(a)** 旗標關時，用你給的典型參數跑 seed 1–3，所有輸出檔的 FNV 雜湊都和 read-error binary（md5 9a9184d6…）相同。
- **(b)** 由 patterns 檔算出的所有同讀數配對，逐列等於 `_pairs.tsv` 與 `_sv_pairs.tsv`。測了兩組：典型參數加 SV；CN 加 WGD 加 purity 0.6 加 `--keep-zero-alt` 加 `--pair-read-error`。
- **(c)** patterns 裡每 read 每 SNV 的 alt→ref 與 ref→alt 率，都在旗標值的 4 個標準差內；改錯誤率時 read 本身不變。
- 1+1 時跨讀數總量約等於 cov/2·(L−d)/L，誤差在 ±3% 內。
- SV–SNV 讀錯只動 SNV 側。

**另外手動比對：** 開 `--n-sv`、不開新旗標時，和 `sv-link-20261213b` binary 逐位元相同（3 seed × 3 組參數）。

## binary
`/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_reads`，md5 `01997ff7edda5b006debca14ae0ce550`

範例：
```
/bip8_disk/boyu114/autoexp_20261214_data/bin/diplosim_reads --n-clones 4 --n-snv 1000 --coverage 40 --min-tumour-purity 1.0 --max-tumour-purity 1.0 --read-length 36000 --snvs-per-mb 5.3 --noise-profile ont --artifact-frac 0 --read-alt-to-ref 0.026 --read-ref-to-alt 0.006 --n-sv 30 --read-patterns --seed 1 --out OUT
python3 /bip8_disk/boyu114/main_work/autoexp/20261214/sv/convert_reads.py OUT OUT_HC
```

## 轉換器
新檔 `/bip8_disk/boyu114/main_work/autoexp/20261214/sv/convert_reads.py`，原工具沒動（md5 18e9d15f…）。
- 原工具是唯讀，複製過來也是唯讀，所以對這份新檔加了 `chmod u+w`。
- 多寫 `read_patterns.tsv`（欄位 read_id、chr、start、end、hp、snvs、svs；`m<VAR_POS>:0/1`、`sv<ID>:0/1`）和 `sv_pairs.tsv`（欄位 sv_id、mutation_id、hap、dist、n11–n00）。
- 不在 data_hp.tsv 的 SNV 會被丟掉；剩不到 2 個標記的 read 也丟掉。
- 用一次模擬輸出跑過，結果正常。

## 限制
- read 長度固定，沒有長度分布。
- read 只列自己真 HP 上的標記，另一 HP 的 SNV 在 read 上應顯示 ref，但沒有列出。
- 拷貝數用 read 上最小拷貝數近似，不標拷貝。和 `--pair-copy-reads` 同用會報錯。
- 計數表（`<name>.tsv`）仍是另一次獨立抽樣，和 patterns 不是同一批 read。
- 錯標只改 patterns 的 HP 欄，pair 表不分 HP 標籤。
- 假 SNV 不會出現在 read 上。
- 旗標開時 pair 表數值和舊法不同，這是預期的。

## 留下的檔案（沒有刪）
- 新 worktree `diplosim_reads`，連同它的 `target/`。
- scratchpad `/tmp/claude-1024/s/499994101391/scratchpad/` 底下：t1、old1-3、new1-3、sva1-9、svb1-9、big11、big3、conv1-3、svlink、svlink_target（這兩個是為了比對而建的 sv-link binary）。
- 測試在系統暫存目錄建的資料夾，測試結束時都會自己刪掉。
