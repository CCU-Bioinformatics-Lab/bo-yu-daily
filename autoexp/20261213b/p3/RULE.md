# P3 規則（計算前寫定，2026-12-14）

**問題：** HG008 ONT 的鹼基品質 BQ<20 遮罩，能不能把 L111（bulk CCF 約 0.97）從主幹分出來？

**遮罩：** 在某個 SNV 位點上，如果這條 read 在該位點的鹼基 BQ<20，就丟掉這條 read 在這個位點的觀測。不加其他篩選：MAPQ≥20、去掉 secondary／supplementary／dup，HP 判定規則照舊（用 ±20 kb 內 HG008-N 已 phase 的雜合位點，至少 2 個、≥70% 一致；用來判定 HP 的那些雜合位點本身不遮）。配對也套同一個遮罩：read 在某位點的 BQ<20，就當成這條 read 沒看到該位點。

**SNV 集合：** 和 `autoexp_20261213b_data/real/lab/in/data_hp.tsv` 相同（3,692 個）。snv_hp 用同一規則、改用遮罩後的計數重算：alt 在 HP1 和 HP2 中較多的那一條；平手就是 NA。遮罩後變成 NA 的 SNV 不進入方法的輸入（和 prep.py 丟掉 NA 一樣），但數目要依層別回報。配對要求兩個 SNV 都在集合裡，而且 pair HP 和兩者遮罩後的 snv_hp 相同；照 prep.py 依 read 數由多到少貪婪加入，連通塊上限 5。

**量測（lab 集）：**
- 保留的深度：遮罩後的 read 觀測數除以遮罩前，合併所有 HP 與 unphased。
- truncal 在自己 HP 上的 ref 比例（合併計算）。
- L111 和 truncal 在自己 HP 上的合併 VAF 差（truncal 減 L111），SE 用 SNV 層級 bootstrap：兩組各自重抽，2,000 次，seed 1。另外附上二項式 SE。兩種 snv_hp 都算：遮罩後重算的和原始的。判定用遮罩後重算的那一組。
- 生殖系式的錯誤率：沿用 G1，ONT 在 BQ≥20 時 ALT 那條 HP 上的 REF 是 0.67%，REF 那條 HP 上的 ALT 是 0.18%（HP 錯標的上限）。

**放棄條件（任一成立就停，不跑方法）：** 合併 VAF 差 ≤ 2×bootstrap SE；或遮罩去掉超過 30% 的深度。

**通過時的設定：** 凍結的 r3/sc7.py（md5 ad6ed5b3）。主跑 SC7_E = 0.0097，即 0.0067（G1：BQ≥20 時 ALT 那條 HP 上的 REF）加 0.003（指派者給的 HP 錯標餘量），eps = 0.007。說明：0.67% 已經包含錯標到 ALT 那條 HP 的 read，所以 0.0097 偏保守，多算了約 0.003。為了確認結論穩不穩，另外跑一次 SC7_E = 0.0067 當敏感度檢查，只回報、不改判定。haploclone hpp 照 real/run_hc.sh，seed 1／4／5。用 real/compare.py 的邏輯做交叉表，對照 ONT 未遮罩的 R3（SC7 0.911 群：L111 12、truncal 107；hpp 0.88 群：L111 28、truncal 271）以及 PacBio 的 R4。
**成功的讀法（事先寫定）：** L111 群的純度（群內 L111 所占比例）和收到的 L111 數，比 ONT 未遮罩的結果高；以 PacBio（SC7 32／115，純度 48%）當參考上界。
