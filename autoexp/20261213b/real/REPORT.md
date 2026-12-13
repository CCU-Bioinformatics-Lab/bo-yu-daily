（子代理原文，REAL：SC4 與 haploclone 在 HG008 ONT 1+1 真實資料，2026-12-14；只看真實度，不是採用測試）

**結論：兩個方法都沒把 L111 分成自己的一群，也都沒有比對方好。** SC4 和 haploclone（hpp）都把 truncal 切成 2–4 群（CCF 0.90–1.0），L111 散在這幾群裡。L48／L16 只有 7 個 SNV，落在 CCF 0.18–0.6 的群，和數百個 `none` 混在一起。SC4 四次都一路增群（全集兩次停在 KMAX 7），每一步 LR 都遠高於 bootstrap。主因是真實 VAF 比模型分散：truncal SNV 自己那條 HP 上的 ref 比例有 2.9%（模型 E = 0.001），42% 的 truncal SNV 至少有 1 條 ref read。

輸入：見 `prep.py`。HP 為 NA 的 956 個 SNV（423 truncal、21 L111）丟掉，剩 4,860 個（lab 集 3,692 個）。11-15 的 pairs.tsv 不分 read HP（另一條 HP 的 read 被算成 RR；truncal×truncal 的 RR 15,426 對 AA 14,370），所以用 `recount_pairs.py` 只數帶該 HP 的 read，和 c4/pairs.tsv 一致到 97%。sc4 會窮舉連通塊，所以依 read 數由多到少貪婪加入，連通塊上限 5：all 集保留 2,312／46,215 對（truncal×L111 23 對），lab 集保留 650／825 對。

詳細的交叉表、樹與重跑指令見主代理收到的報告；輸出在 /bip8_disk/boyu114/autoexp_20261213b_data/real/。
