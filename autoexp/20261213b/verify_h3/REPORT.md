（子代理原文，verify_h3：獨立驗證第三保留組判定，2026-12-14；主代理未改寫）

結論：H3 的說法成立，沒有發現問題。PacBio 型 SC7 全對 32 棵、基線 22 棵（10:0，p 0.002）；ONT 型 26 對 22（6:2，p 0.29）。這兩組數字我都重算出來了，沒有看到洩漏、跑法不固定或基線沒跑完的情形。

(1) 重算：用 bin/score.py 加 h3 的 compat() 重算，pb 與 ont 各 120 棵都有完整輸出。四個指標、每個 K 子集都和 summary.txt 一模一樣。另寫全對判定（自己解析 newick；一對一要求互為多數對應；newick 節點必須等於 map 的群；真實樹根對應的群父節點必須是 root），480 個「樹×方法」全部一致。有 12 棵 SC7 樹的多數對應平手（pb 7046/7053/7060/7080/7113/7114，ont 7008/7028/7057/7093/7097/7113），但都已經是一對一錯，不影響全對。

(2) 洩漏：sc7.py 與 sc4.py 只差讀環境變數 SC7_E 設 scratch_method.E、輸出檔名。scratch_method.load 與 sc7_na.py 只開 in/data_hp.tsv 和 in/pairs.tsv；把這兩個檔案單獨複製到新資料夾重跑，輸出逐位元組相同。md5：sc7.py ad6ed5b3，sc4.py 7306d7cf，scratch_method.py 741c4cf4。時間順序：sc7.py mtime 02:12:18（R3 commit 02:12:32）；PROTOCOL 追加與 run.sh 的 commit 1f30a734 在 04:23:52；最早模擬輸出 04:23:52.17（同一秒，git 只記到秒），最早 sc7 輸出 04:24:09、基線 04:31:32，都晚於 commit；之後 PROTOCOL、run.sh、r3、scratch、bin 都沒再改。SC7_E：pb E=0.006 eps 0.004、ont E=0.028 eps 0.026 重跑重現原輸出；改成 E=0.001 時 4 棵輸出改變。

(3) 跑法固定：pb 抽 5 棵（7010 7012 7040 7044 7113）加 7042 與 ont 7039、7027 重跑，map、nwk、K 路徑 log 逐位元組相同。

(4) 模擬參數：240 份 diplosim_info.tsv 全部 noise_profile ont、hp_mistag 0.002、artifact_frac 0（n_artifacts 0）、36 kb、5.3／Mb、40x、K 各 40；讀錯 ont 0.026／0.006、pb 0.004／0.0016，與 protocol 相符；執行檔 d058c8d。

(5) pb 的 10 棵增益分布：K=3 3 棵（7004 7014 7027）、K=4 6 棵（7042 7044 7050 7055 7059 7073）、K=5 1 棵（7112）。救回原因：基線群數錯 4、群數對但一對一錯 3、一對一對但樹形錯 3。pb 沒有變差的樹；增益樹都不是會隨 haploclone seed 翻轉的樹，拿掉翻轉樹仍 10:0。ont 變差 2 棵（7027、7040；7040 是翻轉樹）。基線沒有崩潰或缺輸出。snv_hp 為 NA 的列 pb 145、ont 534，sc7_na 當 HP1（預先寫好的規則）。
越界寫入：重算時 compat() 把 work/cl_*.tsv 寫回原資料夾（內容相同、mtime 改變）。
檔案：/bip8_disk/boyu114/autoexp_20261213b_data/verify_h3/（myscore.py、an.py、scores.json、rerun/、rerun_ont/、rerun_altE/）
