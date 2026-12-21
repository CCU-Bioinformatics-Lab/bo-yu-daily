"""12-16 deck page purity-sweep, right after joint-left8 (user 2026-12-20: 「新增統計圖，插入在14頁後面，用新50棵來代表，x軸是purity 0.3到1.0,y軸是重建回的演化樹數量，
以圖為主，下面只多加固定參數說明文字簡單說明」). Same chart style as joint-result.
Source lab_report/haploclone_reconstruction/2026-12-20_purity/summary.txt, arm rust_rule (joint clustering with the 10/01 rule + joint ordering), column fresh/50, one simulation per point.
"""
import re

from slidekit import S, page, write_page

SRC = "../../lab_report/haploclone_reconstruction/2026-12-20_purity/summary.txt"
part = open(SRC).read().split("== rust_joint")[0]
VAL = {p: int(v) for p, v in re.findall(r"^(\d\.\d)\t\d+\t(\d+)\t\d+\t\|", part, re.M)}
assert list(VAL) == [f"{i / 10:.1f}" for i in range(3, 11)]

W, H = 1200, 550
s = S("purity-sweep", W, H + 48)
s.rect(0, 0, W, H, "panel", r=14)
X0, X1, Y0, YT = 130, 1160, 450, 90
sc = (Y0 - YT) / 50
s.text(60, 50, "重建正確的演化樹（棵，共 50）", "h", "start", "ink")
for v in range(0, 51, 10):
    yy = Y0 - v * sc
    s.line(X0, yy, X1, yy, "line", 1.5)
    s.text(X0 - 14, yy + 7, str(v), "n", "end", "mute")
step = (X1 - X0) / len(VAL)
for i, (p, v) in enumerate(VAL.items()):
    cx = X0 + step * (i + .5)
    s.rect(cx - 42, Y0 - v * sc, 84, v * sc, "c4", r=4)
    s.text(cx, Y0 - v * sc - 12, str(v), "big", "middle", "ink")
    s.text(cx, Y0 + 34, p, "h", "middle", "ink2")
s.line(X0, YT, X0, Y0, "ink2", 2.5)
s.line(X0, Y0, X1, Y0, "ink2", 2.5)
s.text((X0 + X1) / 2, Y0 + 74, "purity（腫瘤細胞比例）", "h", "middle", "ink")
s.text(W / 2, H + 36, "固定參數：3 個 clone、1000 個 SNV、總深度 40×、read 長 20 kb、1+1、無讀錯；每個 purity 模擬 1 次", "s", "middle", "ink2")

NOTES = (f"這頁看 purity 對重建的影響，用的是新的 50 棵樹，不是前面幾頁的那 50 棵。方法是聯合分群加聯合排樹，分群有加一條規則：兩個突變出現 10 或 01 的 read，就不能放在同一群。第 13 頁的版本沒有這條規則，但有沒有加，這裡每個 purity 最多只差 1 棵。"
         f"purity 1.0 對 {VAL['1.0']} 棵，0.9 是 {VAL['0.9']} 棵，差不多；0.8 到 0.5 大約 31 到 35 棵；0.4 剩 {VAL['0.4']} 棵，0.3 剩 {VAL['0.3']} 棵。"
         "對的標準是群數和整棵樹的樹形都一樣。0.8 比 0.7 低，是因為每個 purity 只模擬一次，相鄰兩點差幾棵不用解讀。"
         "purity 低的時候，主要的錯法是三群併成兩群，少了一個 clone。總深度固定 40 倍，purity 越低，來自腫瘤的 read 就越少，CCF 相近的兩群更難分開。"
         "這裡 purity 給的是模擬的真值，真實資料還要先估計，估錯的影響還沒有測。")

write_page("purity-sweep", page("purity-sweep", "不同 purity 的重建結果", s, notes=NOTES))
