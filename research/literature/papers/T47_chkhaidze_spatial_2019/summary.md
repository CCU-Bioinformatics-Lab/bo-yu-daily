# T47 Chkhaidze 等 2019：空間受限成長影響基因體資料中的選擇與中性漂變模式（PLoS Comput Biol）

**結論（空間模型）：** 邊界驅動成長（只有邊緣細胞分裂）時，取樣偏差與空間漂變會在 VAF 上產生「看起來像亞株」的群，但不是被選擇的亞株。在局部切片中，某亞株可能占 100%（clone fraction = 100%），使該亞株的突變在這個樣本看起來是 clonal。〔論文全文〕

## 逐字引句

- （Results）："In the case of punch 5 for example (Fig 2D-iii), where the new subclone is fixed (clone fraction = 100%), there is an overrepresentation of a cluster of mutations that is only due to spatial drift and not selection."
- （Results）："In the case of boundary driven growth, sampling bias produces evident clusters that do not correspond to differently selected subclones in the tumour. This makes the reconstruction of the true clonal phylogeny and its evolutionary interpretation problematic."
- （Results）："boundary driven growth results in much higher mutational loads than would be expected in the well mixed case. Here our inferred mutation rates are up to 10 times higher than the ground truth."

## 能支持什麼

- 〔模型〕單一 bulk 觀察到的 clone 數與 truncal 比例都受空間取樣影響：局部取樣可同時「多出假亞株群」與「把局部固定的亞株突變算成 truncal」。
- 這是「觀察到的 clone 數 ≠ 真實」的機制之一（對應 Q2）。

## 不能支持什麼

- 沒有給 truncal 比例與 clone 數的定量關係。
- 2D／3D 晶格模型，參數為示範值。
