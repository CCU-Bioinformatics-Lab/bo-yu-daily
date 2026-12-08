# T48 Opasic 等 2019：需要幾個樣本才能找出真正的 clonal 突變（BMC Cancer）

**結論（數學＋空間模擬）：** 把 subclonal 誤判成 clonal 的機率，主要由「最大的第一層亞株占比 f」決定。f 小時，2–3 個樣本就夠；f 接近 1 時要很多樣本。這表示：有一個大亞株（例如即將完成 sweep）的腫瘤，觀察到的 truncal 數會被高估。〔論文全文〕

## 逐字引句

- （Abstract Results）："The frequency of the largest sub-clone at diagnosis is the main factor determining the accuracy of truncal mutation estimation in structured tumours."
- （Results）："Theoretically, two samples give a correct estimation with probability > 98% for tumours where the proportion of the largest sub-clonal mutation is below f=0.1. However, this probability drops rapidly with ..."
- （Results）："to have at least one sample not containing the largest sub-clonal mutation (1−f), on average we need to sample n=1/(1−f) samples. This translates to at least 10 samples needed for a correct classification of clonal mutations for tumours with f>0.9."
- （Methods）："we assume all mutations to be neutral"

## 能支持什麼

- 〔模型〕「觀察到的 truncal 比例」和「最大亞株大小」有關：最大亞株越大，越多 subclonal 突變被算成 truncal。單一 bulk（n=1）時，最大亞株的分支突變幾乎都會被當成 truncal〔推論〕。
- 對 HG008 98% truncal 的一種解釋：大亞株占比高時，bulk 把它的突變併入主幹〔推論〕。

## 不能支持什麼

- 是「判對機率」，不是 truncal 比例的分布；中性假設；不談 clone 數。
