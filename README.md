# 【测试论文】三种南极企鹅同巢雌雄的碳氮同位素相似性

> [!WARNING]
> **本文仅用于测试，不包含任何价值。请勿引用或用作学术依据。**
>
> For testing only. This paper has no value and should not be cited.

**CHI XINZHE、ChatGPT（生成式人工智能）**

[在线阅读 PDF](paper/manuscript.pdf) · [下载 Word 稿](paper/manuscript.docx) · [复现说明](analysis/复现说明.txt) · [统计结果](analysis/results/estimates.csv)

本仓库展示测试稿和配套计算材料。ChatGPT 参与选题、分析设计、计算、图表制作和写作，使用情况见论文末页。

## 同巢的企鹅是否更相似？

利用南极帕尔默群岛三个繁殖季的 344 条公开观测记录，重建 172 巢的配对关系。主分析纳入 106 巢，比较同物种、同岛、同季、同日观测的同巢和异巢雌雄。

合并三种企鹅后，氮和碳同位素的差值区间都包含零。巴布亚企鹅的氮同位素差异在 2008/09 季最明显，属于探索性发现，尚不能据此推断伴侣共同觅食。

![同日匹配后的碳氮同位素差值及95%置信区间](analysis/fig1.png)

正值表示同巢雌雄的平均绝对差更小。水平线为按匹配组重抽样得到的 95% 置信区间。

## 复现分析

在 Python 3.12 环境中，从仓库根目录执行以下命令。作图需要本地中文字体，详见[复现说明](analysis/复现说明.txt)。

```sh
cd analysis
python -m pip install -r requirements.txt
python analysis.py
python verify.py
python figures.py
```

## 数据来源

原始观测来自 Kristen B. Gorman 和 Palmer Station Antarctica LTER，数据经 [palmerpenguins](https://cran.r-project.org/package=palmerpenguins) 按 CC0 开放。参见 [Gorman 等（2014）](https://doi.org/10.1371/journal.pone.0090081) 和 [Horst 等（2022）](https://doi.org/10.32614/RJ-2022-020)。

## English summary

This repository contains a test manuscript in Chinese with an English abstract, the Palmer penguin observations, and Python scripts for stratified permutation tests and bootstrap intervals. The pooled analysis found limited evidence of within-pair isotope similarity after matching by species, island, breeding season and date. The manuscript has not been peer-reviewed.
