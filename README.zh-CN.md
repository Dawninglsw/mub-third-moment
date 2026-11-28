# 五维互无偏测量的熵分布从哪一阶矩开始不同？

[English](README.md) · [论文 PDF](paper/letter.pdf) · [补充材料 PDF](paper/supplement.pdf)

在同一个 Haar 随机纯态上，计算三组正交测量基的香农熵，再将三个熵相加。在五维中，有两类互不等价的互无偏基三元组。此前的研究已发现两类熵和分布的下尾不同。本文证明两类的均值、方差都相同，但三阶中心矩严格不同，并求出差值。按 Serino 等人的标号，ABC 减去 ABE 约为 **0.0080858888596141 nat³**。使用比特为单位则约为 **0.0242801510678642 bit³**。[原研究图 2](https://arxiv.org/html/2406.11395v4)

证明将差值写成单位立方体上的严格正积分。稿件还证明，半阶和二阶 Rényi 熵和的分布也不同。在二阶情形，可以对同一未知纯态的六个副本分组测量，比较三对结果各自相同的概率。六份的最小性限于三组结果可独立重新编号的单副本测量规则。两组 Rényi 熵的最小值仍待确定。

在项目目录运行 `python scripts/check_shannon.py` 、`python scripts/check_moments.py` 和 `python scripts/certify_shannon.py`。最后一项用有理递推、严格余项界和定向舍入，将香农三阶矩差夹在 0.0080858888596141015350 与 0.0080858888596141015597 nat³ 之间。正文和补充材料采用 REVTeX 4.2，附带 PDF 为本地排版阅读版。[正文源码](paper/letter.tex) · [补充材料源码](paper/supplement.tex) · [自动检查](.github/workflows/check.yml)

Lean 检查了正积分证明中倒数之差的符号和分子的因式分解；Haar 径向分解、三重积的重数、无限积分和熵矩结论采用解析证明。 使用固定版本 Lean 4.36.0，从项目根目录运行 `lean lean/PaperKernel.lean`。[Lean 源码](lean/PaperKernel.lean)

本稿由 AI 辅助推导、写作与内部审查，供独立复核，尚未投稿。
