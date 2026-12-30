# Astra　端点约束下的单程光时与回波

[中文论文 · PDF](output/pdf/Astra-fixed-distance-zh.pdf)　[Paper in English · PDF](output/pdf/Astra-fixed-distance-en.pdf)　[中文网页版](output/Astra-fixed-distance-zh.html)　[English HTML](output/Astra-fixed-distance-en.html)

**能否只靠船上的局域引力源，让光在每个发射时刻都早到？** 本次研究追问的是，原先自由漂浮的两只钟改用位置补偿或弹性支撑以后，早到还保不保留。这里的“早到”是相对于同一初态、关闭动态源的对照实验。没有测到超光速，没有得到净推力或飞船航速。

这是[公开稿 f5e7f9a](https://github.com/well12321/Astra-Fast-than-light-/tree/f5e7f9abd30040e2002895777d5998cc6c35c3cc)的后续理论研究包。前稿的自由端点数值可复现。新稿改变测量装置，所以结论也有变化。论文及计算由 AI 辅助推导和整理，尚未经过独立同行评议。

## 先看问题，再选论文

| 我想知道 | 从这里开始 |
|---|---|
| 用一只钟做实验，为什么换个操作就会从早到变成晚到 | [主稿第 2、12、19、20 页](output/pdf/Astra-fixed-distance-zh.pdf)，共 28 页 |
| 换掉整个波形，上界还成立吗？想提前 1 纳秒需要什么条件 | [补充稿第 3、4、15 页](echo_bound/output/pdf/Astra-echo-bounds-zh.pdf)，共 17 页 |
| 飞船只能知道过去，控制器能预测到什么程度 | [补充稿第 11–13 页](echo_bound/output/Astra-echo-bounds-zh.html#p11)，比较事先已知与突然发生的变化 |
| 如何核对数字、理想假设和反例 | [主稿复算](REPRODUCE.md) · [补充稿说明](echo_bound/README.md) · [外部复核清单](REVIEW.md) |

最有约束力的结果来自两份稿件的结合。远端自由、近端完全消除两次实验的间距差时，回波只依赖这一次往返期间的潮汐场差。取下面的几何与总质量，若物质变化也不超过补充稿式 (13) 使用的 D 源幅度和空间包络，换波形或延长等待也不能使一阶回波差的绝对值超过约 **1.372 × 10⁻³³ 秒**。这项估计不适用于任意密度集中、间距失控或强引力情形。

## 先看一个容易误会的结果

取半径 10 米、质量 100 万千克的指定物质源。两端初始半径分别是 10 米和 40 米。单次 D 是文中式 (10)–(12) 固定的一组源历史。发射时刻 u = 67，A 用自己的钟计量光往返时间。负号表示提前，正号表示延误。

| 实验操作 | 回波时差系数 | 回波时差的近似值 |
|---|---:|---:|
| 两端都自由落体 | −6.438387 | −1.52 × 10⁻³⁵ 秒 |
| 仅近端按时补偿 | −0.064159 | −1.52 × 10⁻³⁷ 秒 |
| 改由远端补偿同一间距 | +0.288705 | +6.82 × 10⁻³⁷ 秒 |
| 近端动作晚约 33.36 纳秒，间距允许偏离 | +0.245176 | +5.79 × 10⁻³⁷ 秒 |

![图 5　近端动作延迟对回波时差系数的影响](manuscript/delay-zh.svg)

在这个发射时刻，近端动作只要延迟到约 **6.31 纳秒**，回波系数就第一次过零。约 258.96 纳秒时又反向过零。横轴单位是控制动作的延迟。光往返时差要把纵轴读数乘以 2.36234706017 × 10⁻³⁶ 秒。

关闭动态源、只重放近端动作，可以复现回波系数中的 +6.374227。加上自由端点的 −6.438387，得到约 −0.064159，最后一位受表中舍入影响。四种对照及原始精度见 [replay.csv](results/replay.csv)。图表使用计算数据，未做实物实验。

## 可以相信到哪一层

| 条件 | 在本文一阶模型内得到的结果 | 入口 |
|---|---|---|
| 只用近端，远端自由，消除相对间距变化 | 补偿动作唯一。对 D 源，两种读数都必须有提前和延误 | 第 7 节 |
| 两端合作，固定间距且限时复原 | 单次 D 的联合正延误峰值即使经过理想优化，仍约为 1.57 × 10⁻³⁸ 秒 | 第 8–10 节 |
| 自由端无附加质量的均匀线性杆 | 低频声速大于零并小于光速，满足命题 3 其余条件时，两种读数各至少两次变号 | 第 13–17 节 |
| 端部加有限测试质量 | D 源的回波仍至少两次变号。单程在附录 D 的额外条件下可保证有正有负 | 附录 C、D |
| 近端获得完整的因果源数据 | 在无未知外场的理想模型中可以计算补偿指令。处理延迟会使间距出现残差 | 第 18、19 节 |

固定间距控制的是开关两次历史间的固有距离差。它没有事先锁定回波时间。两端合作和机械杆均是有装置的短臂实验对照。只有近端补偿的情形没有给远端发出控制指令，反射器仍是测量所需的物体。

**最重要的限制**　总源在给定一阶近似下通过了主导能量条件的充分检验。执行器、支架、探测光和供能系统都没有纳入一个闭合的引力与物质解。第一束能够携带新信息的信号仍受因果前沿限制。极小的时差系数未被证明可测。本文的优化量是正延误峰值，全文没有给出引擎最低能耗。

## 按兴趣阅读

- 快速理解实验可先看中文稿第 2、12、18、20 页。两版页码相同。
- 核查推导可从第 7 页的式 (18)–(20) 和第 15 页的式 (31)–(33) 开始。文献关系、可推翻条件与下一步见 [复核笔记](REVIEW.md)。
- [复算指南及数据字典](REPRODUCE.md) 给出不联网的复算路径、软件版本、文件和单位。只读论文无需安装依赖。
- [中文版源稿](manuscript/zh.md) 和 [English source](manuscript/en.md) 保留全部公式。PDF 与 HTML 使用同一套版式。浏览器需支持 MathML。
- 原稿参考曲线保存在 [input](input/published_dual_curve.csv)，主稿的 26 份结果在 [results](results/)，计算程序在 [reproduction](reproduction/)。

补充稿另有 [6 份结果](echo_bound/data/) 及[计算程序](echo_bound/code/)。四份论文各有独立的 PDF、网页、源稿和可重建图表。每种语言共 45 页，100 个编号公式。

## English overview

[Main article](output/pdf/Astra-fixed-distance-en.pdf) · [Supplement on concentration and lag](echo_bound/output/pdf/Astra-echo-bounds-en.pdf) · [Supplement in HTML](echo_bound/output/Astra-echo-bounds-en.html) · [Supplement data and code](echo_bound/README.md)

The supplement gives waveform-independent bounds for a specified matter class, examples showing why concentration matters, and a worst-case timing result for unannounced changes. Its sharpness statements refer to first-order coefficients and are subject to external review.

This package compares freely falling clocks, actively maintained separation and a passive elastic support on the same radial optical path. A clock advance is defined relative to a matched history with the dynamic perturbation off. The first-order effect can change sign when a controlled endpoint changes, or when a command is delayed. The paper gives deterministic peak enclosures, passive-support sign tests, a retarded-volume calculation and timing examples with finite end masses.

The calculation is conditional on a prescribed source, test bodies and linearized gravity. It provides no experimental evidence of a drive, superluminal information transfer or feasible sensitivity. The code and the manuscripts have not undergone independent peer review. See [reproduction instructions](REPRODUCE.md) and [review notes](REVIEW.md).
