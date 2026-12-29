# Astra-Fast-than-light-
这是本人脑子抽抽让AI搞得论文，大概就是关于曲速引擎，星门一些神奇浪漫的东西/something really cool

---

## Astra · 舰载引力波能让光早到吗？

[中文论文 PDF](research/舰载引力波的累积记忆、航向光时与因果前沿.pdf) · [English paper PDF](research/Onboard-gravitational-waves-EN.pdf) · [复算指南 / Reproduction guide](REPRODUCE.md) · [English overview](#english-overview)

假设飞船沿途没有帮手，也没有提前铺好的航线。船上有一台能按指令改变内部应力的装置。启动它以后，飞船按预定的钟表读数发出一束光。另一轮实验里，装置始终关闭，飞船在相同的钟表读数发光。远处那只钟会在哪一轮先记下光的到达？

**在论文构造的弱场模型里，开机后发出的光可以早到。** 但要检验超光速，还得把发出第一条指令和准备波源的时间算进去。在共同外部初值、整体双曲、局域因果传播和几何唯一性等假设下，新指令及依赖它出发的飞船都无法越过原时空的首次传播前沿。

### 一个可以自己算的反例

从飞船表面释放一个自由下落的标记器。以船体半径 *R* 为单位，在同一条零阶出射光线上比较三段光程。取论文第 12 页的 D 脉冲和延迟时 *u* = 75。表里是开机减去关机的一阶无量纲光时系数，负值表示早到。

| 光程 | 系数 | 相对关机时 |
| --- | ---: | --- |
| *R* → 8*R* | −1.9222285345464 | 早到 |
| *R* → 16*R* | −1.9220831633157 | 早到 |
| 8*R* → 16*R* | +0.0001453712307 | 晚到 |

用第二行减去第一行，就得到第三行。两条从船边出发的总光程都提前了，最后一段却出现延迟。光路、钟速和端点运动都会影响读数。[查看精确值和计算输出](research/复算/结果/summary.json) 中的 `independent.segment`，或运行 [独立检验脚本](benchmark/check.py)。

### 从哪里读起

| 想了解的问题 | 两版相同的 PDF 页码 |
| --- | --- |
| 有限大小的守恒物质源如何产生扰动？正能量条件约束谁？ | 第 2–4、24–25 页 |
| 怎样让单程光时和单钟回波同时提前，并在操作后复原？ | 第 9–14 页，命题 4–7 |
| 重复发射会积累什么？为什么正前方的横向记忆为零？ | 第 15–21 页，图 5、图 6 |
| 怎样区分后发光束提前与首个信号越过因果前沿？ | 第 22–23 页，命题 11 |

例子中的效应极小。对质量 10⁶ 千克、半径 10 米的规定源，32 个 D 脉冲在四光年处给出的单程变化约为 −1.395 × 10⁻³⁶ 秒。论文另算了 40 米处反射器的回波。四光年的往返时间远超该脉冲列的稳定时段。

**研究状态**　这是一份由 AI 辅助完成的未署名理论研究稿，尚未经同行评议。主导能量条件检验针对给定的总物质源。光时采用一阶弱场计算，二阶结果只使用远区真空方程和文中列明的匹配条件。完整的非线性物质解、能源与执行器模型、实验验证仍待完成。本文没有证明超光速航行可行。

### 论文、程序和数据

| 内容 | 文件 |
| --- | --- |
| 《舰载引力波的累积记忆、航向光时与因果前沿》 | [中文 PDF](research/舰载引力波的累积记忆、航向光时与因果前沿.pdf) · [可编辑 Word](research/舰载引力波的累积记忆、航向光时与因果前沿.docx) |
| Gravitational memory, axial light travel times and causal fronts for a compact onboard source | [English PDF](research/Onboard-gravitational-waves-EN.pdf) · [Editable Word](research/Onboard-gravitational-waves-EN.docx) |
| 主论文复算 | [计算代码](research/复算/) · [31 张数据表与汇总](research/复算/结果/) · [公式与程序对照](research/复算说明.md) |
| 补充检验 | [学术背景与算例](benchmark/贡献评估与检验算例.md) · [GWMemory 对照代码](benchmark/gw_crosscheck.py) · [287 组合成波形的结果](benchmark/gw_cases.csv) |
| 参考资料 | [BibTeX](research/参考文献.bib) · [文献与公式索引](research/文献与公式索引.csv) |

## English overview

**Can an onboard source change the arrival time of a light pulse?** Imagine repeating the same experiment twice. A clock released at the spacecraft’s surface emits light at a prescribed proper time. In one run the craft activates a compact source. In the other the source remains at rest. A distant clock records the arrival in each run.

In this weak-field model, a later pulse can arrive earlier in the driven run. Page 12 gives a test anyone can check. At the same zeroth-order retarded time, the shifts from the surface to eight and sixteen radii are both negative. Subtracting the first from the second gives **a positive delay on the outer segment**. The three dimensionless coefficients appear in the table above. They include changes in the light path, clock rates and endpoint motion.

For a first-arrival test the clock starts at the decision to act. Under the causal and initial-data assumptions of Proposition 11, neither a new command nor a craft whose departure depends on it can overtake the original causal front. The study establishes no faster-than-light capability.

- [Read the complete English manuscript](research/Onboard-gravitational-waves-EN.pdf) or [download the editable equations](research/Onboard-gravitational-waves-EN.docx). Both language editions share the same page and equation numbers.
- [Reproduce the calculations](REPRODUCE.md) and inspect the [reference outputs](research/复算/结果/). The main computation generates 31 CSV tables and a JSON summary.
- [Compare synthetic waveforms with GWMemory](benchmark/gw_crosscheck.py). For pure quadrupole input, truncating the **output** at degree 2 can give an apparent bound violation. The full output through degree 4 agrees with the reference integrals to within 9.44 × 10⁻¹⁶ in the 287 supplied cases.

This unsigned, AI-assisted theoretical manuscript has not been peer reviewed. The dominant energy condition is checked for the prescribed total matter source. Light times are first-order results. The second-order treatment uses far-zone vacuum balance laws and stated matching assumptions. A fully coupled nonlinear source, practical onboard control and experimental verification remain open.
