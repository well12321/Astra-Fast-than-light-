# 计时上界与反例　补充研究

[中文补充稿](output/pdf/Astra-echo-bounds-zh.pdf)　[English supplement](output/pdf/Astra-echo-bounds-en.pdf)　[中文网页](output/Astra-echo-bounds-zh.html)　[English HTML](output/Astra-echo-bounds-en.html)　[返回主稿](../README.md)

## 只看三页也能检验的问题

**等得越久，光就能越早回来吗？** 第 3 页的式 (6) 给出明确的条件。假定远端自由，近端恰好补回两次实验的相对间距差。一次回波只取决于这次光往返时的径向潮汐场差。若这段时间两次潮汐完全相同，先前累计的自由运动也不会让本次受控回波提前。这条结论只适用于一阶差量及文中指定的测量方法。

**只报总质量就能算最大效果吗？** 第 14 页给出反例。相同总质能可以有不同的空间分布。把小部分质量越来越集中到钟旁，数学模型的响应系数可以变大。必须先固定局部尺度或限制集中程度，才能用总质能估计整个源集合的上界。构造先取一阶导数、再缩小几何尺度，无法直接拿固定质量的实物去做这个极限。

**那 1 纳秒呢？** 第 15 页的例子固定源半径 10 米、总质量 100 万千克、两端初始半径 10 米和 40 米。若远端自由，近端精确维持两次固有间距一致，且满足式 (13) 对物质变化幅度与分布的限制，模型允许的一阶回波差绝对值至多约 1.372 × 10⁻³³ 秒。这个上界覆盖一类波形，明显大于主稿的一个实际计算值。达到 1 纳秒仍至少相差约 7.29 × 10²³ 倍。若改变装置、尺度、幅度或使用高阶效应，需要重新推导。

## 信息限制

一个控制器即使很快，也可能尚未得知最新的一次变化。第 12 至 13 页给出两条在控制器可见记录中完全一样、回波却不同的源历史。预先知道变化的控制器不满足这个反例的信息假设。主稿中 6.31 纳秒是特定时刻的指令延迟过零点，本稿式 (45) 是一类未知输入的渐近尺度，两者不能互换。

![图 2　已有信息不足时的下界](manuscript/threshold-zh.svg)

## 复算补充稿

在整个压缩包的根目录运行。标准库命令不需安装依赖，另一个命令使用主稿 [requirements.txt](../reproduction/requirements.txt) 中的科学计算环境。请保留主稿的目录结构。每个输出目录须事先不存在。

```sh
python -I -B -S -X utf8 echo_bound/code/run.py --exact-only --out note-exact --compare
python -I -B -X utf8 echo_bound/code/run.py --out note-full --compare
```

标准库路线核验 5 个文件。多项式、源构造、延迟和标度例子采用有理数。对数用独立的正项级数检查，物理量以十进制高精度近似，表格展示量含浮点转换。完整路线多一份体积分与光锥通量数据。不同计算平台的浮点残差可能有差别。复算日志见 [VERIFICATION.txt](VERIFICATION.txt)。

| 文件 | 复算内容 |
|---|---|
| [polynomial.json](data/polynomial.json) · [polynomial.py](code/polynomial.py) | 对三种臂长和两个次数各为 0 到 12 的单项式，分别检验式 (6)、(7) 以及纯坐标变化 |
| [analytic.json](data/analytic.json) · [scaling.py](code/scaling.py) | 包络常数、幅度界、能量与单位、质量和能量条件的核对 |
| [cluster.csv](data/cluster.csv) | 单块的系数除以 βeI，给出不同间隙、体积尺度及接近极限的数值。最后两列是根的有理数上下界，以 R/c 为单位 |
| [prediction.csv](data/prediction.csv) | 59 组外推及未知分支。lag_power_quarters 为 k 表示延迟 d 的 k/4 次方。gap_ 开头的读数是除以 βeI 后又乘以 d 的系数。正文图 2 取其中 32 个点 |
| [critical.csv](data/critical.csv) | 多块临界构造，取正号 e。各计时列已含质量份额、e 和 I，乘 Gℰ/c⁵ 即得秒。固定间距与自由两类使用不同的质量序列 |
| [numeric.json](data/numeric.json) · [numeric.py](code/numeric.py) | D 源的 10 个时刻，恒定区 8 组、晚开机 16 组、部分光锥 90 组。D 源复用主稿的度规程序。局域小球从三维物质分布出发积分 |

**单位**　长度用 R，时间用 R/c。主稿逆换算的系数含相对幅度 α，补充稿式 (1) 则把 α 留在 Y 内。D 源的比较以主稿系数进行。临界例子在大量极小尺度上累加有理数，只为检查极限，不能外推成可造材料。

**重排文稿**　请在工作副本中执行下列命令，会重写副本中的图与文稿。第一条只需标准库。第二条复用主稿的排版程序和 [可选依赖](../manuscript/typesetting.txt)。源稿见 [中文](manuscript/zh.md) 及 [英文](manuscript/en.md)。

```sh
python -I -B -S -X utf8 echo_bound/manuscript/figures.py
python -I -B -X utf8 echo_bound/manuscript/build_note.py
```

## English quick start

Run the first two commands from the project root in distinct empty target paths that do not yet exist. The first uses only the standard library. The second adds checks of a three-dimensional stress distribution and of the local flux identity on truncated past cones. The D-pulse test reuses metric functions from the main paper. Its volume and timing comparisons remain internal.

The central comparison concerns a freely falling mirror and an emitter whose motion can be controlled. For the specified source-change envelope, the 30 m example has an ideal first-order bound of approximately 1.372 × 10⁻³³ s. Proposition 2 concerns unknown inputs under a hard information lag. Its asymptotic condition supplies no single device-specific tolerance. All concentration limits are taken on first derivatives at zero gravitational strength. They establish no experimental sensitivity, realizable matter model or superluminal transport.
