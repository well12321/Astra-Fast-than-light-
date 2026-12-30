# 复算与数据说明 · Reproduction guide

本指南第 2 至 4 节针对 28 页主稿。17 页补充稿的 6 份结果另有[复算说明](echo_bound/README.md)，两套程序可共用同一科学计算环境。下面的完整性检查覆盖两套稿件及全部代码与数据。

## 1　读取与完整性

将研究包解压后，在包含本说明的目录打开终端。已生成的 PDF、HTML、表格与脚本可离线读取。使用 Python 3.12.14 检验过以下命令。若要验证原始交付文件，请在改动源稿之前运行

```sh
python -I -B -S -X utf8 verify.py
```

此命令仅用标准库。它核对 `MANIFEST.sha256` 列出的文件，比较中英文的 100 条编号公式、数据表和若干关键结果。清单用于发现传输差错，未数字签名。自行改写文件后哈希自然会改变。

## 2　选一条复算路线

每次运行都要选一个尚不存在的输出目录。程序不覆盖已有结果，不修改系统配置，不使用网络，也不需要 GitHub 账户。完整运行自动将常见数值库的计算线程设为 1，仅影响当前进程。请勿开启 Python 的 `-O` 优化，部分核验依赖断言。

**快速检验**　运行物质正性、矩、格点符号、被动杆、负载和延迟区间。此命令不导入第三方计算包。

```sh
python -I -B -S -X utf8 reproduction/run.py --exact-only --quick --out quick-check --compare
```

**含全时峰值的标准库路线**　额外生成连续时间最优区间及两份整数控制轨迹。输出 11 份结果。

```sh
python -I -B -S -X utf8 reproduction/run.py --exact-only --out exact-check --compare
```

**完整复算**　另需 NumPy 2.3.5、SciPy 1.16.3、mpmath 1.3.0，版本文件在 [requirements.txt](reproduction/requirements.txt)。在已安装这些包的独立 Python 环境内运行

```sh
python -I -B -X utf8 reproduction/run.py --out full-check --compare
```

若环境尚未准备好，可在独立虚拟环境中执行 `python -m pip install -r reproduction/requirements.txt`。下载依赖可能需要联网。仅复算标准库路线不需要安装。程序本身不下载软件。

**比较的范围**　`--compare` 检查选择的产物清单。标准库路线的文本统一换行符，压缩轨迹按解压后的内容比较，任何差异都会中止。浮点路线还会做误差阈值检查。不同硬件和库的浮点文件可能末位不同，程序会单独列出，不把逐字节相等当作跨平台的数学保证。`--exact-only` 指关键符号、包围区间与构造使用有理运算，摘要中仍有转为浮点数的显示量。

## 3　去哪里查一个数字

| 文件 | 意义和计算入口 |
|---|---|
| [source_checks.json](results/source_checks.json) | `source_check.py` 验证总源主导能量条件的充分界、平直加速与恒定曲率例子 |
| [moments.json](results/moments.json) · [lattice.json](results/lattice.json) · [witness.csv](results/witness.csv) | `certify.py` 计算矩、12 个带符号的相位组和及 10 个光时样点，底层多项式见 `poly_exact.py` |
| [peak_K1024.json](results/peak_K1024.json) | `peak.py` 给出控制窗口、网格下界、连续余项、近端和远端峰值。`lower` 与 `upper` 为联合优化向外舍入的端点 |
| [single_knots.csv.gz](results/single_knots.csv.gz) · [train_knots.csv.gz](results/train_knots.csv.gz) | 达到上界的近端整数节点，完整重建见下文。压缩包内是 ASCII CSV |
| [single.csv](results/single.csv) · [train.csv](results/train.csv) · [response.json](results/response.json) | `arm.py`、`simulate.py` 从源核生成的时域曲线、积分、峰值与旧稿对照 |
| [metric_checks.json](results/metric_checks.json) · [volume_checks.json](results/volume_checks.json) | `geometry.py`、`volume.py` 从费米参考系、调和规范及物质张量体积分复算 |
| [spectrum.csv](results/spectrum.csv) · [spectral_checks.json](results/spectral_checks.json) | `frequency.py` 的 80 位频域计算和谐波截断估计 |
| [control_checks.json](results/control_checks.json) · [replay.csv](results/replay.csv) | `control_check.py` 用另一种线性规划、平滑轨迹抽样、四种历史交叉检查 |
| [rod_bounds.json](results/rod_bounds.json) · [rod_checks.json](results/rod_checks.json) · [rod_5000.csv](results/rod_5000.csv) | `rod_bounds.py`、`rod.py` 的无阻尼杆符号证明、特征线积分、离散链收敛和 5,000 m/s 示例 |
| [laplace_bounds.json](results/laplace_bounds.json) · [laplace_bvp.json](results/laplace_bvp.json) · [endpoint_limits.json](results/endpoint_limits.json) | `passive.py` 对无负载与有负载的杆给出 16 个变换区间。`laplace_check.py` 求解边值问题，`endpoint_limits.py` 对照低频展开 |
| [latency.json](results/latency.json) · [latency_curve.csv](results/latency_curve.csv) · [latency_check.json](results/latency_check.json) | `latency.py` 在所有非负纯延迟上分类两个发射时刻，`latency_check.py` 另用直接径向积分求根。画图用的 CSV 只保留前 10 个时间单位 |
| [scales.json](results/scales.json) | `lab_scales.py` 换算时间、长度、条件性的相干光读出预算及两时刻位置宽度。质量尺度针对相对坐标的约化质量 |

**数据约定**　`u` 是以 R/c 为单位的发射时刻，非距离。`O` 是单程，`E` 是回波，`D` 或 `length_difference` 是间距残差。源名称 D 与该列名依上下文区分。未标 SI 单位的光时差系数乘以 2.362347060170205 × 10⁻³⁶ 得秒。位移或间距系数乘以约 7.0821 × 10⁻²⁸ 得米。`free`、`near`、`far`、`half` 分别是自由、近端、远端、各半补偿。`causal` 是过去两个时间单位上的平均，`low` 和 `high` 为增益 0.99 和 1.01。`replay.csv` 末尾的 00、10、01、11 依次表示动态源与近端动作两个开关。

`single.csv` 与 `train.csv` 的显示间隔为 1/8，时域检验步长为 1/64，连续峰值证明的网格为 1/1024，三者作用不同。`rod_5000.csv` 和 `latency_curve.csv` 是非均匀网格，积分须使用实际时间列。

**重建上界轨迹**　节点索引 j 对应 s = j/1024 − 5。缺省节点为零。用 `p_scaled_integer` 除以对应 `roundoff_scale` 和 √6，得到平滑前的近端控制系数。线性插值后，按正文第 9 节用紧支集对称核平滑，远端取 q = p − B。`control_check.py` 实现了重建与四个子网格偏移的检验。`peak.py` 才是连续时间证明的实现。

**公开输入**　[input/published_dual_curve.csv](input/published_dual_curve.csv) 取自[公开稿的 dual_curve.csv](https://github.com/well12321/Astra-Fast-than-light-/blob/f5e7f9abd30040e2002895777d5998cc6c35c3cc/research/复算/结果/dual_curve.csv)，共 3,208 行数据。脚本先由给定源计算，再与该表比较。此表不参与求解。SHA-256 为 `56443bec9d17375877151a7f18e9339f67caa7df6a6a6fdccc2af1471f58ddb6`，按 LF 换行计算。

## 4　重新排版

只需计算的读者可以跳过。请在一份工作副本中操作，以下命令会重新生成同名图件和文稿。`figures.py` 只用标准库。第二条需要 [typesetting.txt](manuscript/typesetting.txt) 中的包以及 Chrome 或 Playwright Chromium。中文使用思源宋体同类的 Noto Serif SC 和微软雅黑，公式使用 Cambria Math。字体、系统与浏览器版本可能改变断行。输出打印版和网页版共用同一内容。

```sh
python -B -X utf8 manuscript/figures.py
python -B -X utf8 manuscript/paper.py
```

## English quick start

For the 17-page additional study, see the [supplement guide](echo_bound/README.md). The root integrity check covers both studies. Open either main PDF or the self-contained HTML under `output`. Run the commands above in the extracted project folder, selecting a new output directory on each run. The integrity check and both `--exact-only` modes require only the Python standard library. Full reproduction uses the pinned scientific packages under `reproduction`. The input table is used for comparison only.

The first two columns of each time history identify the emission time and the free change in simultaneous separation. Coefficients ending in O and E represent one-way and round-trip changes. An advance has a negative sign. The latency column in nanoseconds describes the actuator lag, while `echo_s` is the change in the clock reading in seconds. The source perturbation is prescribed. Hardware feasibility, second-order backreaction and academic priority remain open.

For the optional manuscript build, work on a copy. Rebuilding overwrites the copies of the figures and output documents. Comparison normalizes text line endings and decompresses the knot tables. Floating-point differences between platforms should be assessed using the numerical checks as well as the comparison log.
