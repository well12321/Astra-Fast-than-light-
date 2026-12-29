# 复算与校验 · Reproducing the calculations

[返回仓库首页 / Overview](README.md) · [中文逐项复算说明](research/复算说明.md) · [English manuscript](research/Onboard-gravitational-waves-EN.pdf)

## 先试一个算例 / Start with one example

解压后在含 `README.md` 的目录打开终端。以下两条命令只需 Python 3.12 的标准库，不安装依赖，不改动原数据。第一条检查发布包和表格行数，第二条独立计算第 12 页反例和第 16 页角向边界。

Open a terminal in the extracted folder containing `README.md`. The two commands below require only the Python 3.12 standard library. The first checks the distributed files and row counts. The second independently evaluates the timing example on page 12 and tests the angular boundary on page 16.

```sh
python -I -B -X utf8 verify.py
python -I -B -X utf8 benchmark/check.py --curve benchmark/spin_boundary.csv
```

Look for `−1.9222285345464`, `−1.9220831633157` and `+0.0001453712307` at `u = 75`. These are dimensionless first-order coefficients. Multiply by `SI.epsilon × SI.unit_seconds` in [summary.json](research/复算/结果/summary.json) to convert them to seconds. The outer segment starts later along the same unperturbed null ray.

## 重新计算全部数据 / Regenerate the results

已测试环境为 Windows x64 和 CPython 3.12.14。下列依赖清单覆盖主论文与两组补充检验。安装依赖需要可用的包源，复算本身离线完成。`fresh` 须是新目录，程序拒绝覆盖已有目录。

The tested environment uses Windows x64, CPython 3.12.14, NumPy 2.3.5, SciPy 1.16.3, SymPy 1.14.0, mpmath 1.3.0 and GWMemory 1.1.0. The [benchmark requirements](benchmark/requirements.txt) cover the model and both checks. After dependency installation all calculations run offline. Choose a new output directory each time. The bundled reference data remain unchanged.

### Windows PowerShell

```powershell
python -m venv .venv
& ".\.venv\Scripts\python.exe" -m pip install -r benchmark/requirements.txt
& ".\.venv\Scripts\python.exe" -I -B -X utf8 verify.py --reproduce fresh
```

### Linux / macOS

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r benchmark/requirements.txt
.venv/bin/python -I -B -X utf8 verify.py --reproduce fresh
```

### 预期输出 / What to check

| Output | Reference |
| --- | --- |
| `fresh/model/` | 31 CSV tables with 31,878 data rows plus one JSON summary. See [reference data](research/复算/结果/). |
| `benchmark/check.py` | The segment identity, a binary angular pattern, output truncation and the memory envelope, including 203 boundary samples and 1,000 deterministic mixed-mode tests. |
| `fresh/gw_cases.csv` | 287 synthetic cases at three output cutoffs, or 861 GWMemory evaluations. The largest absolute error with full degree-4 output is about 9.44 × 10⁻¹⁶. See [benchmark output](benchmark/gw_cases.csv). |

单独核查某一步时，可在已安装依赖的环境执行下列命令。先建一个空的 `manual` 目录，避免覆盖原始数据。

For a step-by-step run, use the environment above with `python` pointing to its interpreter. The following commands create a separate `manual` directory.

```sh
mkdir manual
python -I -B -X utf8 research/复算/run.py --out manual/model
python -I -B -X utf8 research/复算/核验.py --compare manual/model
python -I -B -X utf8 benchmark/gw_crosscheck.py --out manual/gw_cases.csv
```

## 如何查错 / Reading differences

- `SHA256SUMS` covers the released files except itself. The two original Chinese manifests keep their original scope. When using Git, preserve line endings with `git -c core.autocrlf=false clone https://github.com/well12321/Astra-Fast-than-light-.git`. The GitHub source ZIP also avoids checkout conversions.
- 运行前出现校验差异，先检查解压出的文件是否齐全、文件名及换行是否发生变化。复算后只有最后几位不同，可检查数值库、处理器和运算顺序。请保留两份结果，对照附录 B 至 E 的误差界、符号与收敛条件。
- The byte comparison is deliberately strict. Floating-point libraries and hardware can change the last digits. Compare the regenerated files to the reference tables and the error bounds in Appendices B–E before interpreting a mismatch. The English shell commands for Linux and macOS are provided for portability. The recorded byte comparisons were made on Windows.
- The benchmark tests the memory of ideal quadrupole **inputs**. The three choices of maximum **output** degree change the recovered quantity. With `eta = −0.2` the degree-2 value is 0.391230398218, above the 0.373505453370 bound. Including all terms through degree 4 gives 0.365148371670. See the [test report](benchmark/贡献评估与检验算例.md). This comparison uses synthetic data and supplies no experimental evidence of propulsion.

## 重绘六幅插图 / Recreate the six figures

这一步可选。英文版优先使用 Times New Roman，也支持常见路径下的 Liberation Serif 或 DejaVu Serif。中文版绘图依赖 Windows 字体。字体差异会影响像素。

Using the same virtual environment, install Pillow only if you want to regenerate the figures. The English script tries Times New Roman, Liberation Serif and DejaVu Serif at common font locations. The Chinese script expects Windows fonts. Image pixels may vary with the font installation.

```sh
python -m pip install Pillow==13.0.0
python -I -B -X utf8 research/复算/figures_en.py fresh/figures-en --data fresh/model
python -I -B -X utf8 research/复算/figures.py fresh/figures-zh --data fresh/model
```

## Paper-to-code index

| Manuscript | Modules under [research/复算](research/复算/) | Useful outputs |
| --- | --- | --- |
| §§2–3, Appendix A | `source_model`, `volume_identity`, `one_way`, `finite_link` | `stress`, `volume_identity`, `linear_links`, `displacement` |
| §4, Appendix B.1 | `sign_full`, `radar` | `threshold_candidates`, `whole_sign`, `radar_certificate` |
| §§5–6.2 | `train` | `long_sign`, `long_ripple`, `long_energy` |
| §§6.3–6.10 | `independent`, `tolerance`, `elastic` | `dual_certificate`, `dual_links`, `gain_band`, `summary.json` |
| §§7–9, Appendix C | `balance`, `einstein_check`, `finite_link`, `limits` | `memory_A`, `bondi_A`, `spin_boundary`, `asymptotic_clocks` |
| §10, Appendix D | `sequence`, `limits` | `balanced_orders`, `angular_matrix`, `temporal_bound` |
| §11, Appendix A.2 | `early_late`, `one_way` | `window_bounds`, `pair_recovery`, `late_light` |

An exact rerun confirms computational reproducibility in the tested environment. The first-arrival argument in §11 is an analytic domain-of-dependence argument. A numerical sample cannot establish it.
