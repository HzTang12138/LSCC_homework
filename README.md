# 基于 LSCC 光谱数据的月壤成分与成熟度估算

**Estimation of Lunar Soil Composition and Maturity Using LSCC Reflectance Spectra**

2026《遥感技术高级专题》作业二 | Python 数值复现项目

## 1. 项目简介

本项目利用 Lunar Soil Characterization Consortium（LSCC）的实验室月壤反射光谱，采用 Lucey et al. (2000) 和 Pieters et al. (2006) 的经验公式，估算 FeO、TiO₂、光学成熟度参数（OMAT）及 Iₛ/FeO，并与报告采用的实验室参考值进行比较。

研究包括三种光谱采样方法：直接单点采样（Point Sampling）、高斯响应重采样（Gaussian Resampling）和矩形响应重采样（Rectangular Resampling），用于评估采样方法对反演结果的影响。

## 2. 数据来源

原始光谱来自 Brown University Reflectance Experiment Laboratory（RELAB）的 LSCC 数据集：

- [LSCC 数据下载页面](https://sites.brown.edu/relab/lscc/)

| 样本编号 | 原始文件 | 用途 |
| --- | --- | --- |
| 10084 | `10084Kdata.txt` | Task 1 指定样本 |
| 15041 | `15041Kdata.txt` | Task 1 指定样本 |
| 12030 | `12030Kdata.txt` | Task 2 补充样本 |
| 71061 | `71061Kdata.txt` | Task 2 补充样本 |

统一采用 20–45 μm 粒径组。每个样本含 461 个波长采样点，波长范围为 300–2600 nm，间隔为 5 nm。重采样中心波长为 415、750、900、950 和 1000 nm。

## 3. 文件结构

```text
LSCC_V4_Reproduction/
├── README.md
├── requirements.txt
├── run_analysis.py
├── data/
│   ├── 10084Kdata.txt
│   ├── 15041Kdata.txt
│   ├── 12030Kdata.txt
│   └── 71061Kdata.txt
├── output/
│   ├── quality_control.csv
│   ├── spectra.csv
│   ├── band_reflectance.csv
│   ├── results.csv
│   ├── sensitivity.csv
│   └── ...（生成的 PNG 图表）
└── reference/
    ├── original_calculation.py
    ├── LSCC_four_sample_results.csv
    └── ...（报告存档图表）
```

`run_analysis.py` 是唯一需要运行的主程序。`reference/original_calculation.py` 是历史计算脚本，不需要执行。主程序在 Step 4 中读取 `reference/LSCC_four_sample_results.csv` 进行数值一致性检查，请保留该文件。

## 4. 运行环境

作者使用的环境：

- 操作系统：Windows
- 编辑器：Visual Studio Code（VS Code，版本 1.145.2，作者记录）
- Python 环境：Anaconda `base`
- Python 库：NumPy、Pandas、Matplotlib

依赖要求（与项目原有 `requirements.txt` 一致）：

| Python 库 | 最低版本 |
| --- | --- |
| NumPy | 1.24 |
| Pandas | 1.5 |
| Matplotlib | 3.6 |

具体 Python 版本可通过 `python --version` 查看。无需使用完全相同的 VS Code 版本，也可以使用其他兼容的 Python 环境。

## 5. 下载与环境配置

1. 在 GitHub 项目页面选择 **Code → Download ZIP**，解压到本地文件夹。
2. 打开 VS Code，选择 **File → Open Folder**，打开包含 `run_analysis.py` 的项目根目录。
3. 如未安装 Python 扩展，在 Extensions 中安装 Microsoft Python 扩展。
4. 按 `Ctrl+Shift+P`，选择 `Python: Select Interpreter`，选择 Anaconda 的 `base` 环境。
5. 点击 **Terminal → New Terminal**，在终端中确认当前环境和路径。

```powershell
conda activate base
python --version
python -m pip install -r requirements.txt
```

若 VS Code 终端无法识别 `conda`，可使用 Anaconda Prompt，激活 `base` 后通过 `cd` 进入项目根目录再运行上述 Python 命令。若使用其他已配置的 Python 环境，可跳过 `conda activate base`。

## 6. 分阶段复现

所有命令均在 VS Code 终端（或 Anaconda Prompt）中输入，而非写入 Python 源代码。

| 阶段 | 内容 | 终端命令 |
| --- | --- | --- |
| Step 1 | 读取数据与质量检查 | `python run_analysis.py --step 1` |
| Step 2 | 绘制原始光谱 | `python run_analysis.py --step 2` |
| Step 3 | 光谱采样与重采样 | `python run_analysis.py --step 3` |
| Step 4 | 经验公式计算 | `python run_analysis.py --step 4` |
| Step 5 | 实验室参考值比较与误差分析 | `python run_analysis.py --step 5` |
| Step 6 | 采样敏感性分析 | `python run_analysis.py --step 6` |

`--step N` 表示从 Step 1 执行至 Step N，而不是仅运行第 N 步。可以逐步执行并检查对应输出，也可以直接执行全部流程：

```bash
python run_analysis.py
```

### Step 1 — 数据读取与质量检查

读取四个 Tab 分隔的 TXT 文件，提取波长及 20–45 μm 粒径组的反射率，并检查采样点数、波长间隔及反射率有效性。

输出：`quality_control.csv`、`spectra.csv`。

### Step 2 — 原始光谱绘制

绘制四个样本的反射光谱，并标记五个目标中心波长。

输出：`spectra.png`。

### Step 3 — 光谱重采样

分别采用单点采样、高斯响应和矩形响应，通过线性插值及归一化梯形积分获取目标波段反射率。四个样本和三种采样方法共形成 12 组波段数据。

输出：`band_reflectance.csv`、`methods.png`、`bands.png`、`trapezoid.png`。

### Step 4 — 经验公式计算

根据波段反射率估算 FeO、TiO₂、OMAT 和 Iₛ/FeO，并计算相对于实验室参考值的偏差（OMAT 无独立实验室参考值）。程序自动将计算结果与 V4 存档 CSV 比较，数值检查的绝对容差为 `5.1e-10`。

输出：`results.csv`。

### Step 5 — 误差分析

使用矩形响应重采样结果，与报告采用的实验室参考值进行比较，分析成分反演偏差、成熟度指标关系及 FeO/OMAT 的光谱参数空间。

输出：`comparison.png`、`residual.png`、`maturity.png`、`selection.png`、`geometry.png`。

### Step 6 — 采样敏感性分析

以单点采样为基准，计算高斯响应和矩形响应结果的绝对差值及相对变化率，并绘制各样本的敏感性图。

输出：`sensitivity.csv`、`sensitivity.png`、`appendix_10084.png`、`appendix_15041.png`、`appendix_12030.png`、`appendix_71061.png`。

## 7. 结果复现与验证

所有新生成的文件均保存在 `output/` 文件夹。重复运行会覆盖同名输出文件；原始数据和 `reference/` 存档文件不受影响。由于项目可能已包含预先生成的输出，可查看文件修改时间确认本次运行生成的结果。

矩形响应重采样的预期结果（显示值经过四舍五入）：

| Sample | FeO (wt.%) | TiO₂ (wt.%) | OMAT | Iₛ/FeO |
| --- | ---: | ---: | ---: | ---: |
| 10084 | 21.05 | 20.16 | 0.2185 | 62.07 |
| 15041 | 20.15 | 10.18 | 0.2213 | 58.14 |
| 12030 | 16.94 | 4.72 | 0.4109 | 12.30 |
| 71061 | 18.02 | 7.87 | 0.3418 | 25.76 |

若 Step 4 输出 `Step 4: matches archived V4 numerical CSV to 9 decimals`，说明本次计算通过了与报告存档数据的数值一致性检查。该检查不代表经验模型本身已得到独立科学验证。

## 8. 方法局限性

- 高斯和矩形响应为名义波段响应的近似，不代表 Clementine 仪器实测响应函数。
- 实验室光谱与航天器遥感光谱在测量几何、辐射标定及光谱响应方面可能存在差异。
- 四个样本不足以对经验公式的普适性作统计推断；补充样本的随机抽取记录未得到确认。
- 实验室参考值沿用报告及存档代码中的数值，原始文献表格仍需最终核对。参考值未用于拟合或修正经验公式。
- 本项目复现报告中的数值计算和主要定量图表，绘图样式可能与 Word 报告有所不同。静态矿物概念图不由主程序生成。

## 9. 参考文献与致谢

- Brown University RELAB. Lunar Soil Characterization Consortium (LSCC). https://sites.brown.edu/relab/lscc/
- Lucey, P. G., Blewett, D. T., & Jolliff, B. L. (2000). Lunar iron and titanium abundance algorithms based on final processing of Clementine ultraviolet-visible images. *Journal of Geophysical Research: Planets*, 105, 20297–20305. https://doi.org/10.1029/1999JE001117
- Lucey, P. G., Blewett, D. T., Taylor, G. J., & Hawke, B. R. (2000). Imaging of lunar surface maturity. *Journal of Geophysical Research: Planets*, 105, 20377–20386. https://doi.org/10.1029/1999JE001110
- Pieters, C. M., et al. (2006). Lunar soil characterization consortium analyses: Pyroxene and maturity estimates derived from Clementine image data. *Icarus*, 184, 83–101.
- Taylor, L. A., et al. (2001). Lunar mare soils: Space weathering and the major effects of surface-correlated nanophase Fe. *Journal of Geophysical Research: Planets*, 106, 27985–27999. https://doi.org/10.1029/2000JE001402

本项目用于课程学习与科研方法复现。原始数据及经验模型的贡献归于相应研究团队；使用时请引用原始数据来源及文献。公开再分发第三方数据或图件前，请确认其使用条款。
后记：我一开始只想着点采样，ChatGPT告诉我试一下高斯采样和矩形采样，结果还真有点让我意外。我在报告里写了很多采样的东西，稍微有些偏离主题。不过这个作业非常有意思。
