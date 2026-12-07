# 统计课堂53：Scheffé 线性对比新手练习

本项目复算第53篇的三组工艺比较。数据是为本篇构造的假设教学数据：三种工艺 A、B、C 的力值读数（单位：N）；每一行是一个独立试件，`id` 是试件编号，`group` 是工艺，`force_N` 是读数。分析假设各观测相互独立、三组误差方差相同（common variance），正态分布是本次精确演算模型的假设。没有缺失值；改动数据后请保留这些分析前提。

## 从解压到第一次运行

1. 完整下载并解压本文件夹，不要只下载某一个脚本。
2. R 用户在 RStudio 打开 `统计课堂53.Rproj`；Python 用户在 Spyder 打开项目文件夹；MATLAB 用户把 Current Folder 设为本项目根目录。Current Folder 是当前相对路径位置，不等于永久修改搜索路径。
3. 先打开对应语言的脚本，只运行第一节，确认能看到数据列名、前几行、组均值和样本量；RStudio 选中本节代码后用 Ctrl+Enter（macOS 为 Cmd+Return）运行，Spyder 用 Ctrl+Enter 运行当前小节，MATLAB 用 Run Section；再按顺序运行后面各节。全文运行分别使用 Source、F5、Run。
4. 核对基准结果：SSE=30，ν=12，MSE=2.5；第三行（`(-1, 0.5, 0.5)`）估计为 2，SE 约 0.87201873，普通 P 约 0.04067109，Scheffé 调整 P 约 0.11292793。
5. 第一次跑通后，把 `alpha=0.05` 改为 `0.01`，观察置信区间和判断如何变化；把 alpha 改回 0.05，再把第三行系数改为 `(-1, 0.4, 0.6)`，这是“B 占四成、C 占六成”的预先指定方案，不是按样本人数自动池化。最后再全文运行一次。

## 三套入口

- RStudio：`代码/scheffe.R`，按 `##` 小节运行，或最后用 Source 全文运行。R 只用基础 `stats`。
- Spyder：`代码/scheffe.py`，按 `# %%` 小节运行，或按 F5 全文运行。脚本不依赖 `__file__`；从项目根目录或 `代码` 目录运行都能寻找 `data.csv`。安装依赖：在Spyder所使用的Python环境中，进入项目根目录，执行 `python -m pip install -r requirements.txt`。
- MATLAB：`代码/scheffe.m`，按 `%%` 小节运行，或在项目根目录执行 `run('代码/scheffe.m')`。需要 Statistics and Machine Learning Toolbox 的 `tinv`、`tcdf`、`finv`、`fcdf`。

完整项目目录：<https://github.com/fuyuming/statistics-classroom/tree/main/stats_classroom/article53_scheffe>；本篇 ZIP：<https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article53_scheffe/%E7%AC%AC53%E7%AF%87%E7%BB%83%E4%B9%A0.zip>。

## 读懂计算

系数向量按 A、B、C 排列。`(-1, 0.5, 0.5)` 的系数和为 0，所以估计量是 `-均值A + 0.5均值B + 0.5均值C`。标准误使用 `sqrt(MSE * Σ(c²/n))`：平方是逐元素平方，`n` 是各组样本数；不等组量时，等权平均（0.5、0.5）和按人数池化（本数据为 0.4、0.6）是两个不同的科学问题。普通 t 区间只作单个对比参考；Scheffé 共同临界值保护所有零和线性对比。整体 ANOVA F 只回答“三组是否全相同”，不等于某一个对比的 Scheffé 结果。

脚本各节的输出含义：第一节显示字段、示例行、组均值和样本量；第二节显示组内平方和 SSE、自由度 ν 和共同方差估计 MSE；第三、四节显示每个对比的估计、SE、t、普通 P、普通区间、Scheffé 调整 P 和 Scheffé 区间；第五节按当前 alpha 动态给出普通 t 与 Scheffé 的拒绝判断，并显示整体 ANOVA F。每个对比的 H0 是该加权均值差等于 0；Scheffé 调整 P 是整族校准表达式，不是声称单项统计量本身服从新的 F 分布。

## 项目文件与结果

`data.csv` 是唯一共享输入；三语脚本使用相同数据、系数和公式。脚本默认只在控制台显示结果，不自动保存或覆盖文件；`results/基准结果.csv` 是本数据、alpha=0.05 的实际基准表；`results/结果说明.md` 用三行数字解释普通 t 与 Scheffé 的结论。

## 怎样对照结果列？

`estimate` 是当前系数对应的均数差估计（N），`SE` 是它的标准误（N），`t` 是两者之比。`p_t`、`t_low`、`t_high` 分别是普通双侧t的P值、区间下限与上限；`p_scheffe`、`scheffe_low`、`scheffe_high` 是Scheffé调整P和同时区间的两个端点。MATLAB表中的 `estimate_N`、`SE_N`、`t_value` 对应前三个量。

默认alpha=0.05时，三行Scheffé 95%同时区间分别为1.04332769～6.95667231 N、−2.66890215～2.66890215 N、−0.43081969～4.43081969 N。只有第一行区间在零以上；第三行普通t区间在零以上，Scheffé同时区间跨零，这正是正文表3与图1比较的结果。

如果使用整个仓库ZIP，解压后进入 `statistics-classroom-main/stats_classroom/article53_scheffe/练习项目`，再按上面的步骤运行。

控制台显示的小数位数随软件设置略有不同，计算使用完整精度；基准CSV保留八位小数，便于逐列对照。
