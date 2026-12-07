# 统计课堂54练习：分类变量进入线性回归

本项目用同一份 `data.csv` 复算正文的三种手柄例。每人使用一种手柄完成一次任务，`seconds` 是用时（秒）；A、B、C是分类组别，不应把组名编号当作连续剂量。三套脚本均为UTF-8，只在控制台显示结果，不保存文件、不作图。任选R、Python或MATLAB一种即可。

## 解压后先打开哪个文件

- **R/RStudio**：完整解压后进入`练习项目`目录，双击 `统计课堂54.Rproj`，打开 `代码/factorial_regression.R`。从第1节开始逐节运行（macOS Cmd+Enter、Windows Ctrl+Enter），也可用Source运行全文件。只用基础R，无需安装额外R包。
- **Python/Spyder**：把本项目根目录设为Spyder工作目录，打开 `代码/factorial_regression.py`，从第1个 `# %%` 开始逐节运行（Shift+Enter）或F5运行全文件。命令行可在项目根目录运行 `python 代码/factorial_regression.py`。首次使用请在当前解释器环境运行 `python -m pip install -r requirements.txt`；需要NumPy、pandas、SciPy、statsmodels。
- **MATLAB**：把本项目根目录设为Current Folder，打开 `代码/factorial_regression.m`，从第1个 `%%` 开始逐节运行或直接Run；也可运行 `matlab -batch "run('代码/factorial_regression.m')"`。需要Statistics and Machine Learning Toolbox。加入搜索路径不等于设置Current Folder。

R/Python按节运行时依赖前面各节已创建的变量；MATLAB同样按顺序运行。整文件运行时，R和Python会按脚本位置寻找 `data.csv`，MATLAB会按 `mfilename` 寻找数据，因此不依赖绝对路径。Spyder若没有 `__file__`，请先把项目根目录设为工作目录。

## 数据字段与六节对应正文

`data.csv`含12行：`id`为受试者编号，`group`为A/B/C手柄型号，`seconds`为用时（秒）。数据是本篇为讲解构造的完整读数，没有缺失值；脚本第1节会打印原表、字段、各组样本量和均数。

1. **读入与描述**：检查字段，按当前数据计算A、B、C的样本量和均数。
2. **两列指示变量**：展示 `I_B`、`I_C` 的0/1编码；A=(0,0)、B=(1,0)、C=(0,1)。
3. **A为参照**：用原生 `lm`、`ols().fit()` 或 `fitlm` 拟合；打印截距、B−A、C−A及12人的观测、拟合值、残差。随后只取A组，比较把所有A组人都预测为当前均数、或把共同拟合值上移1秒时的残差平方和；均数处SSE最小，偏离1秒的增加量由当前A组人数计算。
   脚本显式建立的 `I_B`、`I_C`，与正文R片段把 `group` 设为因子后自动生成的 `groupB`、`groupC`，是同一对0/1列，因此系数6、5相同。
4. **换参照组**：分别以B、C为参照重拟合；打印系数，并用当前数据计算A/B及A/C参照的拟合值与残差最大差。C参照预期为截距47、A−C=−5、B−C=1，但脚本不硬编码这些结果。
5. **整体F**：比较只含截距模型与三组模型，打印两者SSE、SSB、模型/误差自由度、MSE、F和P，并用原生模型返回值交叉核对。F检验的是三个总体均数是否全相等，不是某一行系数的t平方。
6. **指定C−B**：用三组模型当前MSE和当前B、C样本量计算均数差、SE、t、双侧P及未调整95%CI；`0.975`是双侧0.05区间的正侧分位点。

最大差接近0即表示在计算精度内相同；例如1e-14是浮点舍入误差。

## 本题首次运行应看到

|量|预期值（由当前CSV实际计算）|
|---|---:|
|A、B、C组均数|42、48、47秒|
|A参照：截距、B−A、C−A|42、6、5秒|
|B参照：截距、A−B、C−B|48、−6、−1秒|
|C参照：截距、A−C、B−C|47、−5、1秒|
|共同均数模型SSE|106.6666667秒²|
|三组模型SSE；SSB|24；82.6666667秒²|
|F；df；P|15.5；(2,9)；0.001215686|
|C−B；SE；t；双侧P|−1秒；1.154700；−0.866025；0.408969|
|C−B未调整95%CI|（−3.612114，1.612114）秒|
|A组共同拟合值为均数/均数+1秒时SSE|8；12秒²（原始数据）|

这些数字是独立核对值，不是脚本中的固定输出。脚本从输入重新计算；若改变某个用时或各组人数，均数、系数、SSE、F及区间会随之改变（本项目保留A、B、C三组名称）。

## 动手改一次

在副本中把C组第一个读数45改成46，重新从第1节运行。观察C均数、C−A/C−B系数和指定比较的CI怎样改变；不要把改数据当成追求显著性的操作。也可在第4节先只读C参照系数，预测应看到哪一个截距和哪两个差值，再运行核对。

## 每种语言实际调用什么

|语言|主要函数|依赖|
|---|---|---|
|R|`read.csv`、`lm`、`pf`、`pt`、`qt`|基础R|
|Python|`pandas.read_csv`、`statsmodels.formula.api.ols`、`scipy.stats.f.sf`、`scipy.stats.t.sf/ppf`|`requirements.txt`中的NumPy、pandas、SciPy、statsmodels|
|MATLAB|`readtable`、`fitlm`、`predict`、`fcdf`、`tcdf`、`tinv`|MATLAB及Statistics and Machine Learning Toolbox|

三套代码各自在本语言中完成读取、拟合和推断，不调用另一种语言。
