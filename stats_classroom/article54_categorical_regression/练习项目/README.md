# 统计课堂54练习：分类变量进入线性回归

本项目用第12课“组织工程支架压缩模量”例题复算四种孔结构设计。材料和外形尺寸相同，A1–A4每种独立制备5个试件，随机安排制备与测试顺序，统一测有效压缩模量（MPa）。数据参照李春喜《生物统计学》第6版例7-1，课堂情境为改编练习，不是真实工程研究数据。`data.csv`含20行、`group`和`modulus`两列；脚本另加CSV行号`id`供逐件对照。

## 解压后先打开哪个文件

- **R/RStudio**：双击`统计课堂54.Rproj`，打开`代码/factorial_regression.R`，从第1节逐节运行（macOS Cmd+Enter、Windows Ctrl+Enter），也可Source整文件。只用基础R。
- **Python/Spyder**：把项目根目录设为工作目录，打开`代码/factorial_regression.py`，从第1个`# %%`逐节运行或F5整文件；命令行在项目根目录运行`python 代码/factorial_regression.py`。首次使用在当前解释器运行`python -m pip install -r requirements.txt`，需要pandas、SciPy、statsmodels。
- **MATLAB**：把项目根目录设为Current Folder，打开`代码/factorial_regression.m`，从第1个`%%`逐节运行或直接Run；也可运行`matlab -batch "run('代码/factorial_regression.m')"`。需要Statistics and Machine Learning Toolbox。加入搜索路径不等于设置Current Folder。

整文件运行时R/Python按脚本位置寻找CSV，MATLAB按`mfilename`寻找数据；Spyder无`__file__`时请先设项目根目录。三套脚本只打印结果，不自动保存文件、不作图。

## 六节怎样对应正文

1. 读取共享CSV，解释`group`（A1–A4）、`modulus`（MPa），添加行号`id`，打印20个观测、各组n与均数。
2. 以A1为参照，显式建立三列指示变量`I_A2`、`I_A3`、`I_A4`；它们共同表示一个四水平分类因素。
3. 用原生`lm`、`ols().fit()`或`fitlm`拟合，打印A1截距、A2/A3/A4相对A1系数，以及20个观测、拟合值和残差。随后比较A1组共同拟合值为当前均数、均数+1 MPa时的残差平方和，说明均数使SSE最小。
4. 改用A2及A4作参照，打印各自三个差值，并逐件核对预测和残差不变；极小浮点差以最大绝对差显示。
5. 比较只含截距模型与四组模型，打印SSE、SSB、SST、模型/误差自由度、MSE、F、P，并用原生模型返回值交叉核对。只含截距模型把全部观测用一个总均数拟合，因此其SSE就是总平方和SST=22.3055；四组模型的SSE=6.856。结论由当前P与alpha=0.05动态生成。
6. 指定A3−A2，使用四组合并MSE和当前两组n计算SE、t、双侧P及未调整95%CI；`0.975`是双侧0.05区间的正侧分位点。

## 本题首次运行预期

|量|预期值（脚本从当前CSV计算）|
|---|---:|
|A1、A2、A3、A4均数（MPa）|18.52、17.28、17.42、16.04|
|A1参照系数|18.52、−1.24、−1.10、−2.48|
|A2参照系数|17.28、+1.24、+0.14、−1.24|
|A4参照系数|16.04、+2.48、+1.24、+1.38|
|A1共同拟合值均数/均数+1时SSE|18.52/0.408、19.52/5.408|
|SST；SSB；四组模型SSE|22.3055；15.4495；6.856|
|F；df；P|12.01828082458；(3,16)；0.000226687541775|
|A3−A2；SE；t；双侧P|0.14；0.41400483089；0.33816030528；0.73963887862|
|A3−A2未调整95%CI|（−0.73765103491，1.01765103491）MPa|

预期值只用于独立核对，不是脚本硬编码。

## 两步变式练习

1. **先读A4参照**：不改数据，运行第4节，先写下你预计的截距及A1、A2、A3三个差值，再与脚本输出核对；同时确认每件试件的预测和残差只存在浮点舍入差。
2. **再改一个读数**：在副本中把A3首个17.3改为17.4，从第1节重新运行。观察A3均数、A1/A2/A4参照系数、SSE、F和A3−A2区间如何随输入改变。

## 每种语言主要函数

|语言|主要函数|依赖|
|---|---|---|
|R|`read.csv`、`lm`、`pf`、`pt`、`qt`|基础R|
|Python|`pandas.read_csv`、`statsmodels.formula.api.ols`、`scipy.stats.sf/ppf`|`requirements.txt`|
|MATLAB|`readtable`、`fitlm`、`predict`、`fcdf`、`tcdf`、`tinv`|MATLAB及Statistics and Machine Learning Toolbox|

三套代码各自在本语言中完成读取、指示变量编码、普通最小二乘拟合和推断，不调用另一种语言。
