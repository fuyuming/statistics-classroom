# 统计课堂55：球形性与 Greenhouse–Geisser 校正

本练习使用8人×4声音条件反应率（单位：%）。数据来源：颜艳、王彤《医学统计学》第5版例8-9；原题采用Friedman检验，本练习借用同一张表演示重复测量方差分析、球形性与GG校正。每行四个数属于同一名受试者。

## 运行前准备

1. 解压后进入`统计课堂55_三语练习/`根目录。RStudio打开`统计课堂55.Rproj`，并先安装`rstatix`（`install.packages("rstatix")`）；MATLAB把同一目录设为Current Folder。Python安装`requirements.txt`中的`pandas`、`numpy`、`scipy`、`statsmodels`。
2. R从`代码/sphericity_gg.R`的“---- 1”至“---- 7”依次运行；Python在Spyder打开`代码/sphericity_gg.py`，把当前工作目录设为本目录，从第1个`# %%`至第7个`# %%`依次运行；MATLAB打开`代码/sphericity_gg.m`，按`%% 1`至`%% 7`运行。第一节只读取数据和参数，后续节依赖前面已创建的变量。
3. Python脚本不依赖`__file__`：会从当前目录向上寻找`数据/四种声音条件反应率.csv`。R在打开Rproj后的项目根目录读取数据。MATLAB以Current Folder为当前目录，整文件运行也可按脚本位置找到数据；仅将目录加入搜索路径并不等于设置Current Folder。三语默认只打印结果，不创建运行结果文件。

## 依赖安装与第一步

R在RStudio控制台运行`install.packages("rstatix")`。打开本项目Rproj后，`getwd()`应指向含README与数据文件夹的项目根目录。项目按UTF-8读取源文件，启动时不载入旧工作区。从脚本第1节开始运行。

Python在Spyder所用的同一个环境中打开终端，进入项目根目录，运行`python -m pip install -r requirements.txt`。随后在Spyder设置当前工作目录，先运行第1节，再逐节向下。安装或解释器选择可参考[R快速入门](https://mp.weixin.qq.com/s/lFp44paco_tPUeeT2YeUyw)及[Python与MATLAB快速入门](https://mp.weixin.qq.com/s/U9u2L8d8fuyjFAMSVmkUDg)，正文所需计算不依赖这些前篇。

MATLAB需要Statistics and Machine Learning Toolbox；把解压目录设为Current Folder后打开脚本。使用“Run Section”从第1节到第7节运行；全部理解后再用“Run”运行整文件。

## 七个分节在做什么

1. 读取原始表，打印字段、前几行和样本维度。
2. 打印条件均数/个人均数，分解总平方和，计算普通F和P，并与原生重复测量函数核对。Python的`AnovaRM`只核对未校正F/P，不会自动给出GG结果；R的`rstatix`与MATLAB原生函数分别核对GG字段。
3. 计算六对同人差值方差和`cov(A,B)`，说明球形性关注差值而非单列方差。
4. 去掉个人均值得到`z`，计算`V=cov(z)`、`trace(V)`、`sum(V^2)`和GG epsilon；两个自由度都乘以epsilon。
5. 计算GG右尾P，并给出Mauchly一阶近似（MATLAB口径）和含二阶项近似（R口径）；两者是不同近似，不应强行相同。
6. 打印三个正特征值及`nu=(sum(lambda))^2/sum(lambda^2)`，用于理解正文中的方向方差和矩匹配。
7. 只在内存副本中反转D列行顺序。先逐对比较前后六种差值方差，再核对F、epsilon、GG自由度和P，并用同一α判断两次整体检验。原CSV保持原顺序。

原表应得到`F=9.33603708`、`epsilon_GG=0.6774634161`、`P_GG=0.00249379093`；反转D列应得到`F=5`、`epsilon_GG=0.494917707`、GG自由度约为`(1.48475, 10.39327)`、`P_GG=0.037680758`。核对输出时，不涉及D的三对差值方差应保持不变；两次GG检验在α＝0.05下均拒绝四个总体均数相等。这些数值由当前输入计算，修改数据后结论也会随之变化；统一乘10会改变均数/方差的尺度，但因F比值与协方差矩阵按同一比例缩放，F、epsilon和P应保持不变，可作为单位换算核对。`alpha=.05`仅用于结论判断，代码中的`tol=1e-10`只用于浮点数核对。

## 常见问题

- Python按节运行报找不到数据：把Spyder当前工作目录改为`统计课堂55_三语练习/`，先运行第1节。
- R找不到数据：在RStudio打开`统计课堂55.Rproj`后从项目根目录Source。
- MATLAB找不到数据：把MATLAB Current Folder改为项目根目录；需要Statistics and Machine Learning Toolbox（`fitrm`、`ranova`、`epsilon`、`mauchly`）。
