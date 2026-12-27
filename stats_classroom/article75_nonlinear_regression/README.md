# 从线性回归到非线性回归：拟合出来是曲线，就一定是非线性回归吗？

[下载第75篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article75_nonlinear_regression/article75-exercises.zip) · [分节说明](练习项目/README.md) · [全部练习文件](练习项目/) · [三语结果对照](results/comparison.csv)

同一组底物浓度与反应初速，可以拟合出抛物线，也可以拟合出逐渐趋于平台的米氏曲线。先把初速遮住，只看浓度，哪些列可以在拟合前算好？当米氏常数 K 也需要从数据估计时，答案会怎样变？

## 从哪里开始

完整解压 ZIP，进入“练习项目”。任选一种语言，从问题1依次运行到问题6。脚本与 [treated.csv](练习项目/treated.csv) 要放在一起。表中12条记录为 R 自带的 [Puromycin 数据](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/Puromycin.html)中处理组的全部读数，浓度单位为 ppm，反应初速单位为 counts/min/min。

| 语言 | 主脚本 | 运行准备 |
| --- | --- | --- |
| R | [run75.R](练习项目/run75.R) | 在 RStudio 中打开 [统计课堂75.Rproj](练习项目/统计课堂75.Rproj)，使用 R 自带的包。 |
| Python | [run75.py](练习项目/run75.py) | 执行 `python -m pip install -r requirements.txt` 安装[依赖](练习项目/requirements.txt)，在 Spyder 中逐节运行。 |
| MATLAB | [run75.m](练习项目/run75.m) | 将当前文件夹切换到“练习项目”，使用基础 MATLAB。 |

## 先核对这几步

- **问题1、2**　看直线两端和中间的残差符号。加上浓度的平方后，0.11 ppm 处的二次回归拟合值约为113.72。
- **问题3、4**　把 K 固定为0.06 ppm，只估计上限 V，得到约209.99。接着把0.06用作 K 的初始值，V 从200起步。复算高斯－牛顿第一步后，残差平方和（RSS）由1835.34降到1195.67。每轮都用新参数检查收敛情况。用本例的 R 代码，第5轮达到收敛标准，停止迭代。最终 V 约为212.68，K 约为0.06412 ppm。再换一组起点检查结果。
- **问题5、6**　逐行看残差，同一档两个读数的变化方向可能不同。最后对比0.80、1.10和1.50 ppm 处的两组预测，判断哪一组预测用到了观测范围以外的浓度。

[结果对照表](results/comparison.csv)列出三份脚本的26项结果。起点一为 V＝200、K＝0.06，起点二为 V＝300、K＝0.15。表末三项是用解析偏导数复算的高斯－牛顿第一步。三种软件使用的求解器和停止条件不尽相同，估计值末位可能有差异。详细读法见[分节说明](练习项目/README.md)。
