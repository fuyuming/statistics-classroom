# 第53篇练习：Scheffé两两比较

对应文章《Scheffé多重比较：统计量怎样计算，为什么用F分布？》。从原始读数计算B−A、C−A、B−C，依次核对共同MSE、均数差标准误、t、F_scheffe、调整P和同时区间。第七节把同样三对比较换到Tukey–Kramer的q尺度，对照两种方法的门槛、调整P和区间。任选R、Python、MATLAB中的一种练习即可。

## 下载、打开，再按节运行

1. 完整下载ZIP并解压，进入“第53篇Scheffe练习”，确认能看到本README、data.csv和“代码”文件夹。
2. R：在RStudio打开“统计课堂53.Rproj”，再打开“代码/scheffe.R”。R自带的stats已足够，不用另装包。
3. Python：在Spyder打开项目文件夹及“代码/scheffe.py”。使用numpy、pandas、scipy；第一次运行前，在Spyder所用解释器对应的终端环境进入项目根目录，执行 `python -m pip install -r requirements.txt`。需要确认解释器时，可在Spyder控制台依次运行 `import sys`、`print(sys.executable)`。
4. MATLAB：将Current Folder设为项目根目录，打开“代码/scheffe.m”。需要Statistics and Machine Learning Toolbox，脚本使用tinv、tcdf、finv、fcdf，以及anova1和multcompare。Current Folder决定相对路径从哪里起算，不需要永久修改搜索路径。
5. 从编号1的小节开始。RStudio选中本节代码，用Ctrl+Enter运行（macOS为Cmd+Return）；Spyder把光标放在小节中，用Ctrl+Enter；MATLAB用Run Section。确认首节显示了数据和组均数，再从上到下运行后续各节。
6. 全部跑通后，RStudio可用Source，Spyder按F5，MATLAB用Run，从头完整运行。三套脚本也支持把工作目录设为“代码”目录；Python分节运行不依赖`__file__`。

脚本使用UTF-8，只在控制台或命令窗口显示结果，不自动保存、覆盖随包的基准文件。命令行备选入口是在项目根目录运行 `Rscript 代码/scheffe.R`、`python 代码/scheffe.py`；MATLAB为 `run('代码/scheffe.m')`。

## 数据是什么？

`data.csv`是为本篇构造的假设教学数据，不是真实实验记录。每行一个独立试件：

- `id`：试件编号。
- `group`：工艺A、B或C，分别有5、4、6件。
- `force_N`：断裂力读数，单位N。

数据没有缺失值，组内样本方差分别为2.5、8/3和2.4 N²。分析采用独立、正态、共同误差方差模型；共同均方误差MSE由三组各自内部的残差计算，不是把所有读数混在一起求方差。

## 七节的输出怎样读？

第一节显示原始字段、示例行、组均数和件数；第二节计算误差平方和SSE与误差自由度ν，再用SSE/ν得到均方误差MSE。基准结果为A/B/C均数20/24/20 N，SSE=30 N²，ν=12，MSE=2.5 N²。

第三节直接取两组均数相减。`estimate_N`是差值估计，`SE_N`是该差的标准误，单位均为N；`t`为两者之比。`p_t`、`t_low`、`t_high`是普通双侧t的P和单项区间下、上限，作为对照。

第四节计算Scheffé共同临界倍数S、`F_scheffe=t²/(k−1)`，再得到`p_scheffe`和同时区间的`scheffe_low`、`scheffe_high`。k=3来自数据模型的组数，ν=12是误差自由度；它们不按结果表的行数改变。在对应两组总体均数相等的零假设及本篇模型前提下，单项t²服从F(1,ν)；F_scheffe是其缩放量，使用F(k−1,ν)的共同界限校准调整P。

Scheffé同时保护所有线性对比，范围包括多个组均数的加权差；本练习先用三项两两比较复算统计量，第七节再计算“B、C均数平均−A”。正文的原始研究应用另外展示了“一个组与另外两个组均数的平均作比较”的实际用法。

第五节按当前alpha给出判断。每行H0都是“对应两组总体均数相等”；ordinary_decision和scheffe_decision分别对应两种校准。

第七节把同三对比较换到已发表HSD常用的 studentized-range 统计量。令 q=sqrt(2)*abs(t)、qden=SE/sqrt(2)，Tukey–Kramer 区间为 estimate±qcrit*qden，其中 qcrit=q_{k,nu;1-alpha}，p_tukey 是 studentized range 右尾概率。本数据各组样本量不等，因此这里明确称 Tukey–Kramer，不称各组样本量相等时的HSD。k>2 时，固定一对的 q 值使用全组 q(k,nu) 界限校准，不把每个 q_ij 本身当作 q(k,nu) 分布。

第七节还打印 qcrit_scheffe=sqrt(2)*S，因为 F_scheffe=q²/[2(k−1)]；它与前面的 Scheffé 区间是同一门槛换到 q 尺度。R 用 qtukey/ptukey，Python 用 stats.studentized_range.ppf/sf。MATLAB使用anova1后的multcompare(...,'CType','tukey-kramer') 原生结果：第1/2列是组下标，第3/5列是区间，第4列是差，第6列是P；脚本按 stats.gnames 对齐方向，反向时取负并交换端点。q值仍由原t计算；q临界值由首个已按方向对齐的原生区间半宽除以qden反推。

第七节新增q、qcrit、p_tukey、tukey_low、tukey_high、qcrit_scheffe、tukey_decision和scheffe_q_decision列；脚本分别打印同一q的两套门槛与判断，以及两种方法各自的P和区间。

第七节对B、C两个工艺均数各取一半，再减去A。三个独立组的均数方差乘权重平方后相加，得到SE=sqrt(MSE*(1/nA+0.25/nB+0.25/nC))。结果保存在单独的avg_result，保留前面的三对比较；F、P及区间仍用同一Scheffé规则。

## 先核对默认结果，再改alpha

`p_scheffe`与`p_tukey`已分别包含Scheffé与Tukey–Kramer的多重比较调整，直接与alpha比较即可，不再对这三项P重复进行Bonferroni或Holm调整。

默认alpha=0.05，F临界值约3.88529383，S约2.78757738。三项Scheffé区间的同时覆盖率至少为95%。

B−A的q约5.33333333，Tukey–Kramer共同q门槛约3.77292897、调整P约0.00695407、区间约1.17030328～6.82969672 N。Scheffé换到q尺度的门槛约3.94222974，仍使用F界限计算自己的调整P；`scheffe_q_decision`应与`scheffe_decision`给出同样判断。

| 比较 | F_scheffe | 调整P | 同时区间（N） |
| --- | ---: | ---: | --- |
| B−A | 7.11111111 | 0.00918482 | 1.04332769～6.95667231 |
| C−A | 0 | 1 | −2.66890215～2.66890215 |
| B−C | 7.68000000 | 0.00711854 | 1.15494075～6.84505925 |

第七节默认均数差为2 N，SE约0.87201873 N，F_scheffe约2.63013699、P约0.11292793，95%同时区间−0.43081969～4.43081969 N。等权的两个工艺均数平均为22 N，按4∶6合并原始读数则为21.6 N，目标不同。

前三项两两比较的完整数值见[基准结果CSV](results/基准结果.csv)，含两种区间和P；[结果说明](results/结果说明.md)解释三行判断。控制台显示位数随软件设置不同，内部计算使用完整精度。Tukey的q分位数由各软件数值近似求得，区间末位可能略有不同；本例99%时，三语区间端点的差约在0.0000032 N以内，不改变判断。基准CSV由Python输出，正文按展示位数核对即可。

第二遍把脚本第三节的alpha从0.05改为0.01，重新完整运行。观察F临界值、S和区间怎样变化，置信水平变为99%；再用新alpha判断是否拒绝H0。数据和方法未变，均数差、SE、t、F_scheffe以及普通t、Tukey–Kramer和Scheffé三种P的数值都不改变。本例B−A和B−C在0.01下仍被Scheffé检出；第七节的B、C均数平均相对A在0.05和0.01下均不被检出。

## 下载入口

本篇项目：https://github.com/fuyuming/statistics-classroom/tree/main/stats_classroom/article53_scheffe

本篇ZIP：https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article53_scheffe/%E7%AC%AC53%E7%AF%87%E7%BB%83%E4%B9%A0.zip

若下载整个仓库ZIP，解压后进入 `statistics-classroom-main/stats_classroom/article53_scheffe/练习项目`，再按上述步骤打开项目。
