# 统计课堂 73　体重的 VIF 最高，为什么最后留下了它？——共线性与解释变量的选择

这里用同一批成人体检资料回答两道题，再做一次变量筛选。假设两组人都是40岁、身高1.70米。一组体重65公斤，另一组75公斤。用三种方程分别估计75公斤组减65公斤组的平均收缩压差，最后看软件会选哪一个。任选一种语言，从问题1往下做。在同一个会话内运行各节，前面建立的对象后面还要用。请保留原始 CSV。

## 打开和运行

完整解压，把工作目录切到含 adult_bp.csv 的“练习项目”文件夹。不要在 ZIP 里双击脚本。

- R 用户双击“统计课堂73.Rproj”，在 RStudio 中打开 run73.R。首次使用在 Console 依次运行下列两行。安装完成后从问题1开始，把光标放到对应一节，选择 Code 菜单的 Run Region 和 Run Code Section，或者选中整节后按 Ctrl + Enter，Mac 用 Command + Enter。文字结果看 Console，图看 Plots。需要一次运行整份时，在 Source 菜单中选 Source with Echo。
  
      packages <- c("car", "performance", "see")
      install.packages(packages)

- Python 用户先在终端进入当前文件夹，用 python -m pip install -r requirements.txt 安装依赖。在 Spyder 打开练习项目文件夹和 run73.py，按 # %% 分节，用 Ctrl + Enter 运行当前节，F5 运行整份。其他编辑器也可用支持分节的交互窗口。需要看某个中间对象时，选中单独写着它名字的那一行运行，或在变量查看器中点开。普通终端整跑 .py 文件不会像交互窗口那样自动显示表格，遇到图窗可先关闭再继续。
- MATLAB 用户需要 Statistics and Machine Learning Toolbox。把“当前文件夹”切到这里，打开 run73.m，按 %% 分节，从第一节开始依次选择“运行节”。只把文件加入搜索路径不会切换当前文件夹。需要整份执行时点“运行”。结果在命令行窗口和工作区，图在图窗。若当前路径中有中文，请保留文件的 UTF-8 编码。

## 资料和变量

adult_bp.csv 与[第72篇练习项目](https://github.com/fuyuming/statistics-classroom/tree/main/stats_classroom/article72_multiple_linear_regression)相同，来自 [Nahhas 教材附录 A](https://bookdown.org/rwnahhas/RMPH/appendix-datasets.html) 的 NHANES 2017—2018 成人教学子样本。每人一行。age 为年龄（岁），weight 为体重（kg），bmi 为体质指数（kg/m²），height 为身高（cm），sbp 为收缩压（mmHg）。分析直接用原表的 BMI，换算例题才将身高改用米。数据有测量和舍入精度，手算值不必和每条记录完全相等。

五列中有缺失的整行只在开始排除一次。这里演示未加权回归，不能直接当作全美成人的估计。只取完整记录也可能引入选择偏倚。

## 依次做七个问题

1. 核对样本。先看 adult_head（原始表前6行），再看 adult_raw 有1000行，完整对象 adult 有951行。49人至少缺一项，有些人不止一项缺失。后面所有方程都用 adult。
2. 读图1、图2。先在 full_cf 找同一个模型中的 weight 和 bmi，分别约为0.370712和−0.509301。用 full_vif 核对四项 VIF。full_ci 另外给出四项模型的系数区间。R 画正文原图，Python 与 MATLAB 用同一组 VIF 画对数刻度散点图，按各自模型的列序排列，比较时找名字。
3. 算体重还剩多少变异。图3中 weight_tss 和 weight_rss 分别约为506770.2和5704.611，单位都是 kg²。用后一个除以前一个，对照 tolerance。weight_r2 约为0.988743，tolerance 约为0.011257，weight_vif 约为88.84，se_factor 约为9.43。这里的残差是实测体重减拟合体重。
4. 对照图4、图5。两次都从图1出发。只去掉身高，查看 `vif_no_height`，年龄、体重和 BMI 的 VIF 依次约为1.01、4.79、4.79。这个方程中，解释体重系数时要固定年龄和 BMI，身高却可以不同。甲要固定年龄和身高，所以回到图1，只去掉 BMI。查看 `vif_weight` 中体重的 VIF，约为1.27。再看 `cf_weight` 中体重的斜率。把斜率和区间两端都乘10，核对 `diff10` 和 `ci10`，得到约1.91 mmHg，95%置信区间约1.43～2.40 mmHg。
5. 回答乙的问题。图6中 bmi 对应的系数 diff_bmi 约0.529，ci_bmi 给出每高1 kg/m²对应的区间。此时方程里没有单列体重。
6. 对照表2。先看 height_m 为1.70时的 delta_bmi。全模型的 weight_part 和 bmi_part 来自同一方程，约为3.7071和−1.7623。相加得到 via_full。按 via_full、via_weight、via_bmi 的顺序，应得到约1.94、1.91、1.83 mmHg。把本节赋值处的1.70改为1.60，只重跑本节，BMI 差变为3.90625，三个结果依次约为1.72、1.91、2.07 mmHg。想一想，为什么只有中间一个保持不变？改回1.70可恢复原例。
7. 对照图7～9筛选。base 只含年龄和身高，weight 和 bmi 分别在 base 上加一项，full 两项都加。R 的 step 显示每轮可选操作，forward、backward、both 是最后拟合对象。Python、MATLAB 先看 `forward_first`，找出三个候选中 AIC 最小的一行，再逐轮比较每步允许加减一项的模型。choices 存各轮候选表，paths 只存走过的模型。Python 看 choices["both"]，MATLAB 看 choices{3}{2}，找双向第二轮为什么有三行。各软件用 n × ln(RSS/n) + 2p，p 含截距，去掉相同常数，与 step 的输出一致。四个值依次约为5272.23、5214.90、5217.40、5216.12。不要直接拿不同软件含常数的 AIC 绝对值来核对。

## 做完再想

先读图9第二张表。当前方程已有体重，只有加上 BMI 的那一行含有 BMI，去掉体重同时加入 BMI 需要改两项。这张表里看不到单独保留 BMI 的方程。

重新出题，规定年龄、身高、BMI 三项必留，只有体重可选。此时比较 bmi 和 full，AIC 分别约为5217.40和5216.12，按 AIC 会再加体重。乙想在同年龄、同身高的人之间直接用 BMI 系数比较收缩压，体重必须能跟着 BMI 变化。若要读一个系数就回答乙，应一开始就选问题5的方程。若用 full，需同时计算体重和 BMI 两项的变化。

用这批资料筛选后再照用常规区间，没有计入选择带来的不确定性。
