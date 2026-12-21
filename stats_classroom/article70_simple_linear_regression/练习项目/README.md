# 统计课堂70：一元线性回归练习项目

本项目用教材例9-1的9名成年人数据，练习“年龄越大，平均胆固醇怎样变化”。先看完整原表，再逐人算离差和离差乘积，手算斜率与截距，用软件核验，估计40、41、50岁人群平均胆固醇，最后看41岁个体的纵向残差，并比较斜率0.05、0.09与最优斜率的RSS。

## 数据与运行

先把 ZIP 完整解压，进入 `练习项目` 文件夹。请把软件的工作目录设在这个文件夹，确保能直接读到 `age.csv`。`age.csv` 是共享原始数据，列为 `id`、`x_age_years`（岁）和 `y_cholesterol_mmol_L`（mmol/L），P01～P09 对应表1的第1～9人。

- R：使用R自带的 `stats` 包。命令行导出PDF需要R支持Cairo图形设备。打开 `run70.R`，从“问题1”依次运行。也可在本目录执行 `Rscript --vanilla run70.R`。在RStudio中执行后，环境窗格可查看 `step_table`、`manual_coefficients`、`age_estimates`、`residual_table`、`rss_comparison`。
- Python：需要Python 3、NumPy、pandas、matplotlib、statsmodels。可执行 `python -m pip install -r requirements.txt`，在Spyder按 `# %%` 单元运行 `run70.py`，先看原表再看图和结果。命令行运行可用 `python -i run70.py` 后输入对象名。
- MATLAB：需要MATLAB及 Statistics and Machine Learning Toolbox。把本目录设为Current Folder，按 `run70.m` 的 `%%` 分节运行，或执行 `run70`；随后在工作区查看同名对象。

三份脚本都画两张图。先看散点，再看回归线与第3人对应的红色竖线。RStudio在绘图窗格中显示图形。Rscript整份运行时将两页图保存到当前目录的 age-plots.pdf。Python建议在Spyder中使用绘图窗格，弹出单独窗口时关闭第一张图即可继续。脚本按一步一行计算，中文注释解释离差、Sxx、Sxy、预测值和RSS。

## 先核对的结果

原表均数为年龄41.1111岁、胆固醇4.148889 mmol/L；离差平方和为 `Sxx=1574.888889`、`Syy=8.511489`，离差乘积和为 `Sxy=109.481111`。手算和软件拟合均得到截距1.290979、斜率0.0695167。40、41、50岁条件均数估计分别约为4.071648、4.141165、4.766815 mmol/L。41岁这位观测值4.67，拟合值约4.141165，纵向残差约0.528835 mmol/L。三条经过均数点的直线（斜率分别为0.05、0.09和手算最优值）的残差平方和RSS依次约为1.500600、1.561489和0.900721；RSS最小的是最优斜率。

**改动练习**　把 `candidate_slopes` 中的0.05换成 `slope_manual`，只重跑问题8。表中哪两行的残差平方和一样？为什么？再换成0.06试一试。

## 依赖文件

`requirements.txt`列出Python实际使用的包。三语脚本均只依赖本目录的`age.csv`，不依赖旧工作区或隐藏变量。

## 对照正文

问题1和2对应表1与图1。问题3和4对应式（3d）至（6），先找P01的离差乘积，再对照P08。问题5对应图2。问题6和7对应图3、图4，先看40岁的人群均数，再看P03的实测值与拟合值。问题8比较三条线。其中斜率为0.05的直线取最优截距18.84÷9，残差平方和为1.5006。用式（3c）把截距改为2.62，平方和会增加2.4964，变为3.9970。

用RStudio可在菜单 Session → Set Working Directory → To Source File Location 把目录切到脚本所在处。Spyder可在窗口右上方选择工作目录。MATLAB请在当前文件夹中打开脚本。
