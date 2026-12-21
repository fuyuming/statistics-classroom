# 统计课堂69　怎样选正交表、随机分配方案并检验交互作用？

先把教材的产卵数放在一边。问题1、2只用4个因素的水平就能排出试验，问题3才读取观察结果。三份脚本可以任选一份，按问题1至7依次运行。每节都会用到前面建立的对象。

## 先看哪张表？

| 文件 | 用途 |
|---|---|
| [L8_columns.csv](L8_columns.csv) | 图1的方案号和完整7列档号。A、B、C、D是实际因素。AB、AC、BC三列用来表示交互作用。 |
| [snail_design.csv](snail_design.csv) | 按教材方案号列出8种实际条件。温度用℃，含氧量和含水量用%，pH无单位。 |
| [snail_plan.csv](snail_plan.csv) | 图3演示用的随机分配表。先看盒号 box，再看抽到的方案号 run。eggs 留空，供观察后填写。 |
| [snail_l8.csv](snail_l8.csv) | 颜艳、王彤主编《医学统计学》第5版例11-4表11-16的原始记录。按方案号列出8个产卵数。 |

例如，R演示中1号盒抽到8号方案，4个条件依次为25 ℃、5.0%、30%、pH 8。按盒设置条件的前提是每盒都能独立接受这些处理。观察结束后每盒记一个产卵总数。三种语言的随机数算法不同，使用同一个种子也可能抽出不同顺序。按方案号排序后，8组条件应当一致。

## 怎样运行？

- **R**　第一次使用，在R控制台运行 `install.packages("FrF2")`。用RStudio打开 `统计课堂69.Rproj`，打开 `run69.R`，从问题1开始逐节运行。也可以用 Source 运行整份脚本，随后在 Environment 中打开结果对象。先看 `p`、`alias_groups`、`design`、`l8_code`、`sheet`。也可在本目录运行 `Rscript --vanilla run69.R`。
- **Python**　在Spyder使用的Python环境里安装依赖。在终端进入本目录，运行 `python3 -m pip install -r requirements.txt`。用Spyder打开 `run69.py`，把工作目录设为本目录。按 `# %%` 从第一节依次运行，也可按F5运行整份脚本。一节中有多个结果时，在变量浏览器双击对象名查看完整表格，例如 `sheet` 和 `anova_table`。用 `python3 run69.py` 可以整份验算，默认不打印结果。
- **MATLAB**　需要 Statistics and Machine Learning Toolbox，本次使用R2025a。把 Current Folder 切换到解压后的 `练习项目`，脚本会在这里读入CSV。添加搜索路径只帮助MATLAB查找文件，当前文件夹仍需单独设置。打开 `run69.m`，按 `%%` 逐节运行或执行 `run('run69.m')`，在工作区双击结果对象。

若要重新抽签，改问题2的种子，重跑这一节。取消该节末尾保存语句的注释，用新文件名保存分配表，例如 `my_plan.csv`。

## 每节运行后看哪里？

| 问题 | R | Python | MATLAB |
|---|---|---|---|
| 1　正交表 | `l8_code` | `design_codes` | `scheme_l8` |
| 2　随机分配记录单 | `sheet` | `sheet` | `sheet` |
| 3　原始数据和条件核对 | `data_by_run`、`factor_match` | `snail_data`、`column_match` | `raw_table`、`factor_check` |
| 4　条件均数及差中差 | `condition_means`、`interaction_difference` | `condition_means`、`interaction_difference` | `condition_means`、`interaction_difference` |
| 5　各列平方和 | `column_summary` | `effect_summary` | `column_summary` |
| 6　完整方差分析表 | `anova_table` | `anova_table` | `anovan_table` |
| 7　增加第9行后的编码 | `comparison_with_new` | `comparison_with_new` | `original_and_new_design` |

问题6先看完整表中的交互项和误差行，再看 `p_model` 和 `reject_null`。三种语言都用模型给出的P值与检验水准 `alpha` 比较。按教材的模型假定，`reject_null` 为真表示拒绝“两个含氧量下的温度效应相同”这一原假设。

## 用第68篇的 oa.design 能排出本篇8种方案吗？

能。先在R控制台单独运行下面这段。用 `DoE.base` 1.2-5 实测，给出4个因素各自的两个水平即可。这里保留软件的标准行序，方便和教材核对。

```r
# 每个因素都依次列出低水平和高水平
temp <- c(5, 25)
oxygen <- c(0.5, 5)
water <- c(10, 30)
ph <- c(6, 8)
# 把4组水平放进同一个列表，交给排表函数
lev <- list(temp = temp, oxygen = oxygen,
            water = water, ph = ph)
# 不指定正交表的名字和行数，让软件按因素水平选表
oa8 <- DoE.base::oa.design(factor.names = lev,
                           randomize = FALSE)
oa8
```

```text
  temp oxygen water ph
1    5    0.5    10  6
2    5    0.5    30  8
3    5      5    10  8
4    5      5    30  6
5   25    0.5    10  8
6   25    0.5    30  6
7   25      5    10  6
8   25      5    30  8
class=design, type= oa
```

这次得到的8种组合连行序也与教材一致。软件输出的4个实际因素与正文图1的列号对应如下。

| 实际因素 | 上面输出的列号 | 正文图1的列号 |
|---|---:|---:|
| 温度A | 1 | 1 |
| 含氧量B | 2 | 2 |
| 含水量C | 3 | 4 |
| pH值D | 4 | 7 |

正文选用 `FrF2`，是为了在排表时明确要求分辨度Ⅳ。用哪种方法生成设计，都要检查AB和谁混杂。本例两种方法得到同样的组合，AB和CD都分不开。

## 第68篇用的 oa.design 能排拉丁方吗？

[第68篇](https://github.com/fuyuming/statistics-classroom/tree/main/stats_classroom/article68_orthogonal_design)从 [DoE.base 的 oa.design](https://search.r-project.org/CRAN/refmans/DoE.base/html/oa.design.html) 提供的 L₉(3⁴) 中取了第1、2、4列，三列都放研究因素。若改用完整四列，把前两列当作行号、列号，用大写和小写字母分别标记第3、4列，就能把9行排成一个方阵。

可以在R控制台单独运行这段代码。

```r
# 先保留标准行序，前两列依次表示行号、列号
lev <- list(row = 1:3, col = 1:3,
            latin = LETTERS[1:3], greek = letters[1:3])
oa <- DoE.base::oa.design(ID = DoE.base::L9.3.4,
    nfactors = 4, factor.names = lev, randomize = FALSE)
# 把同一格的两种字母并排，再按行排成方阵
cells <- paste0(oa$latin, oa$greek)
square <- matrix(cells, nrow = 3, byrow = TRUE)
square
```

| 行号 | 第1列 | 第2列 | 第3列 |
|---|---|---|---|
| 1 | Aa | Cb | Bc |
| 2 | Cc | Ba | Ab |
| 3 | Bb | Ac | Ca |

只看大写字母，每行每列都各有一个A、B、C，这就是一个拉丁方。小写字母也是一个拉丁方。两个方叠在一起，9对字母各出现一次，就得到希腊—拉丁方。此处用小写字母代替希腊字母。

这张表只说明搭配结构。实际排试验时，要先确定哪些是处理，哪些是区组，随机分配受什么限制。

## 前几篇排表用到了哪些R函数？

| 试验设计 | 排表时要保留的结构 | 推荐的R函数 |
|---|---|---|
| 完全随机设计 | 在全部试验单位中按计划的重复数随机分配处理 | [agricolae::design.crd()](https://search.r-project.org/CRAN/refmans/agricolae/html/design.crd.html) |
| 随机完全区组设计 | 每个区组内分别随机分配一套完整处理 | [agricolae::design.rcbd()](https://search.r-project.org/CRAN/refmans/agricolae/html/design.rcbd.html) |
| 拉丁方设计 | 每种处理在每行、每列各一次 | [agricolae::design.lsd()](https://search.r-project.org/CRAN/refmans/agricolae/html/design.lsd.html) |
| 尧敦方设计 | 第66篇中，每个瘤系有4种组分中的3种，每对组分恰好同现2次，各剂量下组分齐全 | [agricolae::design.youden()](https://search.r-project.org/CRAN/refmans/agricolae/html/design.youden.html) |
| 希腊—拉丁方设计 | 两个方各自行列平衡，两套符号的每种配对恰好出现一次 | [agricolae::design.graeco()](https://search.r-project.org/CRAN/refmans/agricolae/html/design.graeco.html) |
| 正交试验设计 | 第68篇中，任取两个因素，9种水平搭配各出现一次 | [DoE.base::oa.design()](https://search.r-project.org/CRAN/refmans/DoE.base/html/oa.design.html) |
| 两水平部分析因设计 | 本篇要求分辨度Ⅳ，主效应与两因素交互作用分开，仍须检查交互作用之间的混杂 | [FrF2::FrF2()](https://cran.r-project.org/web/packages/FrF2/refman/FrF2.html) |

[第64篇交叉设计配套练习](https://github.com/fuyuming/statistics-classroom/tree/main/stats_classroom/article64_crossover)中，用 `agricolae::design.crd()` 随机分配AB、BA两种测定顺序，每种顺序各分给5份血浆。

## 七节练习要点

1. R用 [FrF2](https://cran.r-project.org/web/packages/FrF2/refman/FrF2.html) 按4个两水平因素、分辨度Ⅳ寻找设计。查看混杂关系，AB＝CD、AC＝BD、BC＝AD。用−1和＋1表示两个水平时，AB＝CD两边同乘C，因C²＝1，便有D＝ABC。因此[Python 的 pyDOE3](https://pydoe3.readthedocs.io/en/latest/reference/factorial/) 和 [MATLAB](https://www.mathworks.com/help/stats/fracfact.html) 可用 `fracfact('a b c abc')` 指定第四列由前三列相乘得到。这两份脚本已指定生成规则。
2. 查看8种方案的实际条件，再看随机分配后的 `sheet`。检查每个方案是否恰好出现一次、8个产卵数是否都留空。
3. 按方案号 `run` 排序，分别核对四个实际因素；遇到 FALSE 或 0 时，应先找出不一致的条件再继续。
4. 按含氧量作行、温度作列求条件均数，计算“25℃减5℃”以及高含氧量差减低含氧量差。
5. 分别查看第3、5、6列两档总数和平方和（SS）；把第5、6列SS相加作为误差，误差自由度为2。
6. 对照完整ANOVA表，对比由第3列和误差均方算出的F及右尾P值。
7. 只补条件`(5, 0.5, 10, 8)`，`eggs=NA`；用已知`levels`重编码后比较原8行加第9行的AB与CD同档/异档。在R的 `new_run`、Python的 `new_design` 或 MATLAB 的 `new_row` 中，把最后一个条件pH从8改成6，从本节开头重跑，观察第9行CD从异档变为同档。

对照三份脚本的结果时，核对条件均数、各列平方和、F值和P值。

## 结果对照

按5 ℃、25 ℃的列序，低含氧量下每盒平均产卵90.5、93.5枚，高含氧量下为92.5、85.5枚。分别用25 ℃组减5 ℃组，均数差依次为＋3和−7，后一个差减前一个差为−10。

R 和 MATLAB 按两组均数偏离总均数的程度计算平方和。Python 用等价的简便算法。以第3列为例，两组总数相差20，每组4个读数，所以均数相差5。总均数居中，两组均数到它的距离都是20÷8。合计8个读数，所以平方和为8×（20÷8）²＝20²÷8＝50。只有每组恰好4行时，才在这里用8作分母。

第3、5、6列的平方和为50、0.5、4.5。假定后两列所代表的交互作用可忽略，误差均方为2.5。对应图5的交互项 F＝20，P约为0.04654。

R 读 `A:B`，Python 读 `C(temp):C(oxygen)`，MATLAB 读 `A温度:B含氧量`。Python 中的 `C()` 是将变量作为分类变量处理的标记。三份结果都来自同一批8个观测。AB与CD共用第3列，仅凭这些结果无法区分两者的贡献。
