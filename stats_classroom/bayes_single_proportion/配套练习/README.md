# 单率的贝叶斯分析：三语配套练习

共享教学设例（n=100，x=45），不是临床数据。共同概率 p 下观察到 45 个缓解；用 Beta(1,1) 先验计算后验摘要并预测未来 20 人。Beta(8,12) 是敏感性演示，不代表历史资料。

输入字段：`n` 总样本数、`x` 事件数、`prior_a/prior_b` 先验形状参数、`target` 阈值、`future_n` 未来人数，可修改 `数据/共享教学数据.csv`。

RStudio 打开 `.Rproj` 后按 R 脚本 `----` 分节运行；Python 在 Spyder 按 `# %%` 分节或 F5；MATLAB 将本目录设为 Current Folder 后按 `%%` 分节或整文件运行。命令行：`Rscript 代码/bayes_rate.R`、`python 代码/bayes_rate.py`、`matlab -batch "run('代码/bayes_rate.m')"`。

依赖与安装：R只使用随R提供的 `stats` 包，无需额外安装绘图包；Python 使用 `requirements.txt` 中的 numpy、pandas、scipy、matplotlib，可在目标解释器运行 `python -m pip install -r requirements.txt`；MATLAB 需 Statistics and Machine Learning Toolbox（使用 `gampdf`、`betapdf`、`betacdf`、`betainv`、`betarnd`、`norminv`、`binopdf`、`binoinv`）。

结果按语言写入 `运行结果/`，Python 同时生成 `文章配图/` 四图，第一张先介绍Beta分布。完整预测表概率和应为1；脚本用 `cumsum(pmf)` 找首次达到0.025/0.975的整数人数，另报告区间实际质量和固定估计值的 Binomial 对照分位点。后验与预测结果随共享教学数据中的输入计算。

按以下顺序学习：先在“贝叶斯公式更新两个候选解释”中完成硬币更新；再看“Beta密度与区间面积”；随后学习Gamma函数、Gamma分布与Beta函数的关系，以及R 的 d/p/q/r 前缀（密度或概率质量/累计概率/分位点/随机数）；最后进入后验更新和预测人数。硬币例的先验为0.6、0.4，正面的似然为0.3、0.8，归一化后后验为0.36、0.64。新输入见“数据/硬币更新.csv”，结果见各语言的 `coin_update.csv`。Beta(2,2) 在 p=0.5 处的密度为1.5，p在0.4到0.6内的概率为0.296。

本例中，Python用 `scipy.stats.beta.pdf/cdf/ppf` 对应前三种任务，用 `numpy.random.default_rng(...).beta` 生成随机数；MATLAB对应使用 `betapdf/betacdf/betainv/betarnd`。

Gamma/Beta 函数核对表 `distribution_functions.csv` 含11个确定量；`beta_random5.csv` 是种子20261201下从 Beta(2,2) 生成的5个值。R、Python、MATLAB 各自复现，随机数算法不同，不要求三语序列相同。

33行summary.csv的每行包含scenario（先验或方法）、metric（统计量名称）、value（数值）；predictive.csv逐行列出未来0至20人缓解的概率。所有人数与先验参数均可在CSV中修改。

本例使用Beta共轭先验：二项似然更新后，后验仍为Beta分布。三语脚本均通过 `a_post = prior_a + x`、`b_post = prior_b + n - x` 对应的参数相加完成更新。

硬币CSV字段：hypothesis为候选解释名称；p_heads为该解释给定的正面概率；prior为先验概率；tosses/heads为本轮投掷次数和观察到的正面次数。当前两个候选解释共用同一份观察结果。
