% 统计课堂68　正交试验设计（UTF-8）
% 目标是用9种方案比较开始时间、时长和速度的主效应，再判断哪些效应不能区分。
% 数据取自颜艳、王彤主编《医学统计学》第5版第529—530页，表31-5、表31-6。
% MATLAB R2025a，需安装 Statistics and Machine Learning Toolbox。
% 将 Current Folder 设为本目录，按 %% 顺序运行各节。也可在命令行输入 run68 执行全稿。
% 在命令行窗口读结果，也可以在工作区双击下方对象。
% 先看 plan 中的9种方案，再读 anova_fit 完整表，最后用 hand_start 核对开始时间的检验。
% 第7节查看 comparison_with_new 的最后两列。所有结果留在当前会话，不另存文件。

%% 问题1：L9表怎样安排3个三水平因素？
% 标准L9逐行是111、122、133、213、221、232、312、323、331。
standard_l9 = [1 1 1; 1 2 2; 1 3 3; 2 1 3; 2 2 1; 2 3 2; 3 1 2; 3 2 3; 3 3 1];
start_levels = [10 20 30];
duration_levels = [20 30 40];
speed_levels_plan = [4 8 6];
standard_run = (1:9)';
% 三列来自标准表的第1、2、4列。先取列编码，再按编码查实际数值，转置成表中所需的列。
code_A = standard_l9(:, 1);
code_B = standard_l9(:, 2);
code_C = standard_l9(:, 3);
start_min = start_levels(code_A)';
duration_min = duration_levels(code_B)';
speed_kmh = speed_levels_plan(code_C)';
plan = table(standard_run, start_min, duration_min, speed_kmh, ...
    'VariableNames', {'standard_run','start_min','duration_min','speed_kmh'});
plan

%% 问题2：怎样核对两两搭配，再随机安排执行次序？
% 以水平为行列计数。每个3×3表的9格都为1，就配齐了这一对因素的所有搭配。
start_duration_count = crosstab(plan.start_min, plan.duration_min);
start_speed_count = crosstab(plan.start_min, plan.speed_kmh);
duration_speed_count = crosstab(plan.duration_min, plan.speed_kmh);
start_duration_count
start_speed_count
duration_speed_count
rng(6801, "twister");
n_plan = height(plan);
% randperm把1到9无放回地随机排列，不改变每种组合的内容。
random_order = randperm(n_plan)';
randomized_plan = plan(random_order, :);
random_order
randomized_plan

%% 问题3：同一方案的3个AUC怎样合成一个方案均数？
% readtable先显示完整输入；auc1--auc3是每行方案的三个AUC值。
dat = readtable("exercise_l9.csv");
dat
auc1 = dat.auc1;
auc2 = dat.auc2;
auc3 = dat.auc3;
three_readings = [auc1 auc2 auc3];
dat.auc = mean(three_readings, 2);
% auc是每个方案三个读数的平均，不是虚构的新测量；每个读数都是曲线下面积。
run_number = dat.run;
dat_start = dat.start_min;
dat_duration = dat.duration_min;
dat_speed = dat.speed_kmh;
dat_auc = dat.auc;
dat_selected = table(run_number, dat_start, dat_duration, dat_speed, dat_auc, ...
    'VariableNames', {'run','start_min','duration_min','speed_kmh','auc'});
dat_selected

%% 问题4：各水平的平均响应怎样比较？
% 分组对象与均数对象分开；speed显示顺序按4、6、8固定，而不按CSV出现顺序。
start_groups = findgroups(dat.start_min);
start_means = splitapply(@mean, dat.auc, start_groups);
duration_groups = findgroups(dat.duration_min);
duration_means = splitapply(@mean, dat.auc, duration_groups);
% findgroups按数值从小到大分组，splitapply将mean分别应用到每组的三行。
speed_groups = findgroups(dat.speed_kmh);
speed_means = splitapply(@mean, dat.auc, speed_groups);
start_means
duration_means
speed_means

%% 问题5：完整加性方差分析怎样判断主效应？
% categorical把数值因素当作类别；这里只拟合三个主效应，不声称估计交互作用。
dat.start_factor = categorical(dat.start_min);
dat.duration_factor = categorical(dat.duration_min);
dat.speed_factor = categorical(dat.speed_kmh);
% fitlm 给第6节提供残差平方和和自由度。下面用相同的主效应模型生成方差分析表。
fit = fitlm(dat, "auc ~ start_factor + duration_factor + speed_factor");
% 先显示原生ANOVA表；每一行的SS、df、MS、F和P均来自当前数据。
% linear只拟合各主效应。sstype为2时调整其余两项，正交时与R的顺序检验相同。
[anova_p, anova_fit] = anovan(dat.auc, {dat.start_factor, dat.duration_factor, dat.speed_factor}, ...
    'model', 'linear', 'sstype', 2, ...
    'varnames', {'start','duration','speed'}, 'display', 'off');
anova_fit
% anovan的第一个输出是三个主效应的P值，顺序与start、duration、speed三行一致。
alpha = 0.05;
anova_p
anova_significant = anova_p < alpha;
anova_significant

%% 问题6：用A（开始时间）手算平方和和F，怎样核对软件？
% 用全部9个方案的平均值作中心。.^ 2 把各档的偏差逐个平方。
grand_mean = mean(dat.auc);
start_deviation = start_means - grand_mean;
start_squared_deviation = start_deviation .^ 2;
% 每个开始时间水平有3个方案，因此A平方和是3乘偏差平方之和。
start_ss = 3 * sum(start_squared_deviation);
% 三个水平均数的偏差和受约束，分子自由度为3-1=2。
start_df = numel(start_means) - 1;
% 变异量除以它对应的自由度，得到该因素的均方。
start_ms = start_ss / start_df;
% 模型的残差平方和衡量未解释的波动。9个均数扣除截距和三个各占2项的主效应，只余2个自由度。
error_ss = fit.SSE;
error_df = fit.DFE;
error_ms = error_ss / error_df;
% 两个均方相除得到F。对照第5节的开始时间一行，分母取完整模型的残差均方。
start_f = start_ms / error_ms;
% fcdf的upper取F分布右尾；F越大，右尾P越小。
start_p = fcdf(start_f, start_df, error_df, 'upper');
SSE = error_ss;
MSE = error_ms;
F = start_f;
P = start_p;
hand_start = table(start_ss, start_df, start_ms, SSE, error_df, MSE, F, P, ...
    'VariableNames', {'SS','df','MS','SSE','error_df','MSE','F','P'});
hand_start

%% 问题7：新增第10种方案后，怎样逐行对照设计编码？
% 设计因素可先记录；AUC必须等真实测量，不能写入假值。
% 改动练习：把新方案的速度从6改为4，只重跑本节。观察最后一行两项判断是否仍不同。
new_plan = table(10, 10, 20, 6, NaN, ...
    'VariableNames', {'run','start_min','duration_min','speed_kmh','auc'});
% ismember按实际数值查找水平位置，返回A/B档号，不硬填档号。
[~, new_A_code] = ismember(new_plan.start_min, start_levels);
[~, new_B_code] = ismember(new_plan.duration_min, duration_levels);
new_plan.A_code = new_A_code;
new_plan.B_code = new_B_code;
new_plan.AB_same = new_plan.A_code == new_plan.B_code;
new_plan.speed_is_4 = new_plan.speed_kmh == 4;
new_plan
% 保留原9行并接入第10行；两列布尔值逐行给出A/B同档与速度为4的判断。
comparison_with_new = table(dat.run, dat.start_min, dat.duration_min, dat.speed_kmh, ...
    'VariableNames', {'run','start_min','duration_min','speed_kmh'});
new_design_row = new_plan(:, {'run','start_min','duration_min','speed_kmh'});
comparison_with_new = [comparison_with_new; new_design_row];
[~, comparison_A_code] = ismember(comparison_with_new.start_min, start_levels);
[~, comparison_B_code] = ismember(comparison_with_new.duration_min, duration_levels);
comparison_with_new.A_code = comparison_A_code;
comparison_with_new.B_code = comparison_B_code;
comparison_with_new.AB_same = comparison_with_new.A_code == comparison_with_new.B_code;
comparison_with_new.speed_is_4 = comparison_with_new.speed_kmh == 4;
comparison_with_new
% 前9行的两列判断完全相同。最后一行若不同，就给了区分两种解释的新条件。
