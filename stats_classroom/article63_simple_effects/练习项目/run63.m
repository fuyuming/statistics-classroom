% 统计课堂 63 · 交互作用显著以后，怎样做简单效应分析？（UTF-8）
% 固定 B 后比较哪几组？用分娩镇痛试验看清另外18人怎样参与估计误差。
% 数据出自颜艳、王彤主编《医学统计学》第5版例11-2、表11-7。
% 将本文件所在的“练习项目”设为 Current Folder。从第1节依次运行，结果留在命令窗口和工作区。
% 需要 Statistics and Machine Learning Toolbox。脚本不会改写 analgesic.csv。

%% 问题1　每种剂量组合有几个人，平均镇痛时间是多少？
% readtable 读入 CSV，第一行作为变量名。结果是 table，列名来自 A、B、duration。
% A 是 A 药剂量（mg），B 是 B 药剂量（μg），duration 是镇痛时间（分钟）。
format long g
root = pwd;
input_file = fullfile(root, "analgesic.csv");
data_raw = readtable(input_file);
% 1:5 取前5行，冒号保留全部列。单独写对象名可在命令窗口查看它。
preview = data_raw(1:5, :);
preview
% 表1左上格对应前3行，镇痛时间依次为105、80、65分钟。

% 第一次保留 middle_add = 0。练习时改为30，再从第1节开始，数据会重新读入。
middle_add = 0;
% alpha 是显著性水平。后面用 p_adj < alpha 判断调整后是否拒绝原假设。
alpha = 0.05;
data = data_raw;
% == 判断相等，& 要求两个条件同时成立。target 每行记录一个判断结果。
target = data.A == 2.5 & data.B == 30;
% 用逻辑向量选中 A=2.5、B=30 的3行，再给这3人的时间各加 middle_add 分钟。
data.duration(target) = data.duration(target) + middle_add;

% ismissing 标记缺失位置。any 检查全表，assert 在数据不全时提示核对。
missing = ismissing(data);
has_missing = any(missing, "all");
assert(~has_missing, "请先核对原表中的缺失值")
% findgroups 为每种 A×B 组合编号。accumarray 按编号累加1，得到每格人数。
doses = data(:, ["A", "B"]);
cell_id = findgroups(doses);
counts = accumarray(cell_id, 1);
% height 是行数，numel 是元素个数。assert 失败时会提示应检查输入表。
n_total = height(data);
n_groups = numel(counts);
three_each = all(counts == 3);
assert(n_total == 27 && n_groups == 9 && three_each, '请核对9种组合及每组3人')
n_cell = counts(1);

% groupsummary 按 A、B 分格，"mean" 对 duration 求均值，结果仍是 table。
cell_means = groupsummary(data, ["A", "B"], "mean", "duration");
cell_means
% 看 B 为30的三行，GroupCount 都是3，mean_duration 依次为85、135、176.67分钟。

%% 问题2　只用 B=30 的9人，A 三组均数有差异吗？
% 逗号前选行，冒号保留全部列。这里固定 B=30，只留下9名产妇。
b30 = data(data.B == 30, :);
b30

% anovan 的第1项是结果变量，第2项是分组变量。model=linear 只拟合 A 主效应。
% 第1个输出用 ~ 忽略。第2个输出是方差分析表。display=off 不开额外图形窗口。
[~, b30_anova] = anovan(b30.duration, {b30.A}, ...
    'model', 'linear', 'varnames', {'A'}, 'display', 'off');
b30_anova
% 花括号取出表内的数。第2行是 A，倒数第2行是 Error。
% 第3、5、6、7列依次为自由度、均方、F 和 P。varnames 指定行名。
b30_error_row = size(b30_anova, 1) - 1;
b30_error_df = b30_anova{b30_error_row, 3};
b30_F = b30_anova{2, 6};
b30_p = b30_anova{2, 7};
b30_error_df
b30_F
b30_p

% 原表 F(2,6) 约33.955，P 约0.000535。A 药三个剂量组的总体均数不全相等。

% 2.2 看正文式（2）的分母。先给三组编号，@mean 告诉 splitapply 对每组求均数。
a_id = findgroups(b30.A);
means9 = splitapply(@mean, b30.duration, a_id);
% a_id 每人一个编号。用它取回相应组均数，再算每个人的离差和离差平方。
own_mean = means9(a_id);
within_diff = b30.duration - own_mean;
within_sq = within_diff.^2;
ss_within = sum(within_sq);
% table 把等长的列合成一张表，VariableNames 指定表头。第一组离差为−10、10、0。
steps9 = table(b30.A, b30.duration, own_mean, within_diff, within_sq, ...
    'VariableNames', ["A", "time", "group_mean", "residual", "squared"]);
steps9
% 平方列前3项之和为200。九项总和约1116.67，与 Error 行的平方和相同。
ss_within

% 2.3 若只预先指定这一对，按剂量选出两组时间，各求均数，再用高剂量组减低剂量组。
high_times = b30.duration(b30.A == 5);
low_times = b30.duration(b30.A == 1);
high = mean(high_times);
low = mean(low_times);
one_contrast_estimate = high - low;
% 两个独立组的均数各有方差估计 MSE/3。均数差的方差为两项之和。
one_contrast_mse = b30_anova{b30_error_row, 5};
var_mean9 = one_contrast_mse / n_cell;
one_contrast_se = sqrt(var_mean9 + var_mean9);
one_contrast_t = one_contrast_estimate / one_contrast_se;
% tcdf 取左尾概率。以 −|t| 查一侧，再乘2得到双侧 P。
abs_t9 = abs(one_contrast_t);
left9 = tcdf(-abs_t9, b30_error_df);
one_contrast_p = 2 * left9;
% tinv 按左侧累计概率查临界值。双侧95%区间两端各留0.025，所以查0.975。
critical9 = tinv(1 - alpha / 2, b30_error_df);
half9 = critical9 * one_contrast_se;
lower9 = one_contrast_estimate - half9;
upper9 = one_contrast_estimate + half9;
one_contrast = table(one_contrast_estimate, one_contrast_se, b30_error_df, ...
    one_contrast_t, one_contrast_p, lower9, upper9, ...
    'VariableNames', ["estimate", "SE", "df", "t", "p", "lower", "upper"]);
one_contrast
% 原表 estimate 约91.67分钟，普通95%区间的 lower、upper 约为64.41和118.92分钟。

%% 问题3　另外18人怎样改变误差均方和 F 值？
% model=full 同时加入 A、B 和 A×B。A、B 是分类分组变量。
[~, anova_full] = anovan(data.duration, {data.A, data.B}, ...
    'model', 'full', 'varnames', {'A', 'B'}, 'display', 'off');
anova_full
% anovan 表列依次含 SS、df、MS、F、P。倒数第2行是 Error，取其 MS 和 df。
error_row = size(anova_full, 1) - 1;
mse_full = anova_full{error_row, 5};
df_error = anova_full{error_row, 3};
% strcmp 逐行比较名称。find 返回交互项 A:B 所在的行号。
row_names = anova_full(:, 1);
is_interaction = strcmp(row_names, 'A:B');
interaction_row = find(is_interaction);
interaction_F = anova_full{interaction_row, 6};
interaction_p = anova_full{interaction_row, 7};
mse_full
df_error
interaction_F
interaction_p

% 原表交互项 F(4,18) 约5.073，P 约0.00647。9个格均数用去9个自由度，误差还剩18个。

% 3.2 与问题2相同，这次用第1节的9种组合给全部27人分组。.^2 表示逐个平方。
means_by_id = splitapply(@mean, data.duration, cell_id);
own_mean_full = means_by_id(cell_id);
errors = data.duration - own_mean_full;
squared_errors = errors.^2;
% 在剂量表添加一列，按 A、B 将该列相加。末列 sum_squared_errors 对应正文表2。
errors_table = doses;
errors_table.squared_errors = squared_errors;
cell_ss = groupsummary(errors_table, ["A", "B"], "sum", "squared_errors");
cell_ss
% 观察 B＝30 的三行，依次是200、450和466.67，合计约1116.67。

% 3.3 比较的仍是同样三组。若9组误差方差相同，完整模型可用27人估计共同误差。
% 方括号内的分号把两个数排成上下两行。两行的分子均方和分子自由度相同。
n9 = height(b30);
n = [n9; n_total];
ms_a = b30_anova{2, 5};
df_a = b30_anova{2, 3};
MS_A = [ms_a; ms_a];
MS_E = [one_contrast_mse; mse_full];
df1 = [df_a; df_a];
df2 = [b30_error_df; df_error];
% ./ 表示同一行相除。fcdf 的 upper 选 F 分布右尾，两个自由度依次为分子和分母。
F = MS_A ./ MS_E;
p_raw = fcdf(F, df1, df2, 'upper');
two_denominators = table(n, MS_A, MS_E, df1, df2, F, p_raw);
two_denominators
% n 是估计误差用的人数。原表 MS_A 都为6319.44，MS_E 分别为186.11和387.96。
% F 从33.955变为16.289。看 p_raw 时也看 df2，误差自由度从6变为18。

%% 问题4　在每个 B 剂量下，怎样检验 A 的三个总体均数是否相等？
% unique 将 B 去重并排序。zeros 预留三行，依次记录 B 为5、15、30时的组间平方和。
b_levels = unique(data.B);
n_b = numel(b_levels);
ss_a = zeros(n_b, 1);
for j = 1:n_b
    % j 是结果表的行号。按本轮的 B 值从问题1的均数表中选三行。
    b_value = b_levels(j);
    at_b = cell_means.B == b_value;
    means = cell_means.mean_duration(at_b);
    % 每组人数相同，三个均数的平均值就是这一层9人的总均数。
    b_mean = mean(means);
    distances = means - b_mean;
    squares = distances.^2;
    ss_a(j) = n_cell * sum(squares);
end
% 三个组间平方和各除以自由度2，再除以完整模型的共同误差均方。
ms_group = ss_a / df_a;
f_by_b = ms_group / mse_full;
p_by_b = fcdf(f_by_b, df_a, df_error, 'upper');
% Bonferroni 调整把三个整体检验的原始 P 各乘3，min 让调整值至多为1。
p_by_b_adj = min(n_b * p_by_b, 1);
% repmat 将同一个分子自由度重复三行，使各列等长。
df_column = repmat(df_a, n_b, 1);
simple_results = table(b_levels, ss_a, df_column, f_by_b, p_by_b, p_by_b_adj, ...
    'VariableNames', ["B", "SS_A", "df", "F", "p_raw", "p_bonferroni"]);
simple_results
% 原表最后一行 F 约16.289，原始 P 约0.0000916，调整后 P 约0.000275。

%% 问题5　每个 B 剂量下只比5 mg组和1 mg组，怎样得到表3？
% 从问题1的均数表中依次取出三对均数。每一轮同时限定 B 的剂量和 A 的剂量。
difference = zeros(n_b, 1);
for j = 1:n_b
    at_b = cell_means.B == b_levels(j);
    high_row = at_b & (cell_means.A == 5);
    low_row = at_b & (cell_means.A == 1);
    high_mean = cell_means.mean_duration(high_row);
    low_mean = cell_means.mean_duration(low_row);
    difference(j) = high_mean - low_mean;
end
% 两组各3人，共用完整模型的误差均方，三个差值的标准误都约为16.08分钟。
var_mean = mse_full / n_cell;
se = sqrt(var_mean + var_mean);
t_value = difference / se;
abs_t = abs(t_value);
left_tail = tcdf(-abs_t, df_error);
p_raw = 2 * left_tail;
% 这里一起调整的是三个高减低对比。三个区间均分0.05，每端再留一半。
p_adj = min(n_b * p_raw, 1);
tail_area = alpha / (2 * n_b);
critical_t = tinv(1 - tail_area, df_error);
half_width = critical_t * se;
lower = difference - half_width;
upper = difference + half_width;
se_column = repmat(se, n_b, 1);
contrasts = table(b_levels, difference, se_column, t_value, p_raw, p_adj, lower, upper, ...
    'VariableNames', ["B", "estimate_A5_minus_A1", "SE", "t", "p_raw", ...
    "p_bonferroni", "CI95_simultaneous_low", "CI95_simultaneous_high"]);
contrasts
% 将正文表3要用的列单独排好。reject 为 true 表示调整后 P 小于0.05。
reject = p_adj < alpha;
table3 = table(b_levels, difference, lower, upper, p_adj, reject, ...
    'VariableNames', ["B", "estimate", "lower", "upper", "p_adj", "reject"]);
table3
% 原表 B＝30 μg 时差91.67分钟，同时区间为49.22至134.11分钟，调整后 P 约0.0000629。
% 将 middle_add 改为30后从头运行。对照 two_denominators 的 F 与 table3 的三个差值。
