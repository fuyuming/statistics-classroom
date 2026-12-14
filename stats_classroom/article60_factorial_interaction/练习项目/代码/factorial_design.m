% 统计课堂60｜二因素方差分析，考虑和不考虑交互作用有什么不同？（MATLAB）
% 设“练习项目”为当前文件夹。需要 Statistics and Machine Learning Toolbox。

%% 1. 两道工序都做时断裂力最大，能否说明存在交互作用？
% 先把表1看成总体均数。A 是打磨，B 是涂层，力的单位是牛顿。
% 练习时把第二种情形的 90 改成 80，重新运行第1节。
joint_N = 90;
demo = table([50;50],[60;60],[60;60],[70;joint_N], ...
    'VariableNames',{'neither','only_A','only_B','both'});
demo
% 同样的涂层条件下比较打磨与不打磨。分号只用来隐藏赋值时的输出。
no_coat = demo.only_A - demo.neither;
coat = demo.both - demo.only_B;
effect_table = table(no_coat,coat,(no_coat+coat)/2,coat-no_coat, ...
    'VariableNames',{'no_coat','coat','main_A','interaction'});
effect_table

%% 2. 例11-2中，27名产妇如何随机分组？
if isfolder('数据')
    data_dir = '数据';
else
    data_dir = fullfile(fileparts(mfilename('fullpath')),'..','数据');
end
% 先读 R 的 design.ab 分配表。A、B 是水平编号，A_mg、B_ug 才是剂量。
% 找101号，再核对九种组合是否各有3名产妇。
plan = readtable(fullfile(data_dir,'plan.csv'));
plan_head = plan(1:6,:);
plan_head
plan_counts = groupsummary(plan,{'A_mg','B_ug'});
plan_counts
% 选做。用本语言重新抽签。A2B1 代表 A 的第2个水平与 B 的第1个水平。
% 每个标签先重复3次，再一起打乱。具体顺序可与 R 不同，组合数和重复数相同。
combination_labels = strings(9,1);
label_index = 0;
for i = 1:3
    for j = 1:3
        label_index = label_index + 1;
        combination_labels(label_index) = "A" + i + "B" + j;
    end
end
random_labels = repelem(combination_labels,3);
rng(60);
randomized_labels = random_labels(randperm(numel(random_labels)));
randomized_labels

%% 3. 固定B怎样看A？对B取平均又怎样看？
% 换用教材的原始记录。每行记录一名产妇分娩时的镇痛时间，切勿按顺序与上面的分配表拼接。
analgesic = readtable(fullfile(data_dir,'analgesic.csv'));
% 变式。把0改成10，从第3节开头重跑到第6节。只改变正中间一格，不改原文件。
middle_add = 0;
middle = analgesic.A == 2.5 & analgesic.B == 15;
analgesic.duration(middle) = analgesic.duration(middle) + middle_add;
A_levels = [1 2.5 5];
B_levels = [5 15 30];
analgesic.A = categorical(analgesic.A,A_levels);
analgesic.B = categorical(analgesic.B,B_levels);
analgesic_head = analgesic(1:5,:);
analgesic_head
% 按A分行、B分列。先核对各格样本量，再对每格3名产妇的镇痛时间取平均。selected 只选中同时满足两个剂量条件的产妇。
counts = zeros(3,3);
cell_mean = zeros(3,3);
for i = 1:3
    for j = 1:3
        selected = analgesic.A == categorical(A_levels(i),A_levels) & ...
                   analgesic.B == categorical(B_levels(j),B_levels);
        counts(i,j) = sum(selected);
        cell_mean(i,j) = mean(analgesic.duration(selected));
    end
end
counts
cell_mean
% 按行求平均，给同一行的三个B剂量相同权重。按列求平均则固定B。
A_mean = mean(cell_mean,2);
B_mean = mean(cell_mean,1);
grand_mean = mean(analgesic.duration);
A_mean
B_mean
grand_mean
% 每列始终按 A=5 mg 减 A=1 mg 来算。留意中间一列的负号。
doses_diff = cell_mean(3,:) - cell_mean(1,:);
doses_diff
average_diff = mean(doses_diff);
average_diff

%% 4. 加不加交互项，拟合均数和F值怎样变？
% 以下平方和与标准误公式用于本题等样本量、无缺失的平衡设计。每个A水平有3×3名产妇。
[n_A,n_B] = size(cell_mean);
n_per_cell = counts(1,1);
n_per_A = n_B * n_per_cell;
n_per_B = n_A * n_per_cell;
ss_A = n_per_A * sum((A_mean - grand_mean).^2);
ss_B = n_per_B * sum((B_mean - grand_mean).^2);
% 没有交互时，格均数的拟合值为行均数加列均数减总均数。
% 实际格均数减去这个拟合值，得到交互偏差。对偏差平方求和后要乘每格重复数。
interaction_deviation = cell_mean - A_mean - B_mean + grand_mean;
ss_AB = n_per_cell * sum(interaction_deviation.^2,'all');
% 误差平方和来自每名产妇的镇痛时间与所在组均数的差，九格的残差都要计入。
ss_error = 0;
for k = 1:height(analgesic)
    i = double(analgesic.A(k));
    j = double(analgesic.B(k));
    cell_fitted = cell_mean(i,j);
    residual = analgesic.duration(k) - cell_fitted;
    ss_error = ss_error + residual^2;
end
% 交互作用有 (3−1)×(3−1) 个自由度。每一格还给出 3−1 个误差自由度。
df_A = n_A - 1;
df_B = n_B - 1;
df_AB = df_A * df_B;
df_error = n_A * n_B * (n_per_cell - 1);
ms_A = ss_A / df_A;
ms_B = ss_B / df_B;
ms_AB = ss_AB / df_AB;
mse = ss_error / df_error;
% 各项均方除以同一个误差均方。A:B 行的 F 约为5.073，P 是 F 分布右尾面积。
F_A = ms_A / mse;
F_B = ms_B / mse;
F_AB = ms_AB / mse;
P_A = fcdf(F_A,df_A,df_error,'upper');
P_B = fcdf(F_B,df_B,df_error,'upper');
P_AB = fcdf(F_AB,df_AB,df_error,'upper');
anova_table = table([ss_A;ss_B;ss_AB;ss_error], ...
    [df_A;df_B;df_AB;df_error], [ms_A;ms_B;ms_AB;mse], ...
    [F_A;F_B;F_AB;NaN], [P_A;P_B;P_AB;NaN], ...
    'VariableNames',{'SS','df','MS','F','P'}, ...
    'RowNames',{'A','B','A:B','error'});
anova_table

% 去掉交互项，交互平方和及其自由度归入残差。本题平衡，两个主效应的均方不变。
mse_add = (ss_error + ss_AB) / (df_error + df_AB);
F_comparison = table([mse_add; mse], [ms_A / mse_add; F_A], ...
    [ms_B / mse_add; F_B], [NaN; F_AB], ...
    'VariableNames',{'MSE','F_A','F_B','F_AB'}, ...
    'RowNames',{'additive','interaction'});
% 第一行的 NaN 表示加性模型不检验交互项。
F_comparison
% 直接对照两种模型。加性模型假定A的差异不随B改变；含交互模型允许差异随B改变。
additive_fitted = A_mean + B_mean - grand_mean;
interaction_fitted = cell_mean;
additive_A_range = additive_fitted(3,:) - additive_fitted(1,:);
interaction_A_range = interaction_fitted(3,:) - interaction_fitted(1,:);
model_comparison = table(B_levels',additive_A_range',interaction_A_range', ...
    'VariableNames',{'B','additive','interaction'});
model_comparison

% 用原始读数、含交互项的四项分解和加性模型的三项分解，分别计算同一个总平方和。
% 本例中，加性模型的残差平方和包含交互作用平方和。这里用读数与加性预测值之差独立核对。
ss_add_error = 0;
for k = 1:height(analgesic)
    i = double(analgesic.A(k));
    j = double(analgesic.B(k));
    additive_fitted_value = additive_fitted(i,j);
    ss_add_error = ss_add_error + (analgesic.duration(k) - additive_fitted_value)^2;
end
ss_check = table(["原始值相对总均数";"含交互模型四项";"加性模型三项"], ...
    [sum((analgesic.duration - grand_mean).^2); ...
     ss_A + ss_B + ss_AB + ss_error; ...
     ss_A + ss_B + ss_add_error], ...
    'VariableNames',{'algorithm','SS'});
ss_check

%% 5. 每列比较三个A剂量与只比较高低剂量有何区别？
% 选读。固定一个B剂量，问该列的三个总体均数是否相等，分子自由度是2。
% 三个这样的检验作为一组，P值乘3，最大记为1。
simple_F_values = zeros(3,1);
simple_P_raw = zeros(3,1);
for j = 1:3
    means_at_B = cell_mean(:,j);
    ss_simple = n_per_cell * sum((means_at_B - mean(means_at_B)).^2);
    simple_F_values(j) = (ss_simple / 2) / mse;
    simple_P_raw(j) = fcdf(simple_F_values(j),2,df_error,'upper');
end
simple_P_bonferroni = min(1,3*simple_P_raw);
simple_effect_F = table(B_levels',simple_F_values,simple_P_raw,simple_P_bonferroni, ...
    'VariableNames',{'B','F','P_raw','P_bonferroni'});
simple_effect_F
% 回到正文。现在只比较 A 的高低两行。两个格均数各贡献 MSE / 3 的方差。
% 把这一组三次双侧比较一起做 Bonferroni 校正。
SE_doses_diff = sqrt(mse*(1/n_per_cell+1/n_per_cell));
t_doses_diff = doses_diff' / SE_doses_diff;
P_doses_diff_raw = 2*tcdf(-abs(t_doses_diff),df_error);
P_doses_diff_bonferroni = min(1,3*P_doses_diff_raw);
% 同时95%区间每项分到 0.05 / 3，两端再平分。查看 B=30 时区间是否含零。
critical_three = tinv(1-0.05/(2*3),df_error);
margin_doses_diff = critical_three*SE_doses_diff;
simple_effects = table(B_levels',doses_diff',repmat(SE_doses_diff,3,1), ...
    repmat(df_error,3,1),t_doses_diff,P_doses_diff_raw,P_doses_diff_bonferroni, ...
    doses_diff'-margin_doses_diff,doses_diff'+margin_doses_diff, ...
    'VariableNames',{'B','difference','SE','df','t','P_raw','P_bonferroni','sim95_lower','sim95_upper'});
simple_effects

%% 6. 两个B水平的高低差之差是多少？
% B=30 的高低差减 B=5 的高低差。四个均数来自不同的产妇，方差相加。
endpoint_difference_of_differences = doses_diff(3) - doses_diff(1);
SE_endpoint_difference = sqrt(4*mse/n_per_cell);
t_endpoint_difference = endpoint_difference_of_differences / SE_endpoint_difference;
P_endpoint_difference = 2*tcdf(-abs(t_endpoint_difference),df_error);
% 假定事先只指定这一项对比。单项95%区间每侧留0.025，与第5节的同时区间不同。
t_critical = tinv(0.975,df_error);
margin_endpoint_difference = t_critical*SE_endpoint_difference;
endpoint_difference_result = table(endpoint_difference_of_differences, ...
    SE_endpoint_difference,df_error,t_endpoint_difference,P_endpoint_difference, ...
    endpoint_difference_of_differences-margin_endpoint_difference, ...
    endpoint_difference_of_differences+margin_endpoint_difference, ...
    'VariableNames',{'difference_of_differences','SE','df','t','P_two_sided','CI95_lower','CI95_upper'});
endpoint_difference_result
