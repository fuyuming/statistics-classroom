% 统计课堂69：正交设计与交互作用（UTF-8）
% 目标：核对教材例11-4的L8交互列、条件均数、平方和和F检验。
% 来源：颜艳、王彤《医学统计学》第5版例11-4表11-16，同目录snail_l8.csv；环境：MATLAB R2025a及Statistics and Machine Learning Toolbox。
% 运行：把当前文件夹设为本项目目录后运行本脚本；按%%分节运行，在工作区双击对象名查看结果。

%% 1. 用fracfact从零生成L8设计
% 低、高用-1和+1表示时，图1的关系是A×B=C×D。两边都乘C，
% 因为C的平方等于1，所以D=A×B×C。abc告诉软件用前三列的积生成第四列。
fractional_matrix = fracfact('a b c abc');
fractional_matrix
% 本例的行序与教材一致。先把-1、+1变成1、2，再比较两个因素是否同档。
A = 1 + (fractional_matrix(:,1) == 1);
B = 1 + (fractional_matrix(:,2) == 1);
C = 1 + (fractional_matrix(:,3) == 1);
D = 1 + (fractional_matrix(:,4) == 1);
AB = 1 + (A ~= B);
AC = 1 + (A ~= C);
BC = 1 + (B ~= C);
run_number = (1:8)';
scheme_l8 = table(run_number, A, B, AB, C, AC, BC, D, ...
    'VariableNames', {'run','A','B','AB','C','AC','BC','D'});
design_matrix = [A B AB C AC BC D];
scheme_l8

%% 2. 把生成设计随机分给泥盒，并查看实际因素水平
% A、B、C、D分别对应温度、含氧量、含水量和pH；这里显示实际值而非只显示1/2。
temperature_levels = [5; 25];
oxygen_levels = [0.5; 5.0];
water_levels = [10; 30];
ph_levels = [6; 8];
% 用档号选取列向量的第1或第2个值。例如温度档号2对应25 ℃。
expected_temperature = temperature_levels(A);
expected_oxygen = oxygen_levels(B);
expected_water = water_levels(C);
expected_ph = ph_levels(D);
factor_map = table(run_number, expected_temperature, expected_oxygen, expected_water, expected_ph, ...
    'VariableNames', {'run','temperature','oxygen','water','pH'});
factor_map
% 每种方案恰好抽到一次，随机分给编号泥盒。种子只固定本语言的抽签结果。
% run 对应图1的方案号，box 对应实际接受这组条件的泥盒。
rng(69);
n = height(scheme_l8);
% randperm 把1到n随机排列一次。转成列向量后，第一个数是1号盒的方案号。
assignment_order = randperm(n)';
assigned_design = factor_map(assignment_order, :);
box = (1:n)';
eggs = NaN(n, 1);
% 每盒只留一个待填的产卵总数。装入表中时保留原方案号。
sheet = table(box, assigned_design.run, assigned_design.temperature, ...
    assigned_design.oxygen, assigned_design.water, assigned_design.pH, eggs, ...
    'VariableNames', {'box','run','temp','oxygen','water','ph','eggs'});
sheet
% 如要保存这次抽签，可取消下一行注释，另存分配表。
% writetable(sheet, 'my_plan.csv');

%% 3. 显示完整输入表，并按run逐项核对四个实际值
% 先显示CSV的全部8行；sortrows保证按run逐行比较，表中的每个逻辑列对应一个核对点。
raw_table = readtable('snail_l8.csv');
raw_table
sorted_input = sortrows(raw_table, 'run');
run_matches = sorted_input.run == run_number;
temperature_matches = sorted_input.temp == expected_temperature;
oxygen_matches = sorted_input.oxygen == expected_oxygen;
water_matches = sorted_input.water == expected_water;
ph_matches = sorted_input.ph == expected_ph;
factor_check = table(sorted_input.run, run_matches, temperature_matches, ...
    oxygen_matches, water_matches, ph_matches, ...
    'VariableNames', {'run','run_match','temperature_match','oxygen_match', ...
    'water_match','pH_match'});
factor_check
factor_check_matches = run_matches & temperature_matches & oxygen_matches & water_matches & ph_matches;
factor_check_matches
% 有0时先检查该行中哪一项为false。下面的产卵数必须按试验序号与设计对应。

%% 4. 计算含氧量作行、温度作列的四个条件均数
% 先把四个条件的产卵数单列出来，再求均数；这样可以看清每个均数用了哪两行。
low_oxygen = sorted_input.oxygen == 0.5;
high_oxygen = sorted_input.oxygen == 5.0;
low_temperature = sorted_input.temp == 5;
high_temperature = sorted_input.temp == 25;
eggs_low_oxygen_low_temperature = sorted_input.eggs(low_oxygen & low_temperature);
eggs_low_oxygen_high_temperature = sorted_input.eggs(low_oxygen & high_temperature);
eggs_high_oxygen_low_temperature = sorted_input.eggs(high_oxygen & low_temperature);
eggs_high_oxygen_high_temperature = sorted_input.eggs(high_oxygen & high_temperature);
mean_low_oxygen_low_temperature = mean(eggs_low_oxygen_low_temperature);
mean_low_oxygen_high_temperature = mean(eggs_low_oxygen_high_temperature);
mean_high_oxygen_low_temperature = mean(eggs_high_oxygen_low_temperature);
mean_high_oxygen_high_temperature = mean(eggs_high_oxygen_high_temperature);
condition_means = [mean_low_oxygen_low_temperature mean_low_oxygen_high_temperature; ...
    mean_high_oxygen_low_temperature mean_high_oxygen_high_temperature];
condition_means
temperature_difference_low_oxygen = mean_low_oxygen_high_temperature - mean_low_oxygen_low_temperature;
temperature_difference_high_oxygen = mean_high_oxygen_high_temperature - mean_high_oxygen_low_temperature;
interaction_difference = temperature_difference_high_oxygen - temperature_difference_low_oxygen;
temperature_difference_low_oxygen
temperature_difference_high_oxygen
interaction_difference

%% 5. 按第3、5、6列分组，计算平方和、F和P
% 先把每列两档的数值单列出来，再求总和和均数；第5、6列合并为误差。
response = sorted_input.eggs;
grand_mean = mean(response);
column_numbers = [3 5 6];
column_names = ["AB(第3列)" "AC(第5列)" "BC(第6列)"];
column_totals = zeros(3, 2);
column_means = zeros(3, 2);
column_ss = zeros(3, 1);
% j 依次取1、2、3，对应正交表的第3、5、6列。每轮结果写入汇总表的第j行。
% 冒号表示取这一列的全部行。逻辑索引选出对应档号的产卵数。
for j = 1:3
    column_number = column_numbers(j);
    current_column = design_matrix(:, column_number);
    level_one = current_column == 1;
    level_two = current_column == 2;
    level_one_values = response(level_one);
    level_two_values = response(level_two);
    column_totals(j,1) = sum(level_one_values);
    column_totals(j,2) = sum(level_two_values);
    column_means(j,1) = mean(level_one_values);
    column_means(j,2) = mean(level_two_values);
    n_level_one = sum(level_one);
    n_level_two = sum(level_two);
    column_ss(j) = n_level_one * (column_means(j,1) - grand_mean)^2 + ...
        n_level_two * (column_means(j,2) - grand_mean)^2;
end
column_summary = table(column_names', column_totals(:,1), column_totals(:,2), ...
    column_means(:,1), column_means(:,2), column_ss, ...
    'VariableNames', {'column','total_level1','total_level2', ...
    'mean_level1','mean_level2','SS'});
column_summary
% 只有假定第5、6列对应的AC、BD、BC、AD可以忽略，才能这样合并估计误差。
SSE = column_ss(2) + column_ss(3);
df_error = 2;
MSE = SSE / df_error;
SS_AB = column_ss(1);
df_AB = 1;
MS_AB = SS_AB / df_AB;
F_AB = MS_AB / MSE;
% df_AB、df_error 分别是分子和分母自由度。'upper' 取F分布的右尾概率，即P值。
p_AB = fcdf(F_AB, df_AB, df_error, 'upper');
anova_manual = table(SS_AB, df_AB, MS_AB, F_AB, p_AB, SSE, df_error, MSE, ...
    'VariableNames', {'SS_AB','df_AB','MS_AB','F_AB','p_AB','SSE','df_error','MSE'});
anova_manual

%% 6. 用anovan拟合四个主效应和A×B，并显示完整原生表
% 显式模型矩阵只有A、B、C、D四个主效应和A×B一项。
model_terms = [1 0 0 0;
               0 1 0 0;
               0 0 1 0;
               0 0 0 1;
               1 1 0 0];
% 模型矩阵的每一行表示一项，最后一行的两个1指定A与B的交互。
% 常规F检验假设误差独立、均值为0、方差相同且服从正态分布。
factor_inputs = {A, B, C, D};
% 'display','off' 关闭弹窗，第二个返回值保存完整方差分析表。
[~, anovan_table] = anovan(response, factor_inputs, 'model', model_terms, ...
    'varnames', {'A温度','B含氧量','C含水量','D pH'}, 'display', 'off');
% 读A温度:B含氧量行：它就是第3列AB的检验；Error行是第5、6列合并的误差。
% AB与CD共用第3列。只有假定CD可忽略，才能把这一列的差异归给AB。
anovan_table

% 这张表的第1行是表头，第6行是交互项。花括号取出第7列 Prob>F 的数值。
% alpha 是分析前选定的检验水准。在上述假定下，1表示拒绝两个温度效应相同的原假设。
p_model = anovan_table{6,7};
alpha = 0.05;
reject_null = p_model < alpha;
p_model
reject_null

%% 7. 补第9种方案，观察AB与CD能否被拆开
% 第9行只补设计(温度5℃、含氧量0.5%、含水量10%、pH8)，产卵数设为NaN。
new_row = table(9, 5, 0.5, 10, 8, NaN, ...
    'VariableNames', sorted_input.Properties.VariableNames);
all_input = [sorted_input; new_row];
all_A = 1 + (all_input.temp == 25);
all_B = 1 + (all_input.oxygen == 5.0);
all_C = 1 + (all_input.water == 30);
all_D = 1 + (all_input.ph == 8);
all_AB = 1 + (all_A ~= all_B);
all_CD = 1 + (all_C ~= all_D);
original_and_new_design = table(all_input.run, all_input.temp, all_input.oxygen, ...
    all_input.water, all_input.ph, all_input.eggs, all_A, all_B, all_C, all_D, ...
    all_AB, all_CD, 'VariableNames', {'run','temp','oxygen','water','ph','eggs', ...
    'A','B','C','D','AB_same_or_diff','CD_same_or_diff'});
original_and_new_design
% 把本节开头new_row中NaN前面的8改为6后重跑本节，最后一行的AB与CD会重合。
