% 统计课堂57｜第14课实验设计 · 生物学重复与技术重复
% 问题：按笼随机分配两种饲料，各4笼，每笼6只。能否把每组24只都当作独立重复？
% 教学数据：逐只记录7天体重增量（g）。假设各笼独立，两组笼均值近似正态、等方差。
% 比较方向：添加剂组减普通组。双侧检验，α=0.05。第6节另设新实验的规划参数。
% MATLAB在“练习项目”中依次Run Section。需要Statistics and Machine Learning Toolbox。
% UTF-8。结果显示在控制台，默认不保存文件。

%% 1. 准备｜读入小鼠增重数据，确认实验单位（表1）
% CSV一行是一只小鼠，表1一行是一笼。按笼随机分配饲料。
project = fileparts(fileparts(mfilename('fullpath')));
if isempty(project) || ~isfile(fullfile(project, '数据', 'cage_feed.csv'))
    project = pwd;
end
if ~isfile(fullfile(project, '数据', 'cage_feed.csv'))
    project = fileparts(pwd);
end
csv_path = fullfile(project, '数据', 'cage_feed.csv');
if ~isfile(csv_path)
    error('请完整解压，将Current Folder设为“练习项目”，再从第1节开始。');
end
data = readtable(csv_path, 'TextType', 'string', 'Encoding', 'UTF-8');
if any(any(ismissing(data)))
    error('请核对CSV中的缺失值。本练习不自动删行或填补。');
end
disp(data(1:6, :));
% findgroups按饲料和笼号分组，splitapply对每笼计算一次，得到表1最后一列。
[groups, treatment, cage] = findgroups(data.treatment, data.cage);
cage_mean = splitapply(@mean, data.weight_gain_g, groups);
cage_means = table(treatment, cage, cage_mean);
disp(cage_means);
control = "普通饲料";
treated = "添加剂饲料";
alpha = 0.05;

%% 2. 手动计算｜按笼求均数差、标准误和置信区间（式1）
% 按饲料筛选笼均值，a、b各含4个值。式（1）用这两个向量的长度作分母。
a = cage_mean(treatment == control);
b = cage_mean(treatment == treated);
na = numel(a);
nb = numel(b);
difference = mean(b) - mean(a);
% var(x,0)使用n−1分母；两组方差用自由度加权合并。
var_a = var(a, 0);
var_b = var(b, 0);
df = na + nb - 2;
pooled_variance = ((na - 1) * var_a + (nb - 1) * var_b) / df;
se = sqrt(pooled_variance * (1 / na + 1 / nb));
t_value = difference / se;
% tcdf计算左尾，负绝对值处的左尾乘2为双侧P。
p_value = 2 * tcdf(-abs(t_value), df);
% tinv返回分位点；双侧alpha=.05，累计概率为.975。
critical = tinv(1 - alpha / 2, df);
ci = difference + [-1, 1] * critical * se;
% 保留结果表，便于与第4节的错误算法逐列对照。
fields = {'unit','n_A','n_B','diff','SE','t','df','P','low','high'};
cage_result = table("按笼",na,nb,difference,se,t_value,df,p_value,ci(1),ci(2), ...
                    'VariableNames',fields);
fprintf('A均值=%.6f g，B均值=%.6f g，合并方差=%.8f g²\n',mean(a),mean(b),pooled_variance);
disp(cage_result);

%% 3. 调用函数｜核对两独立样本t检验
% ttest2用b减a，Vartype选等方差，Tail选双侧。~略去是否拒绝原假设的标记。
[~, native_p, native_ci, native_stats] = ttest2(b,a,'Vartype','equal','Tail','both','Alpha',alpha);
% native_stats给出t值、自由度和合并标准差。native_ci依次给出区间下、上限。
disp(native_stats);
disp(native_p);
disp(native_ci);

%% 4. 错误对照｜把同笼小鼠当作独立重复（表2）
% 以下直接取每只小鼠的记录，分母改成每组的小鼠数，同笼观察的相关性被忽略。
mouse_a = data.weight_gain_g(data.treatment == control);
mouse_b = data.weight_gain_g(data.treatment == treated);
mouse_na = numel(mouse_a);
mouse_nb = numel(mouse_b);
mouse_difference = mean(mouse_b) - mean(mouse_a);
[~, mouse_p, mouse_ci, mouse_stats] = ttest2(mouse_b,mouse_a,'Vartype','equal','Alpha',alpha);
% sd是合并标准差，乘上根号内的样本量因子才得到均数差的SE。
mouse_se = mouse_stats.sd * sqrt(1 / mouse_na + 1 / mouse_nb);
mouse_result = table("按鼠误算",mouse_na,mouse_nb,mouse_difference,mouse_se, ...
                     mouse_stats.tstat,mouse_stats.df,mouse_p,mouse_ci(1),mouse_ci(2), ...
                     'VariableNames',fields);
comparison = [cage_result; mouse_result];
disp(comparison);
fprintf('误算的SE为按笼分析的%.1f%%。饲料按笼分配，推断用第一行。\n',100 * mouse_se / se);

%% 5. 改动练习｜改变1号笼的增重记录
% 只改副本。把0.5改成0后重跑本节，与第2节核对。
variant_shift_g = 0.5;
variant = data;
in_c1 = variant.cage == "C1";
variant.weight_gain_g(in_c1) = variant.weight_gain_g(in_c1) + variant_shift_g;
[variant_groups, variant_treatment] = findgroups(variant.treatment, variant.cage);
variant_means = splitapply(@mean, variant.weight_gain_g, variant_groups);
variant_a = variant_means(variant_treatment == control);
% 添加剂组b仍用原来的4个笼均值。普通组均数只改变 variant_shift_g / na。
variant_difference = mean(b) - mean(variant_a);
[~, variant_p, ~, variant_stats] = ttest2(b,variant_a,'Vartype','equal','Alpha',alpha);
variant_se = variant_stats.sd * sqrt(1 / na + 1 / nb);
variant_result = table(mean(variant_a)-mean(a),variant_difference,variant_se, ...
                       variant_stats.tstat,variant_stats.df,variant_p, ...
                       'VariableNames',{'change_A','diff','SE','t','df','P'});
disp(variant_result);

%% 6. 样本量规划｜每组至少需要几笼（图2）
% 新实验每笼6只，计划差异和笼均值的标准差都是假设值，单位g。
delta = 0.30;  % 改成0.20，重跑本节，观察所需笼数的变化。
sd_cage_mean = 0.25;
planning_alpha = 0.05;
target_power = 0.80;
candidate_n = 2:100;
% 预留与候选笼数等长的向量。第一个位置对应每组2笼。
candidate_power = zeros(size(candidate_n));
for i = 1:numel(candidate_n)
    trial_n = candidate_n(i);
    df_plan = 2 * trial_n - 2;
    % 真实差异除以均数差的理论标准误，得到非中心参数。
    planning_se = sd_cage_mean * sqrt(2 / trial_n);
    ncp = delta / planning_se;
    % 原假设下用普通t分布确定临界值，双侧各留alpha/2。
    cutoff = tinv(1 - planning_alpha / 2, df_plan);
    % 有差异时用非中心t分布。nctcdf默认左尾，upper给出右尾。
    left = nctcdf(-cutoff, df_plan, ncp);
    right = nctcdf(cutoff, df_plan, ncp, 'upper');
    candidate_power(i) = left + right;
end
% 筛出正文每组3笼的功效。两个向量相同位置对应同一个方案。
n = 3;
power_at_3 = candidate_power(candidate_n == n);
fprintf('希望识别的差异=%.2f g，笼均值标准差=%.2f g。\n',delta,sd_cage_mean);
fprintf('每组%d笼，功效=%.7f（%.1f%%）。\n',n,power_at_3,100 * power_at_3);
% 第一次达标的位置决定最少笼数。若没有达标的笼数，first_pass保留为NaN。
first = find(candidate_power >= target_power, 1, 'first');
first_pass = NaN;
if isempty(first)
    fprintf('每组试到%d笼，仍未达到%.0f%%的目标功效。\n',max(candidate_n),100 * target_power);
else
    first_pass = candidate_n(first);
    if first > 1
        fprintf('少一笼 | 每组%d笼，功效=%.7f。\n',candidate_n(first-1),candidate_power(first-1));
    end
    fprintf('达到%.0f%%目标，每组最少%d笼，功效=%.7f。\n',100 * target_power,first_pass,candidate_power(first));
    fprintf('两组合计%d笼，每笼6只，共%d只。\n',2 * first_pass,2 * first_pass * 6);
end
