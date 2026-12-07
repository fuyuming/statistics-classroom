% 统计课堂53：Scheffé两两比较（UTF-8，MATLAB可分节运行）
% 目标：从原始读数得到B-A、C-A、B-C的普通t与Scheffé区间。
% 第6节对照Tukey–Kramer；第7节计算B、C均数平均相对A的Scheffé线性对比。
% 数据是本篇假设教学数据（单位N）；需要Statistics and Machine Learning Toolbox。
% Current Folder可设为项目根目录或代码目录；Run Section或Run全文。

%% 1. 读取数据与组均数
% 按当前目录、上一级目录的顺序找CSV；大括号按位置取一个路径。
candidate_paths = {'data.csv', fullfile('..', 'data.csv')};
csv_path = '';
for i = 1:numel(candidate_paths)
    candidate = candidate_paths{i};
    if isfile(candidate)
        csv_path = candidate;
        break
    end
end
if isempty(csv_path)
    error('找不到data.csv，请从项目根目录或代码目录运行。');
end
data = readtable(csv_path); % 返回含id、group、force_N字段的table
required = {'id', 'group', 'force_N'};
has_required = all(ismember(required, data.Properties.VariableNames));
if ~has_required
    error('缺少id、group或force_N字段。');
end
if any(ismissing(data), 'all')
    error('数据含缺失值。');
end
% categorical把组别定义为类别；三行依次对应A、B、C。
groups = categorical({'A'; 'B'; 'C'});
data.group = categorical(data.group, {'A', 'B', 'C'});
if any(ismissing(data.group))
    error('group必须只包含A、B、C。');
end
disp(head(data));
means = zeros(3, 1); % zeros预分配三组均数返回向量
ns = zeros(3, 1);
for i = 1:3 % MATLAB下标从1开始，i对应A、B、C
    group_mask = data.group == groups(i);
    values = data.force_N(group_mask); % 逻辑索引取第i组
    means(i) = mean(values);
    ns(i) = numel(values);
end
if any(ns == 0)
    error('A、B、C三组都必须有数据。');
end
% table把组名、均数和件数分别排成一列。
summary_table = table(groups, means, ns, ...
    'VariableNames', {'group', 'mean_N', 'n'});
disp(summary_table);

%% 2. 用组内偏差得到SSE、自由度和MSE
% SSE是误差平方和（组内平方和），MSE是均方误差（误差均方）；MSE=SSE/nu。
N = height(data);
k = numel(groups);
nu = N - k; % 估计k个组均数后，误差自由度为N-k
SSE = 0;
for i = 1:k
    group_mask = data.group == groups(i);
    values = data.force_N(group_mask);
    deviations = values - means(i);
    squared_deviations = deviations .^ 2; % .^逐个元素平方
    SSE = SSE + sum(squared_deviations);
end
MSE = SSE / nu;
fprintf('SSE=%.8f nu=%d MSE=%.8f\n', SSE, nu, MSE);

%% 3. 三个两两比较：直接相减并计算普通t
alpha = 0.05; % 改为0.01只改变阈值和区间，不改变调整P的数值
if alpha <= 0 || alpha >= 1
    error('alpha必须在0和1之间。');
end
names = {'B-A'; 'C-A'; 'B-C'};
% first_index/second_index按A=1、B=2、C=3指定每行的两组。
first_index = [2; 3; 2];
second_index = [1; 1; 3];
% tinv输入左侧累计概率和自由度，返回t分位点；双侧alpha=.05时输入.975。
t_crit = tinv(1 - alpha / 2, nu);
estimate = zeros(3, 1);
SE_N = zeros(3, 1);
t_value = zeros(3, 1);
p_t = zeros(3, 1);
t_low = zeros(3, 1);
t_high = zeros(3, 1);
for i = 1:3
    first = first_index(i);
    second = second_index(i);
    estimate(i) = means(first) - means(second);
    SE_N(i) = sqrt(MSE * (1 / ns(first) + 1 / ns(second)));
    t_value(i) = estimate(i) / SE_N(i);
    % tcdf返回左尾累计概率；按t分布对称性乘2，得到双侧P。
    p_t(i) = 2 * tcdf(-abs(t_value(i)), nu);
    t_low(i) = estimate(i) - t_crit * SE_N(i);
    t_high(i) = estimate(i) + t_crit * SE_N(i);
end

%% 4. Scheffé：k是模型组数；F右尾给整族调整P
% finv返回F分位点：输入左侧累计概率、分子自由度k-1、分母自由度nu。
% alpha=.05时输入.95，右尾保留.05。
f_crit = finv(1 - alpha, k - 1, nu);
S = sqrt((k - 1) * f_crit);
F_scheffe = t_value .^ 2 ./ (k - 1); % 每个t平方后都除以同一个k-1
p_scheffe = fcdf(F_scheffe, k - 1, nu, 'upper'); % upper取右尾
scheffe_low = estimate - S * SE_N;
scheffe_high = estimate + S * SE_N;
ordinary_decision = strings(3, 1);
scheffe_decision = strings(3, 1);
decision = strings(3, 1);
for i = 1:3
    ordinary_is_rejected = p_t(i) < alpha;
    if ordinary_is_rejected
        ordinary_decision(i) = "拒绝";
    else
        ordinary_decision(i) = "不拒绝";
    end
    scheffe_is_rejected = p_scheffe(i) < alpha;
    if scheffe_is_rejected
        scheffe_decision(i) = "拒绝";
    else
        scheffe_decision(i) = "不拒绝";
    end
    decision(i) = "普通t:" + ordinary_decision(i) ...
        + "; Scheffé:" + scheffe_decision(i);
end
% table按给定列名汇总每一行比较；上下限、P和统计量分别成列。
result_table = table(estimate, SE_N, t_value, F_scheffe, p_t, t_low, t_high, ...
    p_scheffe, scheffe_low, scheffe_high, ordinary_decision, ...
    scheffe_decision, decision, 'RowNames', names, ...
    'VariableNames', {'estimate_N', 'SE_N', 't', 'F_scheffe', 'p_t', ...
    't_low', 't_high', 'p_scheffe', 'scheffe_low', 'scheffe_high', ...
    'ordinary_decision', 'scheffe_decision', 'decision'});
confidence = 100 * (1 - alpha);
fprintf('alpha=%.2f S=%.8f（Scheffé置信水平=%.1f%%）\n', ...
    alpha, S, confidence);
disp(result_table);

%% 5. 动态结论：H0是该两组总体均数相等
for i = 1:3
    fprintf('%s：H0为两组总体均数相等；%s。\n', names{i}, decision(i));
end
fprintf('在模型前提且对应两组总体均数相等的H0下，单项t^2精确对应F(1,nu)。\n');
fprintf('F_scheffe=t^2/(k-1)用于调整P，不把它声称为F(k-1,nu)。\n');

%% 6. Tukey–Kramer：将同一对均数差换到q尺度
% p_scheffe与p_tukey已各自包含多重比较调整，直接与alpha比较，无需再次调整。
% anova1的第3个输出是模型统计信息；off关闭图形输出。
% multcompare使用这份模型信息，CType指定Tukey–Kramer，Alpha为显著性水平。
% Display=off只返回计算结果，不弹出比较图形。
[~, ~, anova_stats] = anova1(data.force_N, data.group, 'off');
[native_comparisons, ~, ~, ~] = multcompare(anova_stats, ...
    'CType', 'tukey-kramer', 'Alpha', alpha, 'Display', 'off');
% multcompare列含义：第1/2列是组下标，第3/5列是区间，第4列是差，第6列是P。
q_value = sqrt(2) * abs(t_value);
qden = SE_N / sqrt(2);
qcrit_scheffe = sqrt(2) * S;
p_tukey = zeros(3, 1);
tukey_low = zeros(3, 1);
tukey_high = zeros(3, 1);
matched = false(3, 1);
for i = 1:3
    first_name = string(groups(first_index(i)));
    second_name = string(groups(second_index(i)));
    for j = 1:size(native_comparisons, 1)
        native_first = string(anova_stats.gnames{native_comparisons(j, 1)});
        native_second = string(anova_stats.gnames{native_comparisons(j, 2)});
        same_direction = native_first == first_name && native_second == second_name;
        reverse_direction = native_first == second_name && native_second == first_name;
        if same_direction
            matched(i) = true;
            p_tukey(i) = native_comparisons(j, 6);
            tukey_low(i) = native_comparisons(j, 3);
            tukey_high(i) = native_comparisons(j, 5);
        elseif reverse_direction
            matched(i) = true;
            p_tukey(i) = native_comparisons(j, 6);
            tukey_low(i) = -native_comparisons(j, 5);
            tukey_high(i) = -native_comparisons(j, 3);
        end
    end
end
if any(~matched)
    error('没有找到对应组对的原生Tukey–Kramer结果。');
end
% 先将原生区间对齐到B-A，再用其半宽除以q分母，反推出共同q临界值。
qcrit = (tukey_high(1) - tukey_low(1)) / (2 * qden(1));
% repmat把共同门槛复制到每行，便于与各对q并列显示。
qcrit_column = repmat(qcrit, 3, 1);
qcrit_scheffe_column = repmat(qcrit_scheffe, 3, 1);
tukey_decision = strings(3, 1);
scheffe_q_decision = strings(3, 1);
for i = 1:3
    if p_tukey(i) < alpha
        tukey_decision(i) = "拒绝";
    else
        tukey_decision(i) = "不拒绝";
    end
end
for i = 1:3
    if q_value(i) > qcrit_scheffe
        scheffe_q_decision(i) = "拒绝";
    else
        scheffe_q_decision(i) = "不拒绝";
    end
end
result_table.q = q_value;
result_table.qcrit = qcrit_column;
result_table.p_tukey = p_tukey;
result_table.tukey_low = tukey_low;
result_table.tukey_high = tukey_high;
result_table.qcrit_scheffe = qcrit_scheffe_column;
result_table.tukey_decision = tukey_decision;
result_table.scheffe_q_decision = scheffe_q_decision;
fprintf('qcrit=%.8f qcrit_scheffe=%.8f\n', qcrit, qcrit_scheffe);
disp('同一q对应的两套门槛和判断（H0为对应两组总体均数相等）：');
disp(result_table(:, {'q', 'qcrit', 'qcrit_scheffe', ...
    'tukey_decision', 'scheffe_q_decision'}));
disp('两种方法各自的调整P和同时区间：');
disp(result_table(:, {'p_tukey', 'tukey_low', 'tukey_high', ...
    'p_scheffe', 'scheffe_low', 'scheffe_high'}));
fprintf('Tukey–Kramer按q参考分布校准P；Scheffé改写到q尺度后仍按F界限校准P。\n');

%% 7. 多组线性对比：B、C两个均数的平均减A
% means和ns按A、B、C排列；仍用同一模型的MSE、k、nu和S。
% 两个工艺均数各取一半，不按样本件数改变目标权重。
avg_estimate = (means(2) + means(3)) / 2 - means(1);
% 三组独立：均数方差MSE/n乘权重平方后相加；A的(-1)^2=1。
avg_variance = MSE * (1 / ns(1) + 0.5^2 / ns(2) + 0.5^2 / ns(3));
avg_se = sqrt(avg_variance);
avg_t = avg_estimate / avg_se;
avg_F = avg_t^2 / (k - 1);
avg_p = fcdf(avg_F, k - 1, nu, 'upper');
% 独立的avg_result保留这一行，前面三对比较的result_table不改变。
avg_result = table(avg_estimate, avg_se, avg_t, avg_F, avg_p, ...
    avg_estimate - S * avg_se, avg_estimate + S * avg_se, ...
    'VariableNames', {'estimate_N', 'SE_N', 't', 'F_scheffe', ...
    'p_scheffe', 'scheffe_low', 'scheffe_high'});
disp('B、C均数平均-A：H0为这个加权总体均数差等于0。');
disp(avg_result);
if avg_p < alpha
    avg_decision = '拒绝';
else
    avg_decision = '不拒绝';
end
fprintf('按当前alpha的Scheffé判断：%s。\n', avg_decision);
