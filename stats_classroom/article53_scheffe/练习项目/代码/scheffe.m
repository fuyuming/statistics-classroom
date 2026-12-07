%% 统计课堂53：Scheffé 线性对比（MATLAB 可分节运行）
% 目标：从本篇构造的假设教学数据（单位 N）计算普通 t 与 Scheffé 区间。
% 文件使用 UTF-8；需要 Statistics and Machine Learning Toolbox 的 tinv、tcdf、finv、fcdf。
% 在 MATLAB 按 Run Section 分节运行或 Run 全文；结果只显示在命令窗口。

%% 1. 读取数据：先确认字段和示例行
code_dir = fileparts(mfilename('fullpath'));
candidate_paths = {fullfile(pwd, 'data.csv'), fullfile(pwd, '..', 'data.csv'), ...
    fullfile(code_dir, 'data.csv'), fullfile(code_dir, '..', 'data.csv')};
csv_path = '';
for i = 1:numel(candidate_paths) % i 是候选路径的下标
    if isfile(candidate_paths{i})
        csv_path = candidate_paths{i};
        break
    end
end
if isempty(csv_path)
    error('找不到 data.csv：请把 Current Folder 设为项目根目录或代码目录。');
end
data = readtable(csv_path); % readtable读取CSV并返回带字段名的表
if ~all(ismember({'id','group','force_N'}, data.Properties.VariableNames))
    error('缺少必要字段id、group或force_N。');
end
if any(ismissing(data), 'all')
    error('数据含缺失值，请先处理后再分析。');
end
disp('数据列：');
disp(data.Properties.VariableNames');
disp(head(data));
data.group = categorical(data.group, {'A','B','C'}); % categorical 固定组类别和顺序
groups = categorical({'A','B','C'})';
if any(ismissing(data.group))
    error('group 必须只包含 A、B、C，且不能缺失。');
end
means = zeros(3, 1); % zeros 先分配 3x1 数值向量
ns = zeros(3, 1);
for i = 1:3
    values = data.force_N(data.group == groups(i)); % 逻辑下标筛出第 i 组
    means(i) = mean(values);
    ns(i) = numel(values);
end
if any(ns == 0)
    error('A、B、C三组都必须有数据。');
end
fprintf('组均值：A=%.8f；B=%.8f；C=%.8f\n', means);
fprintf('样本量：A=%d；B=%d；C=%d\n', ns);

%% 2. 用组内偏差计算 SSE、自由度和 MSE
N = height(data);
k = numel(groups);
nu = N - k; % 每组估计一个均数，因此误差自由度是N-k
SSE = 0;
for i = 1:k
    values = data.force_N(data.group == groups(i));
    deviations = values - means(i);
    SSE = SSE + sum(deviations .^ 2); % .^ 2 是逐元素平方
end
MSE = SSE / nu;
fprintf('SSE=%.8f；nu=%d；MSE=%.8f\n', SSE, nu, MSE);

%% 3. 每行一个对比，计算普通 t 结果
alpha = 0.05; % 改成 0.01 可练习 99% 校准
if alpha <= 0 || alpha >= 1
    error('alpha 必须在 0 和 1 之间。');
end
names = {'对比1','对比2','对比3'};
% 每一行依次是 A、B、C 系数；第三行是等权平均减 A。
C = [-1 1 0
     -1 0 1
     -1 0.5 0.5];
if any(abs(sum(C, 2)) > 1e-12)
    error('每行对比系数必须加总为 0。');
end
disp('当前系数（列顺序 A、B、C）：');
disp(array2table(C, 'VariableNames', {'A','B','C'}, 'RowNames', names));
t_crit = tinv(1 - alpha / 2, nu); % tinv 的 .975 是双侧5%的左侧分位点
estimate = zeros(3, 1);
se = zeros(3, 1);
t_value = zeros(3, 1);
p_t = zeros(3, 1);
ci_t = zeros(3, 2);
for i = 1:3
    coefficients = C(i, :)'; % (i,:) 取第 i 行，' 转成列向量
    % .*表示对应元素相乘，再sum相加，得到该对比的均数差估计。
    estimate(i) = sum(coefficients .* means);
    se(i) = sqrt(MSE * sum(coefficients .^ 2 ./ ns)); % ./ 是逐元素相除
    t_value(i) = estimate(i) / se(i);
    p_t(i) = 2 * tcdf(-abs(t_value(i)), nu); % tcdf 给左尾；乘2得到双侧P
    ci_t(i, :) = estimate(i) + [-1 1] * t_crit * se(i);
end

%% 4. Scheffé 校准：保护所有零和线性对比
% finv输入左侧累计概率、分子自由度k-1、分母自由度nu，返回F临界点。
% alpha=.05时，累计概率.95对应右尾概率.05。
f_crit = finv(1 - alpha, k - 1, nu);
S = sqrt((k - 1) * f_crit);
ci_scheffe = [estimate - S * se, estimate + S * se];
f_value = (t_value .^ 2) / (k - 1);
p_scheffe = fcdf(f_value, k - 1, nu, 'upper'); % upper 取 F 分布右尾
confidence_level = 100 * (1 - alpha);
fprintf('\nalpha=%.2f；t_crit=%.10f；Scheffe_S=%.10f；区间置信水平=%.1f%%\n', ...
    alpha, t_crit, S, confidence_level);
% table把每个向量放入一列；(:,1)和(:,2)分别取所有行的下限和上限。
result_table = table(estimate, se, t_value, p_t, p_scheffe, ...
    ci_t(:, 1), ci_t(:, 2), ci_scheffe(:, 1), ci_scheffe(:, 2), ...
    'RowNames', names, 'VariableNames', {'estimate_N','SE_N','t_value','p_t', ...
    'p_scheffe','t_low','t_high','scheffe_low','scheffe_high'});
disp('完整结果表：普通 t 与 Scheffé 的上下限都在表中：');
disp(result_table);
fprintf('普通区间针对单项比较；Scheffé区间同时覆盖整族零和线性对比。\n');

%% 5. 让结论随输入改变，并回顾整体 ANOVA
for i = 1:3
    if p_t(i) < alpha
        ordinary = '普通 t：拒绝H0';
    else
        ordinary = '普通 t：不拒绝H0';
    end
    if p_scheffe(i) < alpha
        scheffe_text = 'Scheffé：拒绝H0';
    else
        scheffe_text = 'Scheffé：不拒绝H0';
    end
    fprintf('%s（对比为0）：%s；%s。\n', names{i}, ordinary, scheffe_text);
end
grand_mean = mean(data.force_N);
SSB = sum(ns .* (means - grand_mean) .^ 2);
F_overall = (SSB / (k - 1)) / MSE;
p_overall = fcdf(F_overall, k - 1, nu, 'upper');
fprintf('整体 ANOVA F=%.8f，P=%.8f（整体检验，不是某一对比。）\n', ...
    F_overall, p_overall);
fprintf('每个对比的 H0 是该加权均值差等于0；Scheffé 调整P用于整族校准，\n');
fprintf('不表示单项统计量本身服从一个新的F分布。\n');
