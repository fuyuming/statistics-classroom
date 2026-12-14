%% 统计课堂62：三因素方差分析的平方和分解
% 把本目录设为 Current Folder，按节运行；本脚本只使用 heat.csv。
format long g
root = pwd;
data = readtable(fullfile(root, "heat.csv"));
factors = ["suit", "env", "state"];

%% 1. 读入数据，计算总均数、总平方和、组内和组间平方和
data(1:min(5, height(data)), :)
grand_mean = mean(data.score);
total_ss = sum((data.score - grand_mean).^2);
% 表格的每一行用三个分类变量分组，第一项输出是每个人的组编号。
cell_id = findgroups(data(:, factors));
counts = accumarray(cell_id, 1);
assert(all(counts==counts(1)) && numel(counts)==20,'需要20组且每组人数相等')
% splitapply 求出各组均数，再用组编号给每个人填上对应的均数。
cell_mean = splitapply(@mean, data.score, cell_id);
fitted_cell_mean = cell_mean(cell_id);
within_ss = sum((data.score - fitted_cell_mean).^2);
between_ss = sum((fitted_cell_mean - grand_mean).^2);
cell_means = groupsummary(data, factors, "mean", "score");
grand_mean
total_ss
within_ss
between_ss
cell_means

%% 2. 按 A、B、C、AB、AC、BC、ABC 分组，分解组间平方和
% 每次分组后把组均数回填每位受试者，再计算（组均数-总均数）平方和。
terms = ["suit", "env", "state", "suit:env", "suit:state", "env:state", "suit:env:state"];
term_groups = {"suit","env","state",["suit","env"], ...
    ["suit","state"],["env","state"],factors};
raw_group_ss = zeros(1, 7);
for j = 1:7
    group_id = findgroups(data(:,term_groups{j}));
    group_mean = splitapply(@mean, data.score, group_id);
    fitted_group_mean = group_mean(group_id);
    raw_group_ss(j) = sum((fitted_group_mean - grand_mean).^2);
end
% 第4至6项是二因素交互，扣除相应主效应。第7项再扣除前六项。
effect_ss = raw_group_ss;
effect_ss(4) = raw_group_ss(4) - raw_group_ss(1) - raw_group_ss(2);
effect_ss(5) = raw_group_ss(5) - raw_group_ss(1) - raw_group_ss(3);
effect_ss(6) = raw_group_ss(6) - raw_group_ss(2) - raw_group_ss(3);
effect_ss(7) = between_ss - sum(effect_ss(1:6));
ss_table = table(terms', raw_group_ss', effect_ss', ...
    'VariableNames', ["term", "raw_group_ss", "ss"]);
ss_table

%% 3. 按水平数计算 df、MS、F 和右尾 P，并用原生 ANOVA 核验
levels_n = zeros(1, 3);
for j = 1:3
    levels_n(j) = numel(unique(data.(factors(j))));
end
df = [levels_n - 1, (levels_n(1)-1)*(levels_n(2)-1), ...
    (levels_n(1)-1)*(levels_n(3)-1), (levels_n(2)-1)*(levels_n(3)-1), prod(levels_n - 1)];
error_df = height(data) - prod(levels_n);
error_ms = within_ss / error_df;
ms = effect_ss ./ df;
F_value = ms ./ error_ms;
% upper 直接取 F 分布右尾概率，避免小概率因 1 减去接近 1 的数而被舍入至 0。
p_value = fcdf(F_value, df, error_df, 'upper');
anova_manual = table(terms', df', effect_ss', ms', F_value', p_value', ...
    'VariableNames', ["term", "df", "ss", "ms", "F", "p"]);
anova_manual
% full 表示主效应及所有交互项均入模，off 只关闭结果弹窗。
[~, anova_native, stats] = anovan(data.score, {data.suit, data.env, data.state}, ...
    'model', 'full', 'varnames', {'suit', 'env', 'state'}, 'display', 'off');
anova_native
three_way = cell2mat(anova_native(8, 6:7))


%% 4. 模型简化：按原例走一遍，每一步查看当前模型再继续
% 每行是一名受试者，三列均为分类变量。星号展开主效应和交互项。
heat = data;
for j = 1:3
    heat.(factors(j)) = categorical(heat.(factors(j)));
end
m0 = fitlm(heat, 'score ~ suit*env*state');
% anova(...,'component') 给出每一项的检验。先看最高阶交互。
anova(m0,'component')
% 去掉三因素交互，保留全部二因素交互。
m1 = fitlm(heat, 'score ~ suit*env + suit*state + env*state');
anova(m1,'component')
% 从 m1 去掉军装与活动状态的交互。
m2 = fitlm(heat, 'score ~ suit*env + env*state');
anova(m2,'component')
% 从 m2 去掉军装与环境的交互。env*state 包含两个主效应。
m3 = fitlm(heat, 'score ~ suit + env*state');
anova(m3,'component')

%% 5. 比较相邻模型，用删项前的残差均方做分母
models = {m0,m1,m2,m3};
RSS = zeros(4,1);
residual_df = zeros(4,1);
bc_F = zeros(4,1);
for k = 1:4
    RSS(k) = models{k}.SSE;
    residual_df(k) = models{k}.DFE;
    t = anova(models{k},'component');
    % 保留的环境与状态交互，在四张表中的名称均为 env:state。
    bc_F(k) = t{'env:state','F'};
end
residual_ms = RSS ./ residual_df;
model_table = table(["M0";"M1";"M2";"M3"],RSS,residual_df,residual_ms,bc_F)
% diff 做后一项减前一项，算出三次删项分别增加的平方和与自由度。
added_df = diff(residual_df);
F_drop = (diff(RSS) ./ added_df) ./ residual_ms(1:3);
P_drop = fcdf(F_drop,added_df,residual_df(1:3),'upper');
steps = table(["ABC";"AC";"AB"],added_df,F_drop,P_drop)
% 同一批人用于各次重拟合。原例的简化路径不自动适用于别的数据。
grid = unique(heat(:,factors),'rows');
grid.full = predict(m0,grid);
grid.reduced = predict(m3,grid);
grid
