% 统计课堂 62 · 三因素方差分析与逐项简化模型（UTF-8）
% 用100人的热感觉评分复算表2至表4，比较全模型与简化模型的拟合均数。
% 评分来自颜艳、王彤主编《医学统计学》第5版例11-3、表11-11。
% 需要 MATLAB 及 Statistics and Machine Learning Toolbox，后者提供 anovan、fitlm 等函数。
% 将解压后的“练习项目”设为 Current Folder，从第1节按序运行，或在命令窗口输入 run62。
% 在命令窗口和工作区查看 ss_table、anova_manual、model_table、steps、grid。默认不写文件。

%% 1. 100个人的总变异，多少在组内，多少在组间？
format long g
root = pwd;
data = readtable(fullfile(root, "heat.csv"));
% 一行1人。suit 是军装 A，env 是环境 B，state 是活动状态 C，score 单位为分。
% dry、wet 表示干燥和潮湿，rest、move 表示静坐和活动。先看第1至5行，冒号取所有列。
preview = data(1:5, :);
preview
% 练习时把下一行的 0 改成 1，从第1节重跑。重新读表不会累加，也不会改写 CSV。
score_shift = 0;
data.score = data.score + score_shift;
factors = ["suit", "env", "state"];
assert(~any(ismissing(data), 'all'), '请先核对表格中的缺失值')
grand_mean = mean(data.score);
% 先算每个人与总均数之差，再用 .^2 对每一个差平方，最后用 sum 加总。
total_ss = sum((data.score - grand_mean).^2);
% findgroups 为每一行标出所属的三因素组合，编号只用于后面的分组计算。
cell_id = findgroups(data(:, factors));
% accumarray 对每个组的编号计数，检查本例20组且每组人数相等。
counts = accumarray(cell_id, 1);
assert(all(counts == counts(1)) && numel(counts) == 20, '需要20组且每组人数相等')
% splitapply 按组调用 @mean 指定的均数函数。cell_mean(cell_id) 用每个人的组号查找组均数。
cell_mean = splitapply(@mean, data.score, cell_id);
fitted_cell_mean = cell_mean(cell_id);
% 第一个人穿 A1，在干燥环境中静坐。== 找到组号相同的人，原表这5个评分的均数为0.18。
first_group = cell_id == cell_id(1);
first_scores = data.score(first_group);
first_scores
fitted_cell_mean(first_group)
% 评分减本组均数得到组内偏差，组均数减总均数得到组间偏差。每个组均数已出现5次。
within_ss = sum((data.score - fitted_cell_mean).^2);
between_ss = sum((fitted_cell_mean - grand_mean).^2);
% groupsummary 对每个组合只保留一行，mean_score 与正文表1的均数对应。
% 用原表核对总平方和、组内及组间平方和（分²），应有 350.565184 = 34.388440 + 316.176744。
cell_means = groupsummary(data, factors, "mean", "score");
grand_mean
total_ss
within_ss
between_ss
cell_means

%% 2. 按 A、B、C、AB、AC、BC、ABC 分组，分解组间平方和
% 先算每个分组方案能解释的原始平方和，再从交互项中扣除相应主效应。
terms = ["suit", "env", "state", "suit:env", "suit:state", "env:state", "suit:env:state"];
term_groups = {"suit", "env", "state", ["suit", "env"], ...
    ["suit", "state"], ["env", "state"], factors};
raw_group_ss = zeros(1, 7);
for j = 1:7
    % 花括号取出第 j 种分组要用的列名。第6次循环取 env 和 state 两列，分成4组。
    group_id = findgroups(data(:, term_groups{j}));
    group_mean = splitapply(@mean, data.score, group_id);
    fitted_group_mean = group_mean(group_id);
    raw_group_ss(j) = sum((fitted_group_mean - grand_mean).^2);
end
% AB、AC、BC 要扣去各自的两个主效应。ABC 再扣去前六项，留下三因素交互。
effect_ss = raw_group_ss;
effect_ss(4) = raw_group_ss(4) - raw_group_ss(1) - raw_group_ss(2);
effect_ss(5) = raw_group_ss(5) - raw_group_ss(1) - raw_group_ss(3);
% 对照表2的 B×C 行。从305.926568扣除 B 和 C 的9.922500与283.316224，得到12.687844。
effect_ss(6) = raw_group_ss(6) - raw_group_ss(2) - raw_group_ss(3);
effect_ss(7) = between_ss - sum(effect_ss(1:6));
% 单引号转置，把7个值竖排成一列。raw_group_ss 是组间SS，ss 是扣掉低阶项后的效应SS。
% 第7行留下的1.608226是三因素交互平方和。最后一列合计应等于 between_ss。
ss_table = table(terms', raw_group_ss', effect_ss', ...
    'VariableNames', ["term", "raw_group_ss", "ss"]);
ss_table
sum(effect_ss)

%% 3. 按水平数计算 df、MS、F 和右尾 P，并用原生 ANOVA 核验
levels_n = zeros(1, 3);
for j = 1:3
    % data.(...) 按列名取数据。unique 留下不同取值，numel 计算水平数。
    column = data.(factors(j));
    levels_n(j) = numel(unique(column));
end
assert(isequal(levels_n, [5, 2, 2]), '本例需要5种军装、2种环境和2种活动状态')
% 主效应 df 是水平数减1。交互项的 df 等于相关独立对比数的乘积，三因素项为4×1×1。
df_a = levels_n(1) - 1;
df_b = levels_n(2) - 1;
df_c = levels_n(3) - 1;
df = [df_a, df_b, df_c, df_a*df_b, df_a*df_c, df_b*df_c, df_a*df_b*df_c];
% 100人估计了20个组均数，误差 df 为80。./ 让每个效应的平方和除以它对应的 df。
error_df = height(data) - numel(counts);
error_ms = within_ss / error_df;
ms = effect_ss ./ df;
F_value = ms ./ error_ms;
% fcdf 的 upper 直接求 F 分布右尾概率，避免1减去接近1的数造成舍入误差。
p_value = fcdf(F_value, df, error_df, 'upper');
anova_manual = table(terms', df', effect_ss', ms', F_value', p_value', ...
    'VariableNames', ["term", "df", "ss", "ms", "F", "p"]);
anova_manual

% anovan 的 full 表示包含全部主效应与交互，off 只关闭结果弹窗。
% 波浪号跳过第一个输出。第二个输出给出方差分析表，按项名与 anova_manual 逐行核对。
[~, anova_native, stats] = anovan(data.score, {data.suit, data.env, data.state}, ...
    'model', 'full', 'varnames', {'suit', 'env', 'state'}, 'display', 'off');
anova_native
% 先在 anova_native 中核对第8行确为三因素交互，再取第6列F和第7列P供后续对照。
% cell2mat 把两个单元格转为两个数。原表中 F(4,80) 约0.935，P 约0.448。
three_way = cell2mat(anova_native(8, 6:7));
three_way
% env:state 检验平均的 B×C。三因素行检验 B×C 是否随军装而变，本例未检出这种变化。

%% 4. 逐步简化模型，每次先看当前模型再决定下一步
% 把三个因素转为分类变量，星号表示展开主效应和相应的所有交互项。
heat = data;
for j = 1:3
    heat.(factors(j)) = categorical(heat.(factors(j)));
end
% fitlm 拟合指定模型，anova 的 component 选项按效应给出检验。看 pValue 列。
% 本节复现正文的探索性选择。每轮从允许删的项中挑 P 最大且大于0.05的一项。
% M0 保留三因素交互时，它包含的全部低阶项都要保留，故只试删 A×B×C。
m0 = fitlm(heat, 'score ~ suit*env*state');
table0 = anova(m0, 'component');
table0
% 原表 A×B×C 的 P 约0.448，先删它，再比较 M1 中三个二因素项。
m1 = fitlm(heat, 'score ~ suit*env + suit*state + env*state');
table1 = anova(m1, 'component');
table1
% M1 中 A×C 的 P 约0.489，大于 A×B 的0.345。只删 A×C，重新拟合 M2。
m2 = fitlm(heat, 'score ~ suit*env + env*state');
table2 = anova(m2, 'component');
table2
% M2 中 A×B 的 P 约0.342，仍大于0.05。B×C 的 P 小于0.001，只删 A×B。
m3 = fitlm(heat, 'score ~ suit + env*state');
table3 = anova(m3, 'component');
table3
% M3 可试删的 A 和 B×C 的 P 均小于0.05。保留 B×C 就要保留 B、C，故在此停止。
% 这里的公式只复现原例。换数据时应重新检查研究目的和每轮结果。

%% 5. 比较相邻模型，用删项前的残差均方做分母，并查看20组拟合均数
models = {m0, m1, m2, m3};
RSS = zeros(4, 1);
residual_df = zeros(4, 1);
bc_F = zeros(4, 1);
for k = 1:4
    % models{k} 取第 k 个模型。SSE 是残差平方和，DFE 是残差自由度。
    RSS(k) = models{k}.SSE;
    residual_df(k) = models{k}.DFE;
    t = anova(models{k}, 'component');
    % 四个模型都保留 env:state，按行名取它的F，不依赖该行在表中的数字位置。
    bc_F(k) = t{'env:state', 'F'};
end
% 残差均方是每个模型的SSE除以自身残差df，前三个模型分别是三次删项比较的分母。
residual_ms = RSS ./ residual_df;
model_names = ["M0"; "M1"; "M2"; "M3"];
model_table = table(model_names, RSS, residual_df, residual_ms, bc_F);
model_table
% diff 用后一项减前一项。第1至3个分母分别来自删项前的 M0、M1、M2。
added_df = diff(residual_df);
added_ss = diff(RSS);
added_ms = added_ss ./ added_df;
F_drop = added_ms ./ residual_ms(1:3);
P_drop = fcdf(F_drop, added_df, residual_df(1:3), 'upper');
removed = ["ABC"; "AC"; "AB"];
steps = table(removed, added_df, F_drop, P_drop);
steps
% 练习。第4项是 A×B，第3个模型是 M2。先手算 F，再与 steps 的最后一行核对，约为1.143。
ab_ms = effect_ss(4) / df(4);
ab_F = ab_ms / residual_ms(3);
ab_F

% unique(...,'rows') 列出本例20种因素组合。full 是M0拟合均数，reduced 是M3拟合均数。
% predict 计算各条件的拟合均数。找 A1、dry、rest 这一行，原表两列为0.1800与0.2356，评分加1后两列都加1。
grid = unique(heat(:, factors), 'rows');
grid.full = predict(m0, grid);
grid.reduced = predict(m3, grid);
grid
