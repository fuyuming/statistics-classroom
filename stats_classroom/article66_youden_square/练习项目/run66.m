% 统计课堂66　每个瘤系只有3只裸鼠，怎样比较4种药物组分？（UTF-8）
% 《试验设计与数据分析——基于R语言应用》例9-1，表9-1。每行一只裸鼠。
% 剂量为0、5、50 μg/g，按类别处理。0照录，不推断给药方式。移植瘤增殖读数未注明单位。
% 目标是认出尧敦方，再用两次残差平方和的减少量区分组分先入和调整后比较。
% 将当前文件夹设为本目录，从问题0逐节运行，或在命令窗口输入run66。结果留在工作区，不写文件。
% crosstab、fitlm、anovan、fcdf需要Statistics and Machine Learning Toolbox。

%% 0. 怎样给新试验排一张4行3列的尧敦方？
format short g
% 用1至4代表四种组分。每行向左轮换一格，先排出四行，每行只保留三个位置。
components = ["A"; "B"; "C"; "D"];
base = [1 2 3; 2 3 4; 3 4 1; 4 1 2];
% 固定随机种子便于复现。randperm给出无重复的随机排列，分别打乱行、列和标签。
rng(1406, "twister");
row_order = randperm(4);
column_order = randperm(3);
label_order = randperm(4);
% 第一个下标选行，第二个下标选列。再把矩阵中的编号当成位置，换成对应字母。
by_cell = base(row_order, column_order);
labels = components(label_order);
plan = labels(by_cell);
plan
% 横看每行3个字母互不重复，竖看每列A至D各一次。不要用新表替换已观察的组分。

%% 1. 教材里每个组分出现几次？A和B在哪些瘤系同现？
% readtable按首行列名读入，文本按字符串读。先看12行，首行是Ⅰ号瘤系、剂量0、组分A、读数80。
yd = readtable("youden.csv", "TextType", "string");
yd
% categorical限定合法水平，其他编码变为缺失。0、5、50只作教材标签，不推断给药含义。
yd.line = categorical(yd.line, 1:4);
yd.dose = categorical(yd.dose, [0 5 50]);
yd.component = categorical(yd.component, components);
% height数记录，ismissing标出空值，any中的'all'表示检查整张表。读数还须是有限数。
n = height(yd);
missing = ismissing(yd);
has_missing = any(missing, 'all');
numeric_y = isnumeric(yd.response);
if n ~= 12 || has_missing || ~numeric_y
    error("请核对表9-1的12条记录、三个分类编码和响应读数。")
end
finite_y = isfinite(yd.response);
valid_y = all(finite_y);
if ~valid_y
    error("请核对表9-1，响应读数须为有限数。")
end

% crosstab数每种组合有几条记录。先确认每个瘤系的三个剂量位置各有一只。
% 第一张表行是Ⅰ到Ⅳ，列是0、5、50。后两张表的列都是A到D，行分别是瘤系和剂量。
cell_check = crosstab(yd.line, yd.dose);
incidence = crosstab(yd.line, yd.component);
dose_check = crosstab(yd.dose, yd.component);
cell_check
incidence
dose_check
% 出现表中，1表示用过该组分，0表示未安排。不是把响应记为0。
% 冒号表示全选各行，第1、2列是A、B。.*逐行相乘，find返回两者都出现的行号。
ab = incidence(:, 1) .* incidence(:, 2);
ab_lines = find(ab == 1);
ab_lines
% 撇号交换行列，矩阵乘法把每对组分列的逐行乘积相加。对角线读出现次数，其他格读同现次数。
cooccur = incidence' * incidence;
cooccur
% 各剂量含四种组分各一次，瘤系内不能重复。diag取对角线，triu的1表示从对角线上方开始。
cells_ok = all(cell_check == 1, 'all');
doses_ok = all(dose_check == 1, 'all');
lines_ok = all(incidence <= 1, 'all');
counts = diag(cooccur);
square = true(4);
pairs = triu(square, 1);
counts_ok = all(counts == 3);
pairs_ok = all(cooccur(pairs) == 2);
if ~cells_ok || ~doses_ok || ~lines_ok || ~counts_ok || ~pairs_ok
    error("请核对表9-1的瘤系、剂量和组分，检查重复、漏记及同现次数。")
end

%% 2. 直接比较四个组分的均数，哪些瘤系的读数算进去了？
% double给出每条记录的类别编号。按问题1的顺序，剂量0、5、50分别对应1、2、3。
% splitapply按编号把y分组，@mean指定对每组求均数。
y = yd.response;
line_id = double(yd.line);
dose_id = double(yd.dose);
component_id = double(yd.component);
grand = mean(y);
line_means = splitapply(@mean, y, line_id);
dose_means = splitapply(@mean, y, dose_id);
means = splitapply(@mean, y, component_id);
group_means = table(components, means);
grand
line_means
dose_means
group_means
% A用Ⅰ、Ⅲ、Ⅳ的80、8、38，均数42。B缺Ⅰ，A缺Ⅱ。B减A还带着瘤系构成差异。
gap_ba = means(2) - means(1);
gap_ba

%% 3. 加上组分，哪一个模型的残差平方和减少了多少？
% fitlm按最小二乘拟合。~左边是读数，右边的1表示仅拟合总均数，+放入各主效应。
% 四个模型都用同一批12条记录。假定交互作用可忽略，误差独立、正态且方差相同。
fit_mean = fitlm(yd, "response ~ 1");
fit_component = fitlm(yd, "response ~ component");
fit_blocks = fitlm(yd, "response ~ line + dose");
fit_full = fitlm(yd, "response ~ line + dose + component");
% 残差是读数减拟合值。模型的SSE属性是残差平方和RSS，DFE是误差自由度。
rss_mean = fit_mean.SSE;
rss_component = fit_component.SSE;
rss_blocks = fit_blocks.SSE;
rss_full = fit_full.SSE;
df_mean = fit_mean.DFE;
df_component = fit_component.DFE;
df_blocks = fit_blocks.DFE;
df_error = fit_full.DFE;
model = ["仅均数"; "仅组分"; "瘤系和剂量"; "三项齐全"];
rss = [rss_mean; rss_component; rss_blocks; rss_full];
error_df = [df_mean; df_component; df_blocks; df_error];
models = table(model, rss, error_df);
models
% 怎样从原读数算出第3行的RSS？Fitted给出每只裸鼠的拟合值，顺序与原表相同。
% 只放瘤系和剂量时，第一只是行均数56加列均数75再减总均数，约74.0833。
block_fit = fit_blocks.Fitted;
block_error = y - block_fit;
block_square = block_error.^2;
% full_fit是再放入组分后的拟合值。第一只变为68.75。
full_fit = fit_full.Fitted;
dose_label = yd.dose;
block_cells = table(line_id, dose_label, y, block_fit, block_error, block_square, full_fit);
block_cells
% 将每只的残差平方按瘤系分组求和。再加四个小计，核对models里的第3行。
line_rss = splitapply(@sum, block_square, line_id);
line_labels = categories(yd.line);
block_by_line = table(line_labels, line_rss);
block_total = sum(line_rss);
block_by_line
block_total
% 前两行相减，组分先进入。后两行相减，先放瘤系和剂量，再看组分能额外解释多少。
ss_first = rss_mean - rss_component;
ss_adjusted = rss_blocks - rss_full;
% 各组分都恰有3只，可用组分均数复核第一种算法。.^2逐个平方，按各组只数加权后求和。
departures = means - grand;
squared = departures.^2;
weighted = counts .* squared;
ss_by_means = sum(weighted);
reductions = table(ss_first, ss_by_means, ss_adjusted);
reductions
% 原表前两个数都约2284.92。约1799.42才是控制两个区组后组分带来的减少量。

% 两组嵌套模型各自显示12行原始残差。
mean_error = fit_mean.Residuals.Raw;
component_error = fit_component.Residuals.Raw;
blocks_error = fit_blocks.Residuals.Raw;
full_error = fit_full.Residuals.Raw;
residuals_3 = table(y, mean_error, component_error, ...
    'VariableNames', {'y','before','after'});
residuals_4 = table(y, blocks_error, full_error, ...
    'VariableNames', {'y','before','after'});
residuals_3
residuals_4
rss_3 = table(rss_mean, rss_component, rss_mean - rss_component, ...
    'VariableNames', {'before','after','drop'});
rss_4 = table(rss_blocks, rss_full, rss_blocks - rss_full, ...
    'VariableNames', {'before','after','drop'});
rss_3
rss_4

%% 4. 控制瘤系和剂量后怎样检验组分？
% anovan的linear只放主效应，sstype为1指定I型平方和，按groups里的次序分配。
% varnames提供行名，display设为off关闭弹窗。第二个返回值是整张表，~略去单独的P值列表。
groups_a = {yd.component, yd.line, yd.dose};
groups_b = {yd.line, yd.dose, yd.component};
terms_a = {'component', 'line', 'dose'};
terms_b = {'line', 'dose', 'component'};
% 主分析先显示Ⅱ型平方和，控制其余两项。
[~, type2] = anovan(y, groups_b, 'model', 'linear', 'sstype', 2, ...
    'varnames', terms_b, 'display', 'off');
type2
[~, first] = anovan(y, groups_a, 'model', 'linear', 'sstype', 1, ...
    'varnames', terms_a, 'display', 'off');
[~, last] = anovan(y, groups_b, 'model', 'linear', 'sstype', 1, ...
    'varnames', terms_b, 'display', 'off');
first
last
% 比较component行和Error行。再从fitlm的两个模型中取每只的拟合值和原始残差，逐条相减。
fit_first = fitlm(yd, "response ~ component + line + dose");
fit_a = fit_first.Fitted;
fit_b = fit_full.Fitted;
errors_a = fit_first.Residuals;
errors_b = fit_full.Residuals;
err_a = errors_a.Raw;
err_b = errors_b.Raw;
fit_gap = abs(fit_a - fit_b);
err_gap = abs(err_a - err_b);
max_fit_gap = max(fit_gap);
max_err_gap = max(err_gap);
% 先取绝对值再取最大值，避免正负抵消。约10的负13次方量级可视为数值舍入。
order_check = table(max_fit_gap, max_err_gap);
order_check

%% 5. 控制瘤系和剂量后，怎样手算并核对组分的F检验？
% 新增自由度是两个模型误差自由度之差。numel数出各组均数的个数，再分别扣掉水平数减1。
df_added = df_blocks - df_error;
df_line = numel(line_means) - 1;
df_dose = numel(dose_means) - 1;
df_group = numel(means) - 1;
df_check = n - 1 - df_line - df_dose - df_group;
df_check
% 两种顺序共用完整模型的误差均方。这里只用调整后组分均方作分子。
mse = rss_full / df_error;
mse
ms_adjusted = ss_adjusted / df_added;
f_hand = ms_adjusted / mse;
% fcdf中两个自由度按分子、分母排列，upper求F分布的右尾概率。
p_hand = fcdf(f_hand, df_added, df_error, 'upper');
% 从Ⅱ型表取component行；Mean Sq由SS除以df得到。
from_model = [type2{4, 2}, type2{4, 3}, type2{4, 2} / type2{4, 3}, ...
    type2{4, 6}, type2{4, 7}];
from_rss = [ss_adjusted, df_added, ms_adjusted, f_hand, p_hand];
values = [from_rss; from_model];
comparison = array2table(values, 'VariableNames', {'SS','df','MS','F','P'}, ...
    'RowNames', {'from_rss','from_model'});
comparison
% 偏η²只对控制后组分计算，分母是调整后组分平方和加完整模型误差平方和。
partial_eta2 = ss_adjusted / (ss_adjusted + rss_full);
partial_eta2
% 事先定α为0.05。用未舍入的P判断。false表示证据不足，不能推断四个组分等效。
alpha = 0.05;
reject_equal = p_hand < alpha;
reject_equal

%% 6. 只把Ⅰ号瘤系的三个读数各加30，哪一种组分平方和会变？
% 逻辑条件选中Ⅰ的三行。在副本上改读数，教材原表yd保留。练习时可把30改成-30。
shift = 30;
selected = line_id == 1;
bonus = shift * selected;
changed = yd;
changed.response = y + bonus;
changed_rows = changed(selected, :);
changed_rows
% 减去原均数，看看谁分到了额外的30。Ⅰ缺B，另外三种组分各有一条读数来自Ⅰ。
new_means = splitapply(@mean, changed.response, component_id);
gain = new_means - means;
mean_change = table(components, means, new_means, gain);
mean_change
% 只改读数，故分组与行名沿用问题4。组分先入看第2行，组分后入看第4行。
[~, new_first] = anovan(changed.response, groups_a, 'model', 'linear', 'sstype', 1, ...
    'varnames', terms_a, 'display', 'off');
[~, new_last] = anovan(changed.response, groups_b, 'model', 'linear', 'sstype', 1, ...
    'varnames', terms_b, 'display', 'off');
new_ss_first = new_first{2, 2};
new_ss_adjusted = new_last{4, 2};
% 用新的读数重拟合两个嵌套模型。检查RSS减少量与new_last组分行平方和是否吻合。
new_fit_full = fitlm(changed, "response ~ line + dose + component");
new_fit_blocks = fitlm(changed, "response ~ line + dose");
new_sse = new_fit_full.SSE;
new_rss_blocks = new_fit_blocks.SSE;
new_reduction = new_rss_blocks - new_sse;
new_reduction
% 变式也按正文图4、图5的两行算。
new_fit_mean = fitlm(changed, "response ~ 1");
new_fit_component = fitlm(changed, "response ~ component");
new_rss_mean = new_fit_mean.SSE;
new_rss_component = new_fit_component.SSE;
% 第一行只用总均数和组分均数比较。第二行在瘤系和剂量基础上加入组分。
new_before = [new_rss_mean; new_rss_blocks];
new_after = [new_rss_component; new_sse];
new_drop = new_before - new_after;
% 只改读数，自由度不变。两行各自的组分均方都要除以变式完整模型的误差均方。
new_mse = new_sse / df_error;
new_group_ms = new_drop / df_added;
new_f_hand = new_group_ms / new_mse;
% 第6列是F。组分先入取第2行，后入取第4行。
new_f_model = [new_first{2, 6}; new_last{4, 6}];
entry = ["first"; "last"];
new_rss_check = table(entry, new_before, new_after, new_drop, new_f_hand, new_f_model, ...
    'VariableNames', {'entry', 'before', 'after', 'drop', 'F_hand', 'F_model'});
new_rss_check
% Ⅰ整行加30时，第一行约为8290.92减6786，F约1.6895。回答调整后的问题仍看第二行。
% 每行的F和P都取组分最后进入时的结果，SSE指完整模型误差平方和。
scenario = ["原表"; "变式"];
first_SS = [ss_first; new_ss_first];
adjusted_SS = [ss_adjusted; new_ss_adjusted];
SSE = [rss_full; new_sse];
F_adjusted = [f_hand; new_last{4, 6}];
P_adjusted = [p_hand; new_last{4, 7}];
reject = P_adjusted < alpha;
variant = table(scenario, first_SS, adjusted_SS, SSE, F_adjusted, P_adjusted, reject);
variant

%% 7. 数据已经变了，为什么完整模型的误差平方和还能相同？
% 与问题4区别开。这里固定模型，比较改数前后每只的拟合值和残差。
new_fitted = new_fit_full.Fitted;
changed_errors = new_fit_full.Residuals;
new_residuals = changed_errors.Raw;
fit_change = new_fitted - fit_b;
err_change = new_residuals - err_b;
% 第1条原拟合值68.75，原残差11.25。读数和拟合值各加30，残差怎样变？
trace = table(line_id, y, fit_b, err_b, bonus, fit_change, err_change);
trace
% 预期fit_change逐行跟随bonus。容许1e-8以内的浮点舍入，再检查残差是否保持不变。
tol = 1e-8;
fit_diff = abs(fit_change - bonus);
err_diff = abs(err_change);
tracks_shift = all(fit_diff < tol);
same_residuals = all(err_diff < tol);
shift_check = table(tracks_shift, same_residuals);
shift_check
% 再试一次。只在副本里将selected改为只选Ⅰ的A，重跑问题6和7，原来两项判断还成立吗？
