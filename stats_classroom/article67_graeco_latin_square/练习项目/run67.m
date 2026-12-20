% 统计课堂67：希腊—拉丁方设计（UTF-8）
% 目标：用杜荣骞《生物统计学》第4版例13.2/13.3表13-19，练习叠加
% 两个拉丁方、完整原表核对、加性模型和误差自由度分解。
% 依赖：Statistics and Machine Learning Toolbox（fitlm、anovan、fcdf、crosstab）。
% 数据：graeco_latin.csv；原表按行列位置记录25个小区的产量。
% 运行：将Current Folder设为本目录，打开本文件，从问题0按顺序运行，或运行run67。
% 查看：每节末尾直接显示的对象是本节答案；不写缓存、不自动保存文件。

%% 问题0：怎样生成一张新的希腊—拉丁方？
% 用0至4给行列编号。固定随机种子，分别打乱行、列和两套符号的顺序。
rng(1407, "twister");
row_order = randperm(5) - 1;
col_order = randperm(5) - 1;
variety_order = randperm(5);
management_order = randperm(5);
% 每行共用一个行号，每列共用一个列号。mod对5取余，得到0至4这五个编号。
row_grid = repmat(row_order', 1, 5);
col_grid = repmat(col_order, 5, 1);
latin_variety = mod(row_grid + col_grid, 5);
% 行号加1时品种编号加1、管理人员编号加2；mod把编号绕回0至4。
latin_management = mod(2 * row_grid + col_grid, 5);
variety_symbols = ["A"; "B"; "C"; "D"; "E"];
management_symbols = ["a"; "b"; "c"; "d"; "e"];
% MATLAB下标从1开始，所以余数要先加1，再查随机置换后的标签。
variety_index = variety_order(latin_variety + 1);
management_index = management_order(latin_management + 1);
variety_plan = variety_symbols(variety_index);
management_plan = management_symbols(management_index);
new_plan = variety_plan + management_plan
plan_variety_factor = categorical(variety_plan(:), variety_symbols);
plan_management_factor = categorical(management_plan(:), management_symbols);
plan_pairs = crosstab(plan_variety_factor, plan_management_factor)
% 下面四个向量记录每一行/列有几个不同标签；5表示该行/列完整覆盖A至E或a至e。
plan_row_variety = zeros(5, 1);
plan_col_variety = zeros(1, 5);
plan_row_management = zeros(5, 1);
plan_col_management = zeros(1, 5);
for i = 1:5
    row_variety_values = variety_plan(i, :);
    row_management_values = management_plan(i, :);
    col_variety_values = variety_plan(:, i);
    col_management_values = management_plan(:, i);
    unique_row_variety = unique(row_variety_values);
    unique_row_management = unique(row_management_values);
    unique_col_variety = unique(col_variety_values);
    unique_col_management = unique(col_management_values);
    plan_row_variety(i) = numel(unique_row_variety);
    plan_row_management(i) = numel(unique_row_management);
    plan_col_variety(i) = numel(unique_col_variety);
    plan_col_management(i) = numel(unique_col_management);
end
plan_row_variety
plan_col_variety
plan_row_management
plan_col_management

%% 问题1：先看完整原表，正确叠法是否每个因素都均衡？
% readtable读取原始字段；sortrows按位置排序，保证倒序CSV也把(1,1)放在首行。
dat = readtable("graeco_latin.csv", "TextType", "string");
dat = sortrows(dat, {'row_id', 'col_id'});
dat
variety_symbols = ["A"; "B"; "C"; "D"; "E"];
management_symbols = ["a"; "b"; "c"; "d"; "e"];
% 分类顺序显式固定，后面的crosstab首行首列因此从A、a开始。
dat.row_id = categorical(dat.row_id, 1:5);
dat.col_id = categorical(dat.col_id, 1:5);
dat.variety = categorical(dat.variety, variety_symbols);
dat.management = categorical(dat.management, management_symbols);
n = height(dat);
missing_row = ismissing(dat.row_id);
missing_col = ismissing(dat.col_id);
missing_variety = ismissing(dat.variety);
missing_management = ismissing(dat.management);
missing_response = ismissing(dat.response);
missing_record = missing_row | missing_col | missing_variety | missing_management | missing_response;
complete_data = ~any(missing_record);
finite_response = isfinite(dat.response);
finite_data = all(finite_response);
valid = n == 25 && complete_data && finite_data;
if ~valid
    error("请核对25条完整记录、无缺失值且response为有限数值。");
end
% 位置表若有0或2，说明叠法缺失或不均衡；这里每个位置应恰好一次。
row_col_counts = crosstab(dat.row_id, dat.col_id)
row_variety = crosstab(dat.row_id, dat.variety)
col_variety = crosstab(dat.col_id, dat.variety)
row_management = crosstab(dat.row_id, dat.management)
col_management = crosstab(dat.col_id, dat.management)
variety_management = crosstab(dat.variety, dat.management)
% 冒号把一张表展开成一列。六张表的格子都为1才符合本题的均衡条件。
pair_counts = [row_col_counts(:); row_variety(:); col_variety(:); ...
               row_management(:); col_management(:); variety_management(:)];
balanced = all(pair_counts == 1);
if ~balanced
    error("请对照表1核对各小区的位置、品种和管理人员。");
end

%% 问题2：错误叠法为什么会混杂？
% 保留原表的品种安排，假设A总由a管理，B总由b管理，依此类推。
wrong_variety = dat.variety;
variety_code = double(wrong_variety);
wrong_management_labels = management_symbols(variety_code);
wrong_management = categorical(wrong_management_labels, management_symbols);
wrong_table = crosstab(wrong_variety, wrong_management)
% 行列各有一次并不能保证两因素独立；对角线配对说明管理人员已被品种完全绑定。

%% 问题3：怎样计算五个品种的均数和总均数？
y = dat.response;
grand_mean = mean(y);
variety_id = double(dat.variety);
management_id = double(dat.management);
% accumarray按分类编号分组；@mean让每组求均数，编号顺序由上面的类别顺序固定。
variety_means = accumarray(variety_id, y, [], @mean);
management_means = accumarray(management_id, y, [], @mean);
grand_mean
variety_means
management_means
% 教材原例中总均数为47.08，A和B两组的均数分别为54.2和46.4。

%% 问题4：四项加性模型的拟合值、残差和完整原生Ⅱ型方差分析
% 25格无法同时估计四项因素的完整交互，所以这里只放四个主效应。
fit = fitlm(dat, "response ~ row_id + col_id + variety + management");
fit
fitted_values = fit.Fitted;
residual_values = fit.Residuals.Raw;
% 取原表第一行，再加两列。第一个小区的实测值53，减去拟合值52.96，残差为0.04。
cell_check = dat(1, :);
cell_check.fitted = fitted_values(1);
cell_check.residual = residual_values(1);
cell_check
% anovan的第二个输出是方差分析表。linear只纳入主效应，sstype=2逐项调整其他三项。
% display设为off可关闭弹窗。表中读variety行的F和P值，Error行给出误差项。
[~, anova_type2] = anovan(y, {dat.row_id, dat.col_id, dat.variety, dat.management}, ...
    'model', 'linear', 'sstype', 2, 'varnames', {'row_id','col_id','variety','management'}, 'display', 'off');
anova_type2

%% 问题5：手算品种平方和、误差均方和F检验，并核对软件
% 下标1代表第一类；每个品种有5个观测，因此平方和要把5乘进偏差平方。
row_id = double(dat.row_id);
col_id = double(dat.col_id);
row_means = accumarray(row_id, y, [], @mean);
col_means = accumarray(col_id, y, [], @mean);
variety_means = accumarray(variety_id, y, [], @mean);
management_means = accumarray(management_id, y, [], @mean);
first_sum = row_means(1) + col_means(1) + variety_means(1) + management_means(1);
first_fitted_by_means = first_sum - 3 * grand_mean;
first_residual_by_means = y(1) - first_fitted_by_means;
first_fitted_by_means
first_residual_by_means
variety_deviations = variety_means - grand_mean;
variety_squares = variety_deviations.^2;
variety_weighted_squares = 5 * variety_squares;
variety_weighted_squares
ss_variety = sum(variety_weighted_squares);
ss_variety
% 误差平方和按残差定义逐格平方后求和；不把内置error函数当作变量名。
residual_squares = residual_values.^2;
sse = sum(residual_squares);
df_variety = numel(variety_means) - 1;
df_row = numel(row_means) - 1;
df_col = numel(col_means) - 1;
df_management = numel(management_means) - 1;
df_error = n - 1 - df_row - df_col - df_variety - df_management;
ms_variety = ss_variety / df_variety;
mse = sse / df_error;
f_variety = ms_variety / mse;
% fcdf(...,'upper')取右尾面积；reject由当前P值和alpha计算，不写死结论。
alpha = 0.05;
p_variety = fcdf(f_variety, df_variety, df_error, 'upper');
reject = p_variety < alpha;
hand_check = table(ss_variety, df_variety, ms_variety, f_variety, p_variety, ...
    sse, df_error, mse, alpha, reject, ...
    'VariableNames', {'SS','df','MS','F','P','SSE','error_df','MSE','alpha','reject'});
hand_check
% 原表中MSE为7.76，F约为11.0387，P约为0.002428。
% reject为真时，按所选水准拒绝五个品种总体平均产量相同的原假设。

%% 问题6：变式——把管理人员a负责的五个小区的产量各加10，品种的F值会变吗？
% 从原始dat复制；逻辑下标selected定位管理人员a的5个单元，不重录25格。
changed = dat;
selected = changed.management == "a";
changed.response(selected) = changed.response(selected) + 10;
changed_fit = fitlm(changed, "response ~ row_id + col_id + variety + management");
[~, changed_anova] = anovan(changed.response, {changed.row_id, changed.col_id, changed.variety, changed.management}, ...
    'model', 'linear', 'sstype', 2, 'varnames', {'row_id','col_id','variety','management'}, 'display', 'off');
changed_anova
% 第1行是表头，第4行是品种。花括号取出第2、6、7列的平方和、F值和P值。
changed_ss = changed_anova{4,2};
changed_sse = changed_fit.SSE;
changed_f = changed_anova{4,6};
changed_p = changed_anova{4,7};
changed_reject = changed_p < alpha;
changed_summary = table(changed_ss, changed_sse, changed_f, changed_p, alpha, changed_reject, ...
    'VariableNames', {'variety_SS','SSE','F','P','alpha','reject'});
changed_summary
% 管理人员a负责的5个小区各加10，每个品种的均数都增加2，品种的F值不变。

%% 问题7：把品种A的五个原始读数各加5，结果怎样变化？
% 仍从未经修改的dat复制；逻辑下标selected_a定位品种A的5个原始单元。
changed2 = dat;
selected_a = changed2.variety == "A";
changed2.response(selected_a) = changed2.response(selected_a) + 5;
changed2_fit = fitlm(changed2, "response ~ row_id + col_id + variety + management");
[~, changed2_anova] = anovan(changed2.response, {changed2.row_id, changed2.col_id, changed2.variety, changed2.management}, ...
    'model', 'linear', 'sstype', 2, 'varnames', {'row_id','col_id','variety','management'}, 'display', 'off');
changed2_anova
% 第1行是表头，第4行是品种。花括号取出第2、6、7列的平方和、F值和P值。
changed2_ss = changed2_anova{4,2};
changed2_sse = changed2_fit.SSE;
changed2_f = changed2_anova{4,6};
changed2_p = changed2_anova{4,7};
changed2_reject = changed2_p < alpha;
changed2_summary = table(changed2_ss, changed2_sse, changed2_f, changed2_p, alpha, changed2_reject, ...
    'VariableNames', {'variety_SS','SSE','F','P','alpha','reject'});
changed2_summary
% 只给品种A各加5，原例的品种平方和变成798.64，误差平方和仍为62.08。

%% 问题8：重复整个3阶希腊—拉丁方后，误差自由度从哪儿来？
% order_k是每个方的阶数；squares=[1;2]同时比较一个方和重复两个方。
% 每格一个观测，所以每个3阶方有order_k^2=9个观测。
order_k = 3;
squares = [1; 2];
N = squares * order_k^2;
total_df = N - 1;
between_df = squares - 1;
% 每个方换一组马。马匹和时期的效应在各方内分别估计，各乘方数。
horse_df = squares * (order_k - 1);
period_df = squares * (order_k - 1);
% repmat把共同的自由度复制到每一行，音乐和马厩各占2个自由度。
square_size = size(squares);
music_df = repmat(order_k - 1, square_size);
stall_df = repmat(order_k - 1, square_size);
error_df = total_df - between_df - horse_df - period_df - music_df - stall_df;
% 每行代表一种安排。把各项自由度相加，应当与total列一致。
square_df = table(squares, N, total_df, between_df, horse_df, period_df, music_df, stall_df, error_df, ...
    'VariableNames', {'squares','N','total','between','horse','period','music','stall','error'})
% error是误差自由度。单个方的误差平方和与误差自由度均为0，0÷0没有定义。两个方合并时剩4个误差自由度。
% 若改为3个独立方，误差自由度为8；不能把3轮当成论文中的3个独立方。
