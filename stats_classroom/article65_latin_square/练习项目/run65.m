% 统计课堂 65　拉丁方设计，为什么每头牛都吃遍5种饲料还不够？（UTF-8）
% 李春喜等《生物统计学》第6版例10-5，表10-12。每行是一头牛某月的产奶量（kg）。
% 目标是先检查安排，再比较控制牛号、月份后5种饲料的平均月产奶量。
% 在MATLAB将当前文件夹设为本目录，按顺序运行各节。结果在工作区，不改原文件。
% crosstab、fcdf、anovan、multcompare需要Statistics and Machine Learning Toolbox。

%% 0. 试验前怎样排一张5×5拉丁方？
format short g
feeds = ["A"; "B"; "C"; "D"; "E"];
k = numel(feeds);
% 每行向左轮换一格。mod取余数，加1后得到MATLAB的下标1到5。
order = 0:k-1;
base = mod(order' + order, k) + 1;
% 固定种子，分别打乱行、列和饲料标签。各软件随机数算法不同，表不必完全一样。
rng(1405, "twister");
row_order = randperm(k);
column_order = randperm(k);
feed_order = randperm(k);
% 第一个下标给出行顺序，第二个给出列顺序。labels把乱序后的编号替换为字母。
shuffled = base(row_order, column_order);
labels = feeds(feed_order);
plan = labels(shuffled);
plan
% 每行和每列都要找得到A到E。这张表用于新试验，教材数据按实际记录分析。

%% 1. 教材中每头牛和每个月都用齐了5种饲料吗？
x = readtable("latin_milk.csv", "TextType", "string");
% 1:5选前5行，冒号保留全部列。首行是1号牛第1个月吃E，milk_kg的单位是kg。
preview = x(1:5, :);
preview
% 数字表示牛号、月份，不假定效应随编号线性变化。指定字母顺序方便后面取均数。
x.cow = categorical(x.cow);
x.month = categorical(x.month);
x.feed = categorical(x.feed, feeds);
% crosstab数每个组合有几个记录。先查牛与月份，再查两张平衡表，均应全为1。
cell_check = crosstab(x.cow, x.month);
row_check = crosstab(x.cow, x.feed);
column_check = crosstab(x.month, x.feed);
cell_check
row_check
column_check
% 若有空值、漏记或重复记录，先回到表2核对，不能照搬平衡设计的计算。
% any检查是否有空格，all检查计数是否都等于1。参数all指定检查整张表。
blank = ismissing(x);
has_missing = any(blank, 'all');
cells_ok = all(cell_check == 1, 'all');
cows_ok = all(row_check == 1, 'all');
months_ok = all(column_check == 1, 'all');
n = height(x);
if n ~= 25 || has_missing || ~cells_ok || ~cows_ok || ~months_ok
    error("请按表2核对25条记录、缺失值和三个计数表。")
end

%% 2. 假如第1月多产50 kg，两种安排各分到多少？
% 按牛号和月份从题目给定安排取标签；另一种安排按原表分组。
% double取出分类编号，A至E依次为1至5。两个编号向量都与原始数据逐行对应。
month_id = double(x.month);
feed_id = double(x.feed);
bonus = 50 * (month_id == 1);
% block_plan是图1左边的假设安排，按牛号和月份取标签。
block_plan = ["A" "B" "D" "C" "E";
              "A" "C" "B" "E" "D";
              "C" "B" "A" "D" "E";
              "B" "A" "E" "C" "D";
              "A" "C" "E" "D" "B"];
cow_id = double(x.cow);
% sub2ind把每条记录的牛号和月份换成矩阵中对应的单个位置编号。
plan_size = size(block_plan);
cell_index = sub2ind(plan_size, cow_id, month_id);
block_labels = block_plan(cell_index);
block_categories = categorical(block_labels, feeds);
block_id = double(block_categories);
% splitapply将增量按编号分组，再对每组求平均。原始的月产奶量不变。
block_gain = splitapply(@mean, bonus, block_id);
latin_gain = splitapply(@mean, bonus, feed_id);
gain = table(feeds, block_gain, latin_gain);
gain
% 各列分别用A行减D行。左侧区组安排和右侧拉丁方中的差值各是多少kg？
gap_block = block_gain(feeds == "A") - block_gain(feeds == "D");
gap_latin = latin_gain(feeds == "A") - latin_gain(feeds == "D");
gain_gap = table(gap_block, gap_latin);
gain_gap

%% 3. 每种饲料的均数是多少？D比A和C各高多少？
y = x.milk_kg;
grand = mean(y);
cow_means = splitapply(@mean, y, cow_id);
month_means = splitapply(@mean, y, month_id);
means = splitapply(@mean, y, feed_id);
feed_table = table(feeds, means);
grand
cow_means
month_means
feed_table
% 按标签取出均数。两次都让D在前，差值的单位是kg。
da = means(feeds == "D") - means(feeds == "A");
dc = means(feeds == "D") - means(feeds == "C");
gaps = table(da, dc);
gaps

%% 4. 如何手算三项平方和、误差均方与F？
% 各均数都代表k个记录，所以每个因素的离差平方和都乘k。.^2表示分别平方。
ss_cow = k * sum((cow_means - grand).^2);
ss_month = k * sum((month_means - grand).^2);
ss_feed = k * sum((means - grand).^2);
ss_total = sum((y - grand).^2);
% 完整拉丁方中三项正交。扣除三项后剩下模型的误差平方和。
ss_error = ss_total - ss_cow - ss_month - ss_feed;
df_each = k - 1;
df_total = n - 1;
df_error = df_total - 3 * df_each;
% 每格一条记录。将总自由度k²−1减去三个k−1，因式分解后再核对一次。
df_formula = (k - 1) * (k - 2);
df_check = table(df_error, df_formula);
df_check
source = ["cow"; "month"; "feed"; "error"];
ss = [ss_cow; ss_month; ss_feed; ss_error];
df = [df_each; df_each; df_each; df_error];
ms = ss ./ df;
manual = table(source, ss, df, ms);
manual
% 饲料均方除以误差均方，upper给出分子、分母自由度为4和12的F分布右尾概率。
mse = ss_error / df_error;
feed_ms = ss_feed / df_each;
f_hand = feed_ms / mse;
p_hand = fcdf(f_hand, df_each, df_error, 'upper');
hand = table(f_hand, p_hand);
hand

%% 5.1 anovan用原始记录拟合，饲料的F和P与手算一致吗？（图4）
% linear只放三个主效应。假定交互及上期残留可忽略，误差独立、正态、等方差。
% sstype为1时，按奶牛、月份、饲料的次序分解平方和。
groups = {x.cow, x.month, x.feed};
terms = {'cow', 'month', 'feed'};
[p_model, full, model_info] = anovan(y, groups, ...
    'model', 'linear', 'sstype', 1, 'varnames', terms, 'display', 'off');
full
% full的首行是表头，饲料在第4行。第6和第7列依次为F、P。用未舍入的P作判断。
f_feed = full{4, 6};
p_feed = full{4, 7};
method = ["手算"; "模型"];
F = [f_hand; f_feed];
P = [p_hand; p_feed];
comparison = table(method, F, P);
comparison
% alpha是事先选定的检验水准。true表示有差异，还不知道具体哪一对不同。
alpha = 0.05;
reject_equal = p_feed < alpha;
reject_equal

%% 5.2 加入月份后，误差均方一定会减小吗？
% 另拟合省略月份的模型。保留完整模型的model_info供问题6使用。
groups_no_month = {x.cow, x.feed};
terms_no_month = {'cow', 'feed'};
[~, no_month] = anovan(y, groups_no_month, 'model', 'linear', ...
    'sstype', 1, 'varnames', terms_no_month, 'display', 'off');
no_month
% 两张表均有表头。省略月份后，feed从第4行移到第3行，Error从第5行移到第4行。
% 第2列是平方和，第3列是自由度，第5列是均方。花括号取出单元格里的数值。
model = ["不含月份"; "含月份"];
SSE = [no_month{4, 2}; full{5, 2}];
error_df = [no_month{4, 3}; full{5, 3}];
MSE = SSE ./ error_df;
MS_feed = [no_month{3, 5}; full{4, 5}];
month_compare = table(model, SSE, error_df, MSE, MS_feed);
month_compare
% 第一行是基准，第二行保留月份。看饲料均方是否不变，再比较两项降幅。
% 原表中误差平方和约少22.6%，自由度少25%，误差均方由593.50升到约612.67 kg²。
ss_drop = 100 * (SSE(1) - SSE(2)) / SSE(1);
df_drop = 100 * (error_df(1) - error_df(2)) / error_df(1);
drop_pct = table(ss_drop, df_drop);
drop_pct
mse_decreased = MSE(2) < MSE(1);
mse_decreased
% true才表示误差均方下降。正式分析按原设计保留牛号和月份。

%% 6. 同时比较10对饲料，D与A、C的区间各是多少？（图5）
% Dimension=3指上面的第3个因素feed。等样本量时Tukey-Kramer就是Tukey法。
% 沿用模型的误差均方和自由度。raw每行依次是两组编号、下限、差值、上限和调整后P。
[raw, model_means, ~, group_labels] = multcompare(model_info, ...
    'Dimension', 3, 'CType', 'tukey-kramer', 'Alpha', alpha, 'Display', 'off');
group_labels
% MATLAB给出A减D等，图5按D减A报告。差值取负，两个端点取负后还要交换位置。
first = feeds(raw(:, 2));
second = feeds(raw(:, 1));
pair = first + "-" + second;
estimate = -raw(:, 4);
lwr = -raw(:, 5);
upr = -raw(:, 3);
adjusted = raw(:, 6);
all10 = table(pair, estimate, lwr, upr, adjusted);
all10
% 各组记录数相等，所有区间的半宽相同。先计算10对，再取图5两行。
half_width = (upr(1) - lwr(1)) / 2;
half_width
% |表示符合任一条件。逻辑下标sel挑出相应的行，冒号保留所有列。
sel = pair == "D-A" | pair == "D-C";
shown = all10(sel, :);
shown
covers_zero = shown.lwr <= 0 & shown.upr >= 0;
reject_pair = shown.adjusted < alpha;
decision = table(shown.pair, covers_zero, reject_pair, 'VariableNames', {'pair','covers_zero','reject_pair'});
decision
% covers_zero为true表示区间含0，差异证据不足。reject_pair为true才拒绝该对均数相等。
% 在两个文件夹副本里分别修改2号牛、D的5行，再从问题1往后运行。
% 比较gaps、manual、comparison、shown和decision，看哪一次改变了饲料差异。
