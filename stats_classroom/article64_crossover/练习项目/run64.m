% 统计课堂 64　交叉设计中，为什么一半先用A，另一半先用B？（UTF-8）
% 颜艳、王彤《医学统计学》第5版例4-6，表4-14，原表未标读数单位。
% 当前文件夹设为本目录。第0节演示设计，第1到9节分析原表，也可整份运行，结果见工作区。
% tinv、tcdf 和 anovan 需 Statistics and Machine Learning Toolbox。脚本不写文件。
% 先用每份的A−B作检验，再用20个读数拟合模型，核对两种方法的F和P。

%% 0. 试验前怎样把10份血浆随机分配到AB和BA两种顺序？
% 给10份血浆预先编号，准备5个AB和5个BA标签。固定种子64便于复算。
% 仅用于一次新试验。分析教材数据时，按CSV中实际记录的顺序计算。
rng(64, "twister");
sample_id = (1:10)';
five_ab = repmat("AB", 5, 1);
five_ba = repmat("BA", 5, 1);
labels = [five_ab; five_ba];
% randperm将1到10打乱，每张签只会被抽中一次。
draw = randperm(10)';
labels = labels(draw);
% AB先测A后测B，BA先测B后测A；第二期正好互换。
first_liquid = repmat("A", 10, 1);
first_liquid(labels == "BA") = "B";
second_liquid = repmat("B", 10, 1);
second_liquid(labels == "BA") = "A";
allocation = table(sample_id, labels, ...
    first_liquid, second_liquid, ...
    'VariableNames', {'pre_number', 'sequence', 'period1', 'period2'});
allocation

%% 1. 2号的A读数在哪一期？
x = readtable("crossover.csv");
% 1:2取前两行，冒号保留所有列。按sequence找出各期用的液体。
preview = x(1:2, :);
preview

%% 2. 怎样把两种测定顺序都换成A减B？
% strcmp 判断哪几行按AB顺序测定。~ab 恰好选中反过来测的5行。
ab = strcmp(x.sequence, "AB");
d = x.period1 - x.period2;
d(~ab) = -d(~ab);
% 原表的前两个差值分别为−10、−5，然后按顺序组算平均差。
d_ab = d(ab);
d_ba = d(~ab);
m_ab = mean(d_ab);
m_ba = mean(d_ba);
% 先AB后BA。原表分别是−16.2和3.6。
by_seq = [m_ab, m_ba];
by_seq

%% 3. 怎样把两种效应分开？
% 先用A时，A减B会减去共同的阶段变化。后用A时恰好加上这一变化。
% 两组平均差相加可消去阶段差，BA减AB可消去液体差，各自再除以2。
liquid_diff = (m_ab + m_ba) / 2;
period_diff = (m_ba - m_ab) / 2;
estimate = [liquid_diff; period_diff];
estimate

%% 4. 标准误应根据哪一部分波动来算？
% 每个差值先减去本顺序组的均数。.^2 将每个偏差分别平方。
sq_ab = (d_ab - m_ab).^2;
sq_ba = (d_ba - m_ba).^2;
ss_ab = sum(sq_ab);
ss_ba = sum(sq_ba);
ss = [ss_ab, ss_ba];
ss
within_ss = ss_ab + ss_ba;
% 10个独立差值估计两个组均数，误差自由度是8。
N = height(x);
df_error = N - 2;
s2 = within_ss / df_error;
% numel数出各组实际参加计算的差值个数。
n_ab = numel(d_ab);
n_ba = numel(d_ba);
% 两个独立组均数的方差相加。和与差各除以2，方差都除以4。
var_est = s2 * (1 / n_ab + 1 / n_ba) / 4;
se = sqrt(var_est);
se

% 仍有10份。保持方差不变，比较5加5与8加2的精度，不改动原表。
var82 = s2 * (1 / 8 + 1 / 2) / 4;
se82 = sqrt(var82);
% 第一列是原表5与5，第二列是8与2。比较哪个标准误更小。
allocation_se = [se, se82];
allocation_se

%% 5. 哪项差异有统计学意义，区间说明什么？
% 各人差值相互独立，组内近似正态且两组方差相同。分别检验总体差为0。
t_value = estimate / se;
distance = abs(t_value);
% tcdf 给左尾概率。负的绝对值取左端，乘2得到双侧P值。
one_tail = tcdf(-distance, df_error);
p = 2 * one_tail;
F_value = t_value.^2;
% tinv 输入左侧累计概率。两端各留0.025，所以取0.975。
alpha = 0.05;
confidence = 1 - alpha;
left_prob = 1 - alpha / 2;
critical = tinv(left_prob, df_error);
lower = estimate - critical * se;
upper = estimate + critical * se;
% 第一行A减B，第二行第2期减第1期。看哪一行区间跨0，再对照P。
names = ["A_B"; "P2_P1"];
tests = table(estimate, lower, upper, t_value, F_value, p, 'RowNames', names);
tests

%% 6. 置信区间和双侧P值给出的判断一致吗？
% 用未舍入值。positive记录估计值是否大于0。&要求两个条件同时成立。
% covers_zero为真表示下限至上限包含0。reject为真表示P小于检验水准。
% 原表中A_B不显著，不能据此断定两种液体等效。改数据后以新结果为准。
positive = estimate > 0;
covers_zero = (lower <= 0) & (upper >= 0);
reject = p < alpha;
% 表中有两行，当前的置信水平也要写两次。ones(2,1)生成两行一列的1。
two_rows = ones(2, 1);
levels = confidence * two_rows;
decision = table(estimate, positive, levels, covers_zero, p, reject, ...
    'RowNames', names);
decision

%% 7. 怎样让20个读数各占一行，又能保留液体标签和配对关系？
% repelem把每个编号连写两次。repmat把第1期、第2期作为整体重复N次。
id = repelem(x.id, 2);
period = repmat([1; 2], N, 1);
% 两列先按AB填写，BA的行再反过来。使用原来分配的顺序。
first = repmat("A", N, 1);
second = repmat("B", N, 1);
first(~ab) = "B";
second(~ab) = "A";
% 每行是一人。转置后每列是一人，(:)按列取出，保证1号两次连在一起。
pair = [first, second];
pair_columns = pair.';
liquid = pair_columns(:);
obs = [x.period1, x.period2];
obs_columns = obs.';
value = obs_columns(:);
long = table(id, period, liquid, value);
% 对照图5。2号第1期用B，第2期用A。
long_preview = long(1:4, :);
long_preview

%% 8. 怎样用20个读数重建图6中的方差分析表？
% anovan默认把各分组变量当分类标签。id保留配对，period表示阶段。
% cellstr把液体名称转为字符向量的元胞数组，供anovan识别分组。
liquid_labels = cellstr(liquid);
groups = {id, period, liquid_labels};
terms = {'id', 'period', 'liquid'};
% linear只拟合三个主项。sstype为1，按给定顺序计算平方和，与R相同。
% 两种顺序各5份，控制id后，阶段与液体的比较彼此平衡。
% display设为off关闭弹窗。第一个返回值是各项P，第二个是完整方差分析表。
[p_model, full] = anovan(value, groups, 'model', 'linear', ...
    'sstype', 1, 'varnames', terms, 'display', 'off');
full
% 第一行为标题，接下来是id、阶段、液体、误差、总计。
% 第1、3、5、6、7列依次为来源、自由度、均方、F和右尾P。
% 选出与图6对应的三行，原表误差自由度为8，均方为49.375。
anova_view = full([1, 3, 4, 5], [1, 3, 5, 6, 7]);
anova_view

%% 9. 原始读数的F和P，是否等于差值法的结果？
% 用第1列的名称找到液体和阶段行。先取liquid，再取period，对齐tests。
source_names = full(:, 1);
liquid_row = strcmp(source_names, 'liquid');
period_row = strcmp(source_names, 'period');
% 花括号取出元胞里的数值。第6列为F，第7列为P。
from_table = [full{liquid_row, 6}; full{period_row, 6}];
p_from_table = [full{liquid_row, 7}; full{period_row, 7}];
comparison = table(F_value, from_table, p, p_from_table, 'RowNames', names);
% 横着看每行，前两列比较F，后两列比较P，分别应相等（容许浮点舍入误差）。
comparison
