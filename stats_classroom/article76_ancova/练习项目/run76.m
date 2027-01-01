% 统计课堂76　用协方差分析比较相同体重下的平均收缩压（UTF-8）
% Rosner 第8版表11.8，例11.43说明测压时称重。16名婴儿各一行。
% Current Folder 设为本文件夹，按问题1至5依次运行。仅依赖基础 MATLAB。
% 数值看命令窗口和工作区，图在图窗。行号从1开始。

%% 问题1　表1里两个人的差，和表2里两组的差一样吗？
d = readtable('infant_bp.csv');
d
% age 是测压日龄，weight 是测压时体重（oz），sbp 是收缩压（mmHg）。
age = d.age;
weight = d.weight;
sbp = d.sbp;
n = height(d);
% 按编号找人，两人都是120 oz。方向始终是4日龄减2日龄。
row2 = d.id == 2;
row11 = d.id == 11;
individual_difference = sbp(row2) - sbp(row11)
% 用逻辑下标选本组记录，四个位置分别留给2、3、4、5日龄。
groups = unique(age);
ng = length(groups);
group_n = zeros(ng, 1);
low = zeros(ng, 1);
high = zeros(ng, 1);
mean_x = zeros(ng, 1);
mean_y = zeros(ng, 1);
for i = 1:ng
    selected = age == groups(i);
    x = weight(selected);
    y = sbp(selected);
    group_n(i) = sum(selected);
    low(i) = min(x);
    high(i) = max(x);
    mean_x(i) = mean(x);
    mean_y(i) = mean(y);
end
group_summary = table(groups, group_n, low, high, mean_x, mean_y)
% 表2第3行是4日龄，第1行是2日龄。先比较体重，再比较收缩压。
weight_gap = mean_x(3) - mean_x(1)
raw_difference = mean_y(3) - mean_y(1)

%% 问题2　怎样利用四组资料估计共同斜率？
% 让每位婴儿和本组均数比。点乘和点幂按每人分别计算乘积与平方。
u = zeros(n, 1);
v = zeros(n, 1);
for i = 1:ng
    selected = age == groups(i);
    u(selected) = weight(selected) - mean_x(i);
    v(selected) = sbp(selected) - mean_y(i);
end
uv = u .* v;
uu = u .^ 2;
within_table = table(d.id, age, u, v, uv, uu)
% 看2号的8.75与6.25，再核对表3的组内合计。
uv_sum = zeros(ng, 1);
uu_sum = zeros(ng, 1);
for i = 1:ng
    selected = age == groups(i);
    group_uv = uv(selected);
    group_uu = uu(selected);
    uv_sum(i) = sum(group_uv);
    uu_sum(i) = sum(group_uu);
end
by_group = table(groups, uv_sum, uu_sum)
numerator = sum(uv)
denominator = sum(uu)
common_slope = numerator / denominator
% 走到120 oz的距离是move（oz），血压均值相应改变change（mmHg）。
move = 120 - mean_x;
change = common_slope * move;
adjusted = mean_y + change;
adjustment = table(groups, move, change, adjusted)
adjusted_difference = adjusted(3) - adjusted(1)

%% 问题3　回归方程中的哪个系数就是调整后的组间差？
% 第一列给截距，随后三列标出3、4、5日龄。2日龄的这三项全为0。
% 体重减120得到w。体重120 oz时，截距是2日龄的调整均值。
constant = ones(n, 1);
g3 = age == 3;
g4 = age == 4;
g5 = age == 5;
w = weight - 120;
design = [constant, g3, g4, g5, w];
% 反斜杠解最小二乘问题。取第3个系数，它正好是4日龄减2日龄。
coefficient = design \ sbp;
fitted = design * coefficient;
residual = sbp - fitted;
squared = residual .^ 2;
rss_common = sum(squared);
p_common = size(design, 2);
df_common = n - p_common;
mse = rss_common / df_common;
% 估计各系数方差。单位矩阵作右侧，求设计矩阵交叉乘积的逆。
cross_product = design' * design;
unit_matrix = eye(p_common);
inverse_product = cross_product \ unit_matrix;
covariance = mse * inverse_product;
variances = diag(covariance);
standard_error = sqrt(variances);
% 双侧95%区间在两尾各留0.025，临界值用自由度11的t分布。
% 基础MATLAB用不完全Beta函数的下尾反解 x = df/(df + t临界值的平方)。
alpha = 0.05;
beta_x = betaincinv(alpha, df_common / 2, 0.5);
t_square = df_common * (1 / beta_x - 1);
t_critical = sqrt(t_square);
margin = t_critical * standard_error;
lower = coefficient - margin;
upper = coefficient + margin;
term = ["Intercept"; "g3"; "g4"; "g5"; "w"];
coefficient_table = table(term, coefficient, standard_error, lower, upper)
% 对照图2中 g4 行的区间。斜率w的单位是mmHg/oz。
g4_ci = [lower(3), upper(3)]
model_means = coefficient(1) + [0; coefficient(2:4)];
model_means
% 图1只画两组，这里画出全部组的实测点及本组范围内的直线。
colors = [0 .46 .45; .25 .41 .65; .69 .29 .09; .50 .28 .57];
figure
hold on
for i = 1:ng
    selected = age == groups(i);
    x = weight(selected);
    y = sbp(selected);
    endpoints = [low(i), high(i)];
    line_y = model_means(i) + common_slope * (endpoints - 120);
    color = colors(i, :);
    day_label = "Day " + groups(i);
    plot(x, y, 'o', 'Color', color, 'MarkerFaceColor', color, 'HandleVisibility', 'off')
    plot(endpoints, line_y, 'Color', color, 'LineWidth', 1.8, 'DisplayName', day_label)
end
xline(120, '--', 'HandleVisibility', 'off')
xlabel('Weight at measurement (oz)')
ylabel('SBP (mmHg)')
legend('Location', 'southeast', 'NumColumns', 2)
hold off

%% 问题4　图3和图4为什么给出不同的P值？
% 加三列交互项，允许每组斜率不同。与问题3的平行线模型相比多用3个参数。
w3 = g3 .* w;
w4 = g4 .* w;
w5 = g5 .* w;
full_design = [design, w3, w4, w5];
full_coefficient = full_design \ sbp;
full_fitted = full_design * full_coefficient;
full_residual = sbp - full_fitted;
full_squared = full_residual .^ 2;
rss_separate = sum(full_squared);
p_full = size(full_design, 2);
df_full = n - p_full;
added_slopes = p_full - p_common;
% 用新增的每个参数平均减少的RSS除以较大模型的残差均方。
slope_gain = (rss_common - rss_separate) / added_slopes;
full_mse = rss_separate / df_full;
interaction_F = slope_gain / full_mse;
% 若F自由度为a、b，则用 x=b/(b+aF) 和betainc(x,b/2,a/2)求F的右尾概率。
slope_x = df_full / (df_full + added_slopes * interaction_F);
interaction_p = betainc(slope_x, df_full / 2, added_slopes / 2);
interaction_test = table(rss_common, rss_separate, added_slopes, df_full, interaction_F, interaction_p)
% 图3的P约0.188，不足以证明斜率相同。5日龄组只有两人。
% 图4从一条直线到四条平行线。新增的是组别列，较大模型的残差自由度现在为11。
small_design = [constant, w];
small_coefficient = small_design \ sbp;
small_fitted = small_design * small_coefficient;
small_residual = sbp - small_fitted;
small_squared = small_residual .^ 2;
rss_size = sum(small_squared);
p_small = size(small_design, 2);
added_groups = p_common - p_small;
group_gain = (rss_size - rss_common) / added_groups;
overall_F = group_gain / mse;
group_x = df_common / (df_common + added_groups * overall_F);
overall_p = betainc(group_x, df_common / 2, added_groups / 2);
overall_test = table(rss_size, rss_common, added_groups, df_common, overall_F, overall_p)
% overall_p 检验四组均值是否全相等。指定的两组之差读问题3的 g4。

%% 问题5　把比较体重移到125 oz，哪些差值会变？
% 先按原样运行，再只把下一行的125改成122，重跑本节。
reference_points = [120; 125];
n_points = length(reference_points);
parallel_gap = zeros(n_points, 1);
separate_gap = zeros(n_points, 1);
for i = 1:n_points
    % 第一行2日龄，第二行4日龄。两行共用一个体重。
    new_w = reference_points(i) - 120;
    pair = [1, 0, 0, 0, new_w; 1, 0, 1, 0, new_w];
    parallel_y = pair * coefficient;
    % 交互列顺序为w3、w4、w5，只有第2行的w4可能不为0。
    extra = [0, 0, 0; 0, new_w, 0];
    full_pair = [pair, extra];
    separate_y = full_pair * full_coefficient;
    parallel_gap(i) = parallel_y(2) - parallel_y(1);
    separate_gap(i) = separate_y(2) - separate_y(1);
end
% 同一列上下比较，哪一列的差值会随体重改变？两个差值列均以mmHg计。
comparison = table(reference_points, parallel_gap, separate_gap)
