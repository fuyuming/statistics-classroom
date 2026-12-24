%% 统计课堂70：Pearson相关与偏相关（UTF-8）
% 数据来自 Rosner 第8版表11.8。先把工作目录设到“练习项目”，软件依赖见 README.md。
% 16名婴儿；weight为出生体重oz，sbp为收缩压mmHg，age为测压日龄天。
% 请将本目录设为Current Folder，从问题1按顺序运行；脚本不改写原始CSV。

%% 问题1：先看完整原表
% 按表1顺序读取全部16行。x、y、z依次是出生体重、收缩压、测压日龄。编号只用于找人。
data = readtable('infant_bp.csv');
raw_table = data;
raw_table
n = height(data);
column_names = data.Properties.VariableNames;
n
column_names
x = data.weight;
y = data.sbp;
z = data.age;

%% 问题2：原始体重—收缩压散点，标出1号和10号
% 对应图1。红色标记为1号和10号。虚线表示两列均数，先观察两人分别在哪个象限。
figure
scatter(x, y, 36, 'k', 'filled')
hold on
chosen = ismember(data.id, [1 10]);
chosen_ids = data.id(chosen);
labels = string(chosen_ids);
mx = mean(x);
my = mean(y);
xline(mx, '--')
yline(my, '--')
scatter(x(chosen), y(chosen), 50, [0.70 0.13 0.13], 'filled')
text(x(chosen), y(chosen), labels, 'VerticalAlignment', 'bottom')
xlabel('出生体重（oz）')
ylabel('收缩压（mmHg）')
title('出生体重与收缩压')
hold off

%% 问题3：用离差手算 Pearson r，并用原生函数检验零相关
% 对应表2及式（1b）、（1c）。每个人的离差相乘后求和得到 Sxy。Sxx、Syy 则分别将一列离差平方后求和。
x_mean = mean(x);
y_mean = mean(y);
x_deviation = x - x_mean;
y_deviation = y - y_mean;
% .^ 和 .* 分别按行求平方和相乘，始终对应同一名婴儿。
x_deviation_square = x_deviation .^ 2;
y_deviation_square = y_deviation .^ 2;
deviation_product = x_deviation .* y_deviation;
xy_deviation_table = table(data.id, x_deviation, y_deviation, x_deviation_square, ...
    y_deviation_square, deviation_product, ...
    'VariableNames', {'id','dx','dy','dx_squared','dy_squared','dx_dy'})
x_total = sum(x);
y_total = sum(y);
dx_total = sum(x_deviation);
dy_total = sum(y_deviation);
xy_totals = table(x_total, y_total, x_mean, y_mean, dx_total, dy_total)
Sxx = sum(x_deviation_square);
Syy = sum(y_deviation_square);
Sxy = sum(deviation_product);
Sxx
Syy
Sxy
pearson_r_manual = Sxy / sqrt(Sxx * Syy);
pearson_r = pearson_r_manual;
pearson_df = n - 2;
pearson_t_manual = pearson_r * sqrt(pearson_df / (1 - pearson_r^2));
pearson_t_abs = abs(pearson_t_manual);
% upper 表示右尾概率，双侧检验将两侧相加。
pearson_right_tail = tcdf(pearson_t_abs, pearson_df, 'upper');
pearson_p_manual = 2 * pearson_right_tail;
pearson_manual = table(pearson_r, pearson_t_manual, pearson_df, pearson_p_manual, ...
    'VariableNames', {'r','t','df','p'})
[pearson_r_native, pearson_p_native] = corr(x, y, 'Type', 'Pearson');
pearson_native = table(pearson_r_native, pearson_p_native)
pearson_fisher_z = atanh(pearson_r);
pearson_fisher_se = 1 / sqrt(n - 3);
% 95% 双侧区间每尾留 2.5%。在 Fisher z 尺度上算上下限，再变回 r。
pearson_fisher_critical = norminv(0.975);
z_limits = pearson_fisher_z + [-1 1] * pearson_fisher_critical * pearson_fisher_se;
pearson_fisher_interval = tanh(z_limits)

%% 问题4：分别用日龄拟合体重和收缩压，查看残差
% 对应式（2）、图2和表4。两条直线都含截距。系数第一个是截距，第二个是日龄斜率。原始值减拟合值得到残差。
weight_age_fit = fitlm(z, x);
sbp_age_fit = fitlm(z, y);
weight_age_coefficients = weight_age_fit.Coefficients
sbp_age_coefficients = sbp_age_fit.Coefficients
z_mean = mean(z);
z_deviation = z - z_mean;
z_deviation_square = z_deviation .^ 2;
z_dx_product = z_deviation .* x_deviation;
z_dy_product = z_deviation .* y_deviation;
z_deviation_table = table(data.id, z_deviation, z_deviation_square, ...
    z_dx_product, z_dy_product, ...
    'VariableNames', {'id','dz','dz_squared','dz_dx','dz_dy'})
z_total = sum(z);
dz_total = sum(z_deviation);
Szz = sum(z_deviation_square);
Szx = sum(z_dx_product);
Szy = sum(z_dy_product);
z_totals = table(z_total, z_mean, dz_total, Szz, Szx, Szy)
% 两条直线的横轴都是日龄，分母共用 Szz。
weight_age_slope_manual = Szx / Szz;
weight_age_intercept_manual = x_mean - weight_age_slope_manual * z_mean;
sbp_age_slope_manual = Szy / Szz;
sbp_age_intercept_manual = y_mean - sbp_age_slope_manual * z_mean;
age_line_manual = table({'weight'; 'sbp'}, ...
    [weight_age_intercept_manual; sbp_age_intercept_manual], ...
    [weight_age_slope_manual; sbp_age_slope_manual], ...
    [weight_age_coefficients.Estimate(1); sbp_age_coefficients.Estimate(1)], ...
    [weight_age_coefficients.Estimate(2); sbp_age_coefficients.Estimate(2)], ...
    'VariableNames', {'response','intercept_manual','slope_manual','intercept_fit','slope_fit'})
weight_fitted = weight_age_fit.Fitted;
sbp_fitted = sbp_age_fit.Fitted;
weight_residual = weight_age_fit.Residuals.Raw;
sbp_residual = sbp_age_fit.Residuals.Raw;
residual_table = table(data.id, z, x, y, weight_residual, sbp_residual, ...
    'VariableNames', {'id','age','weight','sbp','weight_residual','sbp_residual'})
residual_check = residual_table(chosen, :)
% 表3中的3天拟合值来自全部16人的回归直线。另算日龄为3天的7人均数，比较两种估计。
age3_rows = data.age == 3;
age3_weight = x(age3_rows);
age3_sbp = y(age3_rows);
age3_weight_mean = mean(age3_weight);
age3_sbp_mean = mean(age3_sbp);
age3_raw_means = table(age3_weight_mean, age3_sbp_mean, ...
    'VariableNames', {'weight_mean','sbp_mean'})
person1 = data.id == 1;
age3_person1_fitted = table(weight_fitted(person1), sbp_fitted(person1), ...
    'VariableNames', {'weight_fitted','sbp_fitted'})
%% 问题5：残差散点图
% 对应图3。虚线交点为两个零。1号在右上，10号在左上。所有16人都参与计算。
figure
scatter(weight_residual, sbp_residual, 36, 'k', 'filled')
hold on
xline(0, '--')
yline(0, '--')
scatter(weight_residual(chosen), sbp_residual(chosen), 50, [0.70 0.13 0.13], 'filled')
text(weight_residual(chosen), sbp_residual(chosen), labels, 'VerticalAlignment', 'bottom')
hold off
xlabel('控制日龄后的体重残差（oz）')
ylabel('控制日龄后的收缩压残差（mmHg）')
title('控制日龄后的残差散点')

%% 问题6：用两列残差计算偏相关，不直接把普通相关的P当作偏相关P
% 对应式（3）和式（4c）。把同一个人的两个残差相乘，再对16人求和。控制一个变量，自由度为 n−3。
% 表5每一行对应同一名婴儿。两列残差各自平方，再把同一人的两项残差相乘。
ex = weight_residual;
ey = sbp_residual;
ex2 = ex.^2;
ey2 = ey.^2;
ex_ey = ex .* ey;
ex_total = sum(ex);
ey_total = sum(ey);
residual_cross_product = sum(ex_ey);
weight_residual_square_sum = sum(ex2);
sbp_residual_square_sum = sum(ey2);
residual_square_product = weight_residual_square_sum * sbp_residual_square_sum;
residual_product_table = table(data.id, ex, ey, ex2, ey2, ex_ey, ...
    'VariableNames', {'id','ex','ey','ex2','ey2','ex_ey'});
residual_product_totals = table(ex_total, ey_total, ...
    weight_residual_square_sum, sbp_residual_square_sum, residual_cross_product, ...
    'VariableNames', {'ex_total','ey_total','ex2_total','ey2_total','ex_ey_total'});
residual_product_table
residual_product_totals
partial_r_manual = residual_cross_product / sqrt(residual_square_product);
partial_r = partial_r_manual;
residual_cross_product
weight_residual_square_sum
sbp_residual_square_sum
partial_df = n - 3;
partial_t_manual = partial_r * sqrt(partial_df / (1 - partial_r^2));
partial_t_abs = abs(partial_t_manual);
partial_right_tail = tcdf(partial_t_abs, partial_df, 'upper');
partial_p_manual = 2 * partial_right_tail;
partial_manual = table(partial_r, partial_t_manual, partial_df, partial_p_manual, ...
    'VariableNames', {'r','t','df','p'})

%% 问题7：从回归结果核对相关检验，比较加入体重前后的残差平方和
% 另一种核对方法。用体重与血压、体重与日龄、血压与日龄这三个相关系数也能算出相同的偏相关。
r_xy = pearson_r_native;
r_xz = corr(x, z);
r_yz = corr(y, z);
partial_numerator = r_xy - r_xz * r_yz;
partial_denominator = sqrt((1 - r_xz^2) * (1 - r_yz^2));
partial_formula_check = partial_numerator / partial_denominator

% fitlm 的系数表依次为截距、体重和日龄。第二行可与问题6核对。
% partialcorr 的第三个输入是要控制的日龄。
partial_test = fitlm([x z], y);
partial_test.Coefficients
[partial_r_native, partial_p_native] = partialcorr(x, y, z);
partialcorr_native = table(partial_r_native, partial_p_native)
partial_t_from_lm = partial_test.Coefficients.tStat(2);
partial_p_from_lm = partial_test.Coefficients.pValue(2);
partial_lm_check = table(partial_t_manual - partial_t_from_lm, ...
    partial_p_manual - partial_p_from_lm, ...
    'VariableNames', {'t_difference','p_difference'})

% 表6与式（4c）。先看加入体重前的平方和，再减去加入体重后的平方和。
ordinary_test = fitlm(x, y);
ordinary_residual = ordinary_test.Residuals.Raw;
% 普通相关以全体收缩压均数为基准，加入体重后估计截距和体重系数。
ordinary_q_before = Syy;
ordinary_q_after = sum(ordinary_residual.^2);
ordinary_ss_gain = ordinary_q_before - ordinary_q_after;
ordinary_df = n - 2;
ordinary_mse = ordinary_q_after / ordinary_df;
% 表6普通相关。用表2的离差计算体重斜率和估计标准误。
ordinary_slope = Sxy / Sxx;
ordinary_slope_variance = ordinary_mse / Sxx;
ordinary_se = sqrt(ordinary_slope_variance);
% t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
ordinary_t = ordinary_slope / ordinary_se;
ordinary_F = ordinary_ss_gain / ordinary_mse;
ordinary_t_abs = abs(ordinary_t);
ordinary_right_tail = tcdf(ordinary_t_abs, ordinary_df, 'upper');
ordinary_p = 2 * ordinary_right_tail;
% 偏相关先用日龄解释收缩压。保留日龄，再加入体重，新增一个系数。
partial_q_before = sbp_residual_square_sum;
partial_fitted = partial_test.Fitted;
partial_residual = y - partial_fitted;
partial_q_after = sum(partial_residual.^2);
partial_ss_gain = partial_q_before - partial_q_after;
partial_mse = partial_q_after / partial_df;
% 表6偏相关。保留日龄后，用表5两列残差的乘积和与体重残差平方和。
partial_slope = residual_cross_product / weight_residual_square_sum;
partial_slope_variance = partial_mse / weight_residual_square_sum;
partial_se = sqrt(partial_slope_variance);
% t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
partial_t = partial_slope / partial_se;
partial_F = partial_ss_gain / partial_mse;
partial_t_abs = abs(partial_t);
partial_right_tail = tcdf(partial_t_abs, partial_df, 'upper');
partial_p = 2 * partial_right_tail;
test_decomposition = table({'普通'; '偏相关'}, ...
    [ordinary_q_before; partial_q_before], [ordinary_q_after; partial_q_after], ...
    [ordinary_ss_gain; partial_ss_gain], [ordinary_df; partial_df], ...
    [ordinary_mse; partial_mse], [ordinary_slope; partial_slope], [ordinary_se; partial_se], ...
    [ordinary_F; partial_F], [ordinary_t; partial_t], [ordinary_p; partial_p], ...
    'VariableNames', {'test','q_before','q_after','ss_gain','df','mse','slope','se','F','t','p'})
test_decomposition_check = table(ordinary_F - ordinary_t^2, partial_F - partial_t^2, ...
    ordinary_t - pearson_t_manual, ...
    ordinary_p - pearson_p_native, partial_t - partial_t_from_lm, ...
    partial_p - partial_p_from_lm, ...
    'VariableNames', {'ordinary_F_difference','partial_F_difference', ...
    'ordinary_t_difference','ordinary_p_difference', ...
    'partial_t_difference','partial_p_difference'})

%% 问题8：把oz换成g，检查相关系数和拟合值是否保持
% 比较同一人的拟合值和不同单位下的体重斜率。拟合值的最大绝对差通常接近0。
weight_g = x * 28.3495;
weight_g_fit = fitlm([weight_g z], y);
weight_g_coefficients = weight_g_fit.Coefficients
original_r_for_unit = corr(x,y);
grams_r_for_unit = corr(weight_g,y);
fitted_difference = partial_test.Fitted - weight_g_fit.Fitted;
fitted_difference_abs = abs(fitted_difference);
fitted_difference_max = max(fitted_difference_abs);
unit_check = table(original_r_for_unit, grams_r_for_unit, ...
    fitted_difference_max, ...
    'VariableNames', {'r_original','r_grams','fitted_difference'})
