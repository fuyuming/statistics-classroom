% 统计课堂73　回归模型诊断（UTF-8）
% 颜艳、王彤《医学统计学》第5版第142页表9-1，每行一名健康成人。
% 需要 Statistics and Machine Learning Toolbox。请将 Current Folder 设为练习项目。
% 依次 Run Section。结果留在工作区，图在图窗中，不写出文件。

%% 问题1　原表的一行代表谁？
d = readtable('age.csv');
d
% P03 是表1中的第3人。年龄以岁为单位，血清总胆固醇以 mmol/L 为单位。
x = d.x_age_years;
y = d.y_cholesterol_mmol_L;
n = height(d);
n
ids = (1:n)';
labels = string(ids);

%% 问题2　怎样手算斜率和截距？年龄相差10岁，平均读数相差多少？
% 先在《斜率与截距手算练习.pdf》上算好，再逐行核对。
% 每列减去本列的均数，逐行算两离差的乘积和年龄离差的平方。
x_bar = mean(x);
y_bar = mean(y);
x_bar
y_bar
centered_age = x - x_bar;
centered_y = y - y_bar;
deviation_product = centered_age .* centered_y;
squared_age = centered_age.^2;
manual_table = table(d.id, centered_age, centered_y, deviation_product, squared_age, ...
    'VariableNames', {'id', 'centered_age', 'centered_y', ...
    'deviation_product', 'squared_age'});
manual_table
sxy = sum(deviation_product);
sxx = sum(squared_age);
slope_manual = sxy / sxx;
intercept_manual = y_bar - slope_manual * x_bar;
sxy
sxx
slope_manual
intercept_manual
% 公式左边为结局，右边为年龄。fitlm 默认估计截距，先查看完整模型。
formula = 'y_cholesterol_mmol_L ~ x_age_years';
fit = fitlm(d, formula);
fit
% 第一行为截距，第二行为斜率。第二行的 pValue 检验总体斜率为零。
coefficient_table = fit.Coefficients;
coefficient_table
cf = coefficient_table.Estimate;
cf
b0 = cf(1);
b1 = cf(2);
% 两端合计留 0.05。coefCI 的两列是上下限，第2行对应年龄。
coefficient_intervals = coefCI(fit, 0.05);
coefficient_intervals
slope_ci = coefficient_intervals(2, :);
ten_year_difference = 10 * b1;
ten_year_difference_ci = 10 * slope_ci;
ten_year_difference
ten_year_difference_ci
% 平均差和区间以 mmol/L 表示，比较不同年龄的人群。

%% 问题3　8号怎样从原表进入散点图和残差图？
fitted_values = fit.Fitted;
residual_info = fit.Residuals;
residuals_fit = residual_info.Raw;
% 实测减拟合。括号内先选行，再选列，冒号表示保留所有列。
residual_table = d;
residual_table.fitted = fitted_values;
residual_table.residual = residuals_fit;
residual_table
residual_3 = residual_table(3, :);
residual_8 = residual_table(8, :);
residual_3
residual_8
% 先沿年龄从小到大连线。图2中的竖线只画3、8号。
[sorted_x, order] = sort(x);
sorted_fit = fitted_values(order);
figure
scatter(x, y, 'filled')
hold on
plot(sorted_x, sorted_fit)
for i = [3 8]
    x_pair = [x(i) x(i)];
    y_pair = [fitted_values(i) y(i)];
    plot(x_pair, y_pair, 'r-')
end
text(x, y, labels, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left')
xlabel('Age (years)')
ylabel('Cholesterol (mmol/L)')
hold off
figure
scatter(fitted_values, residuals_fit, 'filled')
yline(0, '--')
text(fitted_values, residuals_fit, labels, 'VerticalAlignment', 'bottom')
xlabel('Fitted value (mmol/L)')
ylabel('Residual (mmol/L)')
% 从左向右看零线两侧是否弯曲、散布是否有变化。独立性还要看抽样方式。

%% 问题4　怎样把残差标准化？正态 Q-Q 图两端是谁？
% 对照式（4）和式（5b）。用全部9人的原始残差，两个合计应为0或极接近0。
age_times_residual = x .* residuals_fit;
sum_e = sum(residuals_fit);
sum_xe = sum(age_times_residual);
sum_e
sum_xe
% 遮住最后两人的残差。取前7行求和，仍用9人拟合的直线。
first7_e = residuals_fit(1:7);
first7_xe = age_times_residual(1:7);
sum_e7 = sum(first7_e);
sum_xe7 = sum(first7_xe);
sum_e7
sum_xe7
% 式（6）两行的右边分别是这两个合计的相反数。先消去8号，再求8号。
age8 = x(8);
age9 = x(9);
age_gap = age9 - age8;
remaining_product = -sum_xe7 + age8 * sum_e7;
recovered_e9 = remaining_product / age_gap;
recovered_e8 = -sum_e7 - recovered_e9;
recovered_e9
recovered_e8
% 对照问题3的 residual_table，核对第9行与第8行。
residual_table

% .^2 表示逐个平方。估计截距、斜率后，9人留下7个残差自由度。
squared_residuals = residuals_fit.^2;
sse = sum(squared_residuals);
df_residual = n - 2;
mse = sse / df_residual;
s = sqrt(mse);
sse
df_residual
s
% 沿用问题2已经算好的中心化量与 sxx。
% 杠杆值只用年龄这一列。./ 逐人除以各自的残差标准差。
leverage = 1 / n + squared_age / sxx;
remaining = 1 - leverage;
root_remaining = sqrt(remaining);
residual_scale = s * root_remaining;
z_manual = residuals_fit ./ residual_scale;
z_manual
rstandard_values = residual_info.Standardized;
rstandard_values
% 小样本的理论概率位置与 R 的 qqnorm 一致。排序后仍要找回各人的原编号。
probabilities = (ids - 3 / 8) / (n + 1 / 4);
theory = norminv(probabilities);
[sorted_z, qq_order] = sort(rstandard_values);
sorted_labels = labels(qq_order);
% 用 R 默认的线性插值四分位数。第 p 分位在排好序的第 1+(n-1)*p 位。
p = [0.25 0.75];
positions = 1 + (n - 1) * p;
sample_q = interp1(ids, sorted_z, positions, 'linear');
normal_q = norminv(p);
% 参考线经过下、上四分位点。纵坐标之差除以横坐标之差给出斜率。
rise = sample_q(2) - sample_q(1);
run_width = normal_q(2) - normal_q(1);
qq_slope = rise / run_width;
qq_intercept = sample_q(1) - qq_slope * normal_q(1);
reference_y = qq_intercept + qq_slope * theory;
figure
scatter(theory, sorted_z, 'filled')
hold on
plot(theory, reference_y, '--')
text(theory, sorted_z, sorted_labels, 'VerticalAlignment', 'bottom')
hold off
xlabel('Theoretical quantile')
ylabel('Standardized residual')
% 对照图4。两端各只有少量点，单凭这张图难以判断尾部形状。

%% 问题5　图5谁的杠杆值最大？图6谁对斜率的影响最大？
% p=2 是截距和斜率两个参数；本例 n=9。两条线是常用参考线。
parameter_count = numel(cf);
leverage_reference = table(2 * parameter_count / n, 3 * parameter_count / n, ...
    'VariableNames', {'two_p_over_n', 'three_p_over_n'});
leverage_reference
figure
plot(ids, leverage, 'o')
hold on
yline(leverage_reference.two_p_over_n, '--', '2p/n')
yline(leverage_reference.three_p_over_n, '--', '3p/n')
ylim([0 0.72])
text(ids, leverage, labels, 'VerticalAlignment', 'bottom')
xlabel('Person')
ylabel('Leverage')
hold off

% 从原表出发，每次只把9号或8号的总胆固醇增加0.10，再按原模型重拟合。
% 线性回归中目标点自身的拟合值升幅应为杠杆值 h_i 乘以0.10。
y_plus9 = y;
y_plus9(9) = y_plus9(9) + 0.10;
table_plus9 = d;
table_plus9.y_plus = y_plus9;
fit_plus9 = fitlm(table_plus9, 'y_plus ~ x_age_years');
changed_fitted_9 = fit_plus9.Fitted;
fit_rise_9 = changed_fitted_9 - fitted_values;
y_plus8 = y;
y_plus8(8) = y_plus8(8) + 0.10;
table_plus8 = d;
table_plus8.y_plus = y_plus8;
fit_plus8 = fitlm(table_plus8, 'y_plus ~ x_age_years');
changed_fitted_8 = fit_plus8.Fitted;
fit_rise_8 = changed_fitted_8 - fitted_values;
fit_rise_check = table([d.id(9); d.id(8)], [leverage(9); leverage(8)], ...
    [fit_rise_9(9); fit_rise_8(8)], [leverage(9); leverage(8)] * 0.10, ...
    'VariableNames', {'id', 'h_target', 'fit_rise', 'h_target_times_0_10'});
fit_rise_check

% 逐人暂时拿掉一人，斜率变化最大的是谁？这部分仍属于问题5的诊断实验。
% 建立两列存放结果。第 i 次用编号不等于 i 的8行，每次都从 d 开始选。
slopes_without = zeros(n, 1);
intercepts_without = zeros(n, 1);
for i = 1:n
    keep = ids ~= i;
    others = d(keep, :);
    reduced = fitlm(others, formula);
    reduced_table = reduced.Coefficients;
    reduced_cf = reduced_table.Estimate;
    slopes_without(i) = reduced_cf(2);
    intercepts_without(i) = reduced_cf(1);
end
% 对照图6，用全部9人的系数减去其余8人的系数。比较斜率差的绝对值。
slope_change = b1 - slopes_without;
intercept_change = b0 - intercepts_without;
change_size = abs(slope_change);
comparison = table(ids, intercept_change, slope_change, slopes_without);
comparison
[largest_change, most_index] = max(change_size);
most_id = d.id(most_index);
most_id
% 后面继续使用全部9人的 fit，保留原始记录。

%% 问题6　给定40岁，估计均值和预测一个人看哪里？
% 新表沿用年龄列名。Alpha=0.05 表示95%区间。第一个返回量是中心，第二个是两端。
new40 = table(40, 'VariableNames', {'x_age_years'});
% curve 对应均值。observation 对应一次新观测。
[mean40, mean40_ci] = predict(fit, new40, 'Prediction', 'curve', 'Alpha', 0.05);
mean40
mean40_ci
[one40, one40_ci] = predict(fit, new40, 'Prediction', 'observation', 'Alpha', 0.05);
one40
one40_ci
%% 问题7　按拓展练习复算40岁处两个区间的端点
age40 = new40.x_age_years;
fitted40 = b0 + b1 * age40;
distance40 = age40 - x_bar;
h40 = 1 / n + distance40^2 / sxx;
% 预测一个独立的新观测，要多加一份误差方差。
mean_se40 = s * sqrt(h40);
prediction_se40 = s * sqrt(1 + h40);
% 双侧区间两端各留2.5%。tinv 以左侧累计概率0.975确定 t 界值。
t_critical = tinv(0.975, df_residual);
half_mean = t_critical * mean_se40;
half_one = t_critical * prediction_se40;
mean_low = fitted40 - half_mean;
mean_high = fitted40 + half_mean;
prediction_low = fitted40 - half_one;
prediction_high = fitted40 + half_one;
interval_check = table(fitted40, s, df_residual, h40, mean_se40, ...
    prediction_se40, t_critical, mean_low, mean_high, prediction_low, prediction_high);
interval_check
% 与问题6比较两组端点。需要查看更多小数时在命令窗口运行 format long g。

%% 问题8　只改预测年龄，均值区间会变宽吗？
% 第二遍将下一行的60改为50，单独重跑这一节。模型与其他参数保持不变。
target_age = 60;
new_target = table(target_age, 'VariableNames', {'x_age_years'});
[target_mean, target_mean_ci] = predict(fit, new_target, ...
    'Prediction', 'curve', 'Alpha', 0.05);
target_mean
target_mean_ci
[target_one, target_one_ci] = predict(fit, new_target, ...
    'Prediction', 'observation', 'Alpha', 0.05);
target_one
target_one_ci
% 第2列为上限，第1列为下限。相减得到整个均值置信区间的宽度。
width40_mean = mean40_ci(2) - mean40_ci(1);
width_target_mean = target_mean_ci(2) - target_mean_ci(1);
width_comparison = table(target_age, width40_mean, width_target_mean);
width_comparison

%% 问题9　图9的检验能发现哪种方差变化？怎样核对其余 car 图？
% 下面按 car::ncvTest(fit) 的默认经典正态得分检验复现。先将残差平方除以其均值 SSE/n。
residual_mean_square = mean(squared_residuals);
normalized_residual_squares = squared_residuals / residual_mean_square;
% 用拟合值解释标准化后的残差平方。fitlm 默认包含截距。
% 按经典得分检验的定义，统计量是该辅助回归的回归平方和除以2。
variance_score_fit = fitlm(fitted_values, normalized_residual_squares);
variance_score_fit
regression_sum_of_squares = variance_score_fit.SSR;
score_chisq = regression_sum_of_squares / 2;
score_p = chi2cdf(score_chisq, 1, 'upper');
score_chisq
score_p
% 9人未显示方差随拟合值变化的单向趋势。P 值大仍不能证明同方差。
% 对照图7、8、10、11、12。先查9人的各项指标，再检查8号的单项和校正 P 值。
external_studentized_df6 = residual_info.Studentized;
external_studentized_abs = abs(external_studentized_df6);
external_8_abs = external_studentized_abs(8);
external_8_p = 2 * tcdf(-external_8_abs, 6);
external_8_p_bonferroni = min(1, 9 * external_8_p);
cook_core = fit.Diagnostics.CooksDistance;
component_plus_residual = y - y_bar;
diagnostic_core_values = table(d.id, leverage, component_plus_residual, ...
    external_studentized_df6, external_studentized_abs, cook_core, ...
    'VariableNames', {'id', 'leverage', 'component_plus_residual', ...
    'external_studentized_df6', 'abs_external_studentized', 'Cook'});
diagnostic_core_values
bonferroni_8 = table(external_8_p, external_8_p_bonferroni, 6, ...
    'VariableNames', {'raw_p', 'bonferroni_p_for_9', 'df'});
bonferroni_8

%% 问题10　图13的每条线来自多少个读数？
% 固定9个年龄，各自在拟合值上加独立正态误差。50列代表50组模拟资料。
% 73是任选的随机种子。不同软件使用的随机数序列和密度平滑方式会有差异。
rng(73)
iterations = 50;
normal_draws = randn(n, iterations);
simulated_errors = s * normal_draws;
simulated = fitted_values + simulated_errors;
% 在同一组横坐标上估计每批读数的概率密度，从绿线和浅蓝线比较分布。
all_readings = [y simulated];
grid_start = min(all_readings, [], 'all') - s;
grid_stop = max(all_readings, [], 'all') + s;
density_grid = linspace(grid_start, grid_stop, 200);
figure
hold on
for j = 1:iterations
    sample_j = simulated(:, j);
    heights_j = ksdensity(sample_j, density_grid);
    plot(density_grid, heights_j, 'Color', [0.72 0.83 0.94])
end
observed_heights = ksdensity(y, density_grid);
observed_line = plot(density_grid, observed_heights, 'Color', [0.02 0.51 0.32], 'LineWidth', 2);
legend(observed_line, 'Observed')
xlabel('Cholesterol (mmol/L)')
ylabel('Density')
hold off
% 整体分布相似，还得看各年龄拟合得怎样。

%% 问题11　对照图14、图15，分别看中心和散布
% 上图用原始残差看零线两侧的中心形状；下图看标准化残差绝对值的平方根。
abs_standard = abs(rstandard_values);
scale_location = sqrt(abs_standard);
figure
tiledlayout(2, 1)
nexttile
scatter(fitted_values, residuals_fit, 'filled')
yline(0, '--')
text(fitted_values, residuals_fit, labels, 'VerticalAlignment', 'bottom')
xlabel('Fitted value (mmol/L)')
ylabel('Residual (mmol/L)')
title('Figure 14  Residuals vs fitted values')
nexttile
scatter(fitted_values, scale_location, 'filled')
text(fitted_values, scale_location, labels, 'VerticalAlignment', 'bottom')
xlabel('Fitted value (mmol/L)')
ylabel('sqrt(abs(standardized residual))')
title('Figure 15  Scale-location')
% 3号和8号仍是原表编号。两图都只提供诊断线索，不能替代对研究设计的判断。

%% 问题12　图16里的9个人，谁对整条直线的影响较大？
% CooksDistance 给出各人的库克距离。用问题5的对照表比较对斜率的影响。
diagnostics = fit.Diagnostics;
cook_values = diagnostics.CooksDistance;
cook_values
parameter_count = numel(cf);
% 和正文的 R 包一致，取 F 分布中位数。参数个数2，残差自由度7。
cook_reference = finv(0.5, parameter_count, df_residual);
cook_reference
% 把库克距离固定在参考值，求各杠杆值相应的正、负两条边界，用9个位置连线。
hat_sorted = sort(leverage);
ratio = (1 - hat_sorted) ./ hat_sorted;
height_squared = cook_reference * parameter_count * ratio;
boundary = sqrt(height_squared);
figure
scatter(leverage, rstandard_values, 'filled')
hold on
yline(0, '--')
plot(hat_sorted, boundary, 'g--')
plot(hat_sorted, -boundary, 'g--')
text(leverage, rstandard_values, labels, 'VerticalAlignment', 'bottom')
xlabel('Leverage')
ylabel('Standardized residual')
hold off
% 为了对照原表，全部9人都标编号。注意7号和8号距横轴、纵轴的远近。

%% 问题13　图17的8号为什么比图4更靠下？
% Studentized 使用逐人暂不纳入后估计的误差标准差，不同于问题4的 Standardized。
external_values = residual_info.Studentized;
external_values
% 另外用8人独立复算。式（8）里的原始残差和杠杆值不变。
keep_8 = ids ~= 8;
others_8 = d(keep_8, :);
fit_without_8 = fitlm(others_8, formula);
s_without_8 = fit_without_8.RMSE;
s_without_8
scale_8 = s_without_8 * root_remaining(8);
external_8 = residuals_fit(8) / scale_8;
external_8
% 和问题4用相同的理论分位数，纵轴改为外部学生化残差，按四分位数画参考线。
[external_sorted, external_order] = sort(external_values);
external_labels = labels(external_order);
external_q = interp1(ids, external_sorted, positions, 'linear');
external_rise = external_q(2) - external_q(1);
external_slope = external_rise / run_width;
external_line = external_q(1) + external_slope * (theory - normal_q(1));
figure
scatter(theory, external_sorted, 'filled')
hold on
plot(theory, external_line, 'g-')
text(theory, external_sorted, external_labels, 'VerticalAlignment', 'bottom')
xlabel('Theoretical quantile')
ylabel('Externally studentized residual')
hold off
% 8号偏离参考线值得核查。小样本中外部学生化残差的尾部本来就比标准正态重。
