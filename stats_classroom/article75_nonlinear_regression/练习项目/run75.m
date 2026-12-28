% 统计课堂75　从线性回归到非线性回归：拟合出来是曲线，就一定是非线性回归吗？（UTF-8）
% 数据来源：R datasets::Puromycin 的 treated 组12条记录。
% conc 是底物浓度（ppm），rate 是反应初速（counts/min/min）；6档浓度各2条，非12个独立生物样本。
% 需要 MATLAB 基础函数 fminsearch；不需要额外工具箱。Current Folder 请设为本练习项目。
% 依次 Run Section；结果留在工作区，图在图窗中，不写出文件。

%% 问题1　表中两列各表示什么？
data = readtable('treated.csv');
data
% conc 是底物浓度（ppm），rate 是反应初速（counts/min/min）。
concentration = data.conc;
rate = data.rate;
n = height(data);
n
% unique 的三个结果依次是从低到高的浓度、各档首次出现的行号、每条记录所属的档号。
[levels_x, first_rows, group_index] = unique(concentration);
% accumarray 按档号把初速分组。[] 让软件按档号确定输出大小，@mean 指定组内求平均。回归仍用12条。
means = accumarray(group_index, rate, [], @mean);
mean_table = table(levels_x, means);
mean_table

%% 问题2　从直线到抛物线，哪一列可以预先算好？
% 含截距的二次回归对参数仍是线性的，所以用设计矩阵和反斜杠最小二乘拟合。
% 先用同一批12条未汇总记录拟合带截距直线；截距和斜率分别乘以1和浓度。
intercept_column = ones(n, 1);
linear_design = [intercept_column, concentration];
% 反斜杠在这里求最小二乘解。第1项是截距，第2项是浓度每增加1 ppm时平均初速的改变量。
linear_coefficients = linear_design \ rate;
linear_coefficients
linear_fitted_rate = linear_design * linear_coefficients;
% 先看直线残差的符号，再比较两个起点都增加0.01时，浓度的平方增加多少。
linear_residual = rate - linear_fitted_rate;
linear_residual
linear_change = linear_coefficients(2) * 0.01;
linear_change
step_from = [0.10; 1.00];
step_to = step_from + 0.01;
square_change = step_to.^2 - step_from.^2;
square_change
% 再加入浓度平方项；两模型仍使用同一批12条等权记录。
x2 = concentration.^2;
quadratic_design = [intercept_column, concentration, x2];
% 反斜杠按最小二乘解设计矩阵*系数=速率；三列依次是截距、conc、conc^2。
quadratic_coefficients = quadratic_design \ rate;
quadratic_coefficients
quadratic_fitted_rate = quadratic_design * quadratic_coefficients;
quadratic_residuals = rate - quadratic_fitted_rate;
quadratic_squares = quadratic_residuals.^2;
quadratic_rss = sum(quadratic_squares);
quadratic_rss
% 把0.11 ppm代入三项，得到约113.72 counts/min/min。
target_conc_011 = 0.11;
target_conc_011_squared = target_conc_011^2;
quadratic_rate_011 = quadratic_coefficients(1) ...
    + quadratic_coefficients(2) * target_conc_011 ...
    + quadratic_coefficients(3) * target_conc_011_squared;
quadratic_rate_011
% 0.80 ppm处约221.15，1.10 ppm处约200.95，用同一二次式代入核对。
quadratic_reference_concentrations = [0.80; 1.10];
quadratic_reference_squared = quadratic_reference_concentrations.^2;
quadratic_reference_rates = quadratic_coefficients(1) ...
    + quadratic_coefficients(2) * quadratic_reference_concentrations ...
    + quadratic_coefficients(3) * quadratic_reference_squared;
quadratic_reference_table = table(quadratic_reference_concentrations, ...
    quadratic_reference_rates, 'VariableNames', {'conc','quadratic_rate'});
quadratic_reference_table
% 对照图1。在实测范围内均匀取点，画出灰色直线和橙色抛物线。
comparison_concentration = linspace(0.02, 1.10, 300)';
comparison_concentration_squared = comparison_concentration.^2;
linear_curve_rate = linear_coefficients(1) ...
    + linear_coefficients(2) * comparison_concentration;
quadratic_curve_rate_transition = quadratic_coefficients(1) ...
    + quadratic_coefficients(2) * comparison_concentration ...
    + quadratic_coefficients(3) * comparison_concentration_squared;
figure
scatter(concentration, rate, 'filled')
hold on
plot(comparison_concentration, linear_curve_rate, 'Color', [0.25 0.25 0.25])
plot(comparison_concentration, quadratic_curve_rate_transition, ...
    '--', 'Color', [0.85 0.33 0.05])
xline(0.80, ':')
xlabel('Substrate concentration (ppm)')
ylabel('Initial rate (counts/min/min)')
legend('Observed', 'Linear', 'Quadratic', '0.80 ppm', 'Location', 'best')
hold off

% 只测了一个变量。把这列数和它的平方放进方程，两列的相关系数有多大？
% 对照练习图A。含截距，另有浓度和浓度平方两列。用 r 算 VIF，观察换原点前后的变化。
raw_correlation_matrix = corrcoef(concentration, x2);
r_raw = raw_correlation_matrix(1, 2);
vif_raw = 1 / (1 - r_raw^2);
r_raw
vif_raw
% 用12行浓度的均值作为新原点。先减均值，再平方。
x_mean = mean(concentration);
xc = concentration - x_mean;
xc2 = xc.^2;
centered_correlation_matrix = corrcoef(xc, xc2);
r_center = centered_correlation_matrix(1, 2);
vif_center = 1 / (1 - r_center^2);
x_mean
r_center
vif_center
% 保留截距、一次项和平方项。逐行比较两次拟合值，再看最大绝对差。
quad_center_design = [intercept_column, xc, xc2];
quad_center = quad_center_design \ rate;
quad_center
quad_center_fitted = quad_center_design * quad_center;
quad_fitted_difference = quadratic_fitted_rate - quad_center_fitted;
quad_fitted_absolute_difference = abs(quad_fitted_difference);
max_abs_fit_difference = max(quad_fitted_absolute_difference);
quad_center_residual = rate - quad_center_fitted;
quad_center_rss = sum(quad_center_residual.^2);
max_abs_fit_difference
quad_center_rss
% 对照练习图B。先画原模型的橙色实线，再在原浓度轴上叠加中心化后的蓝色虚线。
grid_centered = comparison_concentration - x_mean;
grid_centered_squared = grid_centered.^2;
grid_centered_n = length(comparison_concentration);
grid_centered_intercept = ones(grid_centered_n, 1);
quad_center_curve_design = [grid_centered_intercept, grid_centered, grid_centered_squared];
curve_q_center = quad_center_curve_design * quad_center;
figure
scatter(concentration, rate, 'filled')
hold on
plot(comparison_concentration, quadratic_curve_rate_transition, ...
    'Color', [0.85 0.33 0.05], 'LineWidth', 2.5)
plot(comparison_concentration, curve_q_center, '--', ...
    'Color', [0.10 0.41 0.75], 'LineWidth', 1)
xlabel('Substrate concentration (ppm)')
ylabel('Initial rate (counts/min/min)')
legend('Observed', 'Raw x, x^2', 'Centered xc, xc^2', 'Location', 'best')
hold off

%% 问题3　K 已知和 K 要估计，差别在哪里？
% 固定K时先逐档计算 x、x^2 和 x/(K+x)；拟合时K未知，会随参数更新而改变。
levels_x_squared = levels_x.^2;
fixed_k_006 = 0.06;
fixed_k_011 = 0.11;
fraction_k_006 = levels_x ./ (fixed_k_006 + levels_x);
fraction_k_011 = levels_x ./ (fixed_k_011 + levels_x);
fixed_k_table = table(levels_x, levels_x_squared, fraction_k_006, fraction_k_011, ...
    'VariableNames', {'x','x_squared','x_over_006_plus_x','x_over_011_plus_x'});
fixed_k_table
% 第一种情形。假定 K 为0.06，按12条记录逐行算比例。
z = concentration ./ (fixed_k_006 + concentration);
% 只用 z 这一列，不加常数列。唯一的斜率就是 V。
fixed_V = z \ rate;
fixed_V

% 第二种情形。K 也要估计，0.06只用来起步。
% 下面用 @ 定义本题的目标函数。第1个参数 V 表示初速上限，第2个参数 K 出现在分母。
% ./ 和 .^ 把每行分别相除、平方。sum 将12个残差平方相加，得到 RSS。
saturation_rss = @(parameters) sum((rate - parameters(1) * concentration ...
    ./ (parameters(2) + concentration)).^2);
% 高浓度处的读数接近200。0.06 ppm的两个读数在100左右，所以把它作为 K 的起点。
start_parameters_1 = [200, 0.06];
initial_K = start_parameters_1(2);
initial_fraction = concentration ./ (initial_K + concentration);
initial_fraction
% 本题把0.06当作起点，拟合时这个比值会随 K 更新。
initial_fitted = start_parameters_1(1) * initial_fraction;
initial_residual = rate - initial_fitted;
initial_square = initial_residual.^2;
% 0.06 ppm这一档对应表内第3和第4条，看看它们贡献的残差平方和。
initial_pair = initial_square(3) + initial_square(4);
initial_pair
initial_rss = sum(initial_square);
initial_rss
% fminsearch 从起点搜索让 saturation_rss 尽量小的一组参数。
[parameters_1, rss_optimization_1, exitflag_1, optimization_output_1] = ...
    fminsearch(saturation_rss, start_parameters_1);
% 看 parameters_1 中的 V、K 及对应的残差平方和 rss_optimization_1。
% exitflag_1 等于1表示满足停止条件。optimization_output_1 中的 iterations 是该算法的迭代次数。
parameters_1
rss_optimization_1
exitflag_1
optimization_output_1
V_1 = parameters_1(1);
K_1 = parameters_1(2);
half_V_1 = V_1 / 2;
half_V_1
sat_at_011 = V_1 * target_conc_011 / (K_1 + target_conc_011);
sat_at_011

% 对照图3，单独复算高斯－牛顿法的第一步。三种软件原本的迭代过程可以不同。
% 每次固定另一个参数。scale_V 和 scale_K 是初速分别对 V、K 的变化率（偏导数）。
% 两个公式的来历和0.06 ppm这一行的数字见 README。
scale_V = initial_fraction;
scale_K = -start_parameters_1(1) * concentration ...
    ./ (start_parameters_1(2) + concentration).^2;
% 用这两列拟合当前残差，不加截距。两个系数是 V、K 各自的调整量。
gn_design = [scale_V, scale_K];
gn_coefficients = gn_design \ initial_residual;
gn_coefficients
% 分别加回起点，再用原来的米氏方程算这一整步走完后的残差平方和。
step1_V = start_parameters_1(1) + gn_coefficients(1);
step1_K = start_parameters_1(2) + gn_coefficients(2);
step1_parameters = [step1_V, step1_K];
step1_fitted = step1_parameters(1) * concentration ...
    ./ (step1_parameters(2) + concentration);
step1_residual = rate - step1_fitted;
step1_square = step1_residual.^2;
step1_rss = sum(step1_square);
% 对照图4第二组。这里用公式算变化率，nls 用数值近似。K 核对到小数点后六位。
% 比较 step1_rss 与 initial_rss，判断这一步有没有使12个残差的平方和下降。
% 短格式可能把 K 显示为0.0638，工作区中的数仍保留计算精度。
step1_V
step1_K
step1_rss

%% 问题4　换一个起点，估计值和RSS是否仍相近？
% 只改变算法起点，模型和数据不变；迭代次数受软件版本影响，不跨语言比较。
start_parameters_2 = [300, 0.15];
[parameters_2, rss_optimization_2, exitflag_2, optimization_output_2] = ...
    fminsearch(saturation_rss, start_parameters_2);
parameters_2
rss_optimization_2
exitflag_2
optimization_output_2
V_2 = parameters_2(1);
K_2 = parameters_2(2);
half_V_2 = V_2 / 2;
half_V_2
fitted_rate_1 = parameters_1(1) * concentration ./ (parameters_1(2) + concentration);
fitted_rate_2 = parameters_2(1) * concentration ./ (parameters_2(2) + concentration);
residuals_1 = rate - fitted_rate_1;
residuals_2 = rate - fitted_rate_2;
squared_1 = residuals_1.^2;
squared_2 = residuals_2.^2;
rss_1 = sum(squared_1);
rss_2 = sum(squared_2);
start_v_comparison = [start_parameters_1(1); start_parameters_2(1)];
start_k_comparison = [start_parameters_1(2); start_parameters_2(2)];
estimated_v_comparison = [V_1; V_2];
estimated_k_comparison = [K_1; K_2];
rss_comparison_values = [rss_1; rss_2];
exitflag_comparison = [exitflag_1; exitflag_2];
start_comparison = table(start_v_comparison, start_k_comparison, ...
    estimated_v_comparison, estimated_k_comparison, rss_comparison_values, ...
    exitflag_comparison, 'VariableNames', {'start_V','start_K','estimated_V', ...
    'estimated_K','RSS','exitflag'});
start_comparison

%% 问题5　两种模型逐条错在哪里？
% 两种残差都按实测-拟合定义，并用同一批12条记录计算RSS。
residual_table = data;
residual_table.quadratic_fitted = quadratic_fitted_rate;
residual_table.quadratic_residual = quadratic_residuals;
residual_table.saturation_fitted = fitted_rate_1;
residual_table.saturation_residual = residuals_1;
residual_table.quadratic_residual_squared = quadratic_squares;
residual_table.saturation_residual_squared = squared_1;
residual_table
rss_comparison = table(quadratic_rss, rss_1);
rss_comparison
% 第5、6条在0.11 ppm，原始rate分别为123、139；先命名表内下标再取行。
row_5_index = 5;
row_6_index = 6;
row_5 = residual_table(row_5_index, :);
row_6 = residual_table(row_6_index, :);
row_5
row_6
% 在横轴等距放六档浓度。subplot 把画布分成两行，先画上图，再画下图。
n_levels = length(levels_x);
ticks_x = 1:n_levels;
labels_x = string(levels_x);
limits_x = [0.6 n_levels + 0.4];
figure
subplot(2, 1, 1)
scatter(group_index, quadratic_residuals, 36, [0.72 0.29 0.13], 'filled')
xticks(ticks_x)
xticklabels(labels_x)
xlim(limits_x)
yline(0, '--')
xlabel('Substrate concentration (ppm)')
title('Quadratic regression')
ylabel('Residual (counts/min/min)')
yLim = [-42 32];
ylim(yLim)
subplot(2, 1, 2)
scatter(group_index, residuals_1, 36, [0.01 0.45 0.44], 'filled')
xticks(ticks_x)
xticklabels(labels_x)
xlim(limits_x)
yline(0, '--')
xlabel('Substrate concentration (ppm)')
ylabel('Residual (counts/min/min)')
title('Michaelis-Menten')
ylim(yLim)

%% 问题6　目标浓度处是内插还是外推？
% 曲线只在原始浓度范围0.02到1.10 ppm内绘制；1.50 ppm是外推。
xmin = min(concentration);
xmax = max(concentration);
curve_concentration = linspace(xmin, xmax, 300)';
quadratic_curve_rate = quadratic_coefficients(1) ...
    + quadratic_coefficients(2) * curve_concentration ...
    + quadratic_coefficients(3) * curve_concentration.^2;
saturation_curve_rate = parameters_1(1) * curve_concentration ...
    ./ (parameters_1(2) + curve_concentration);
figure
scatter(concentration, rate, 'filled')
hold on
plot(curve_concentration, quadratic_curve_rate, '--', 'Color', [0.72 0.29 0.13], 'LineWidth', 1.2)
plot(curve_concentration, saturation_curve_rate, 'Color', [0.01 0.45 0.44], 'LineWidth', 1.2)
xlabel('Substrate concentration (ppm)')
ylabel('Initial rate (counts/min/min)')
legend('Observed', 'Quadratic', 'Michaelis-Menten', 'Location', 'best')
hold off
% 0.80和1.10 ppm在范围内，1.50 ppm在范围外；布尔列直接标出范围判断。
target_concentrations = [0.80; 1.10; 1.50];
target_concentrations_squared = target_concentrations.^2;
quadratic_target_rates = quadratic_coefficients(1) ...
    + quadratic_coefficients(2) * target_concentrations ...
    + quadratic_coefficients(3) * target_concentrations_squared;
saturation_target_rates = parameters_1(1) * target_concentrations ...
    ./ (parameters_1(2) + target_concentrations);
inside_data_range = target_concentrations >= xmin & target_concentrations <= xmax;
prediction_table = table(target_concentrations, quadratic_target_rates, ...
    saturation_target_rates, inside_data_range, 'VariableNames', ...
    {'conc','quadratic_rate','saturation_rate','inside_data_range'});
prediction_table
% 练习：把向量首值0.80改为0.22，重新运行本节，比较范围内的预测。
