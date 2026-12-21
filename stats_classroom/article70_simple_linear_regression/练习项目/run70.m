% 统计课堂70：一元线性回归（UTF-8）
% 数据为颜艳、王彤《医学统计学》第5版例9-1表9-1。请将本目录设为Current Folder。
% 从问题1开始逐节运行；需要 Statistics and Machine Learning Toolbox。

%% 问题1：先看完整原表，9个人是否都进入计算？
data = readtable('age.csv');
raw_table = data;
% 直接查看完整对象，先确认每行是一人、三列依次为编号、年龄和血清总胆固醇。
raw_table
n_rows = height(data);
column_names = data.Properties.VariableNames;
n_rows
column_names

%% 问题2：先画9个人的年龄—胆固醇散点图
x = data.x_age_years;
y = data.y_cholesterol_mmol_L;
% 横轴是年龄，纵轴是胆固醇；每个点代表一名成年人。从左往右看，9个点大体向右上方分布。
figure
scatter(x, y, 36, 'k', 'filled')
xlabel('年龄（岁）')
ylabel('血清总胆固醇（mmol/L）')
title('9名成年人：年龄与血清总胆固醇')

%% 问题3：逐人计算离差和离差乘积
x_mean = mean(x);
y_mean = mean(y);
% 离差是“个人值−全体均数”；同号离差的乘积为正，给离差乘积和增加一项正数。
x_deviation = x - x_mean;
y_deviation = y - y_mean;
% .* 表示同一行的两个离差相乘，.^2 表示各行分别平方。
deviation_product = x_deviation .* y_deviation;
step_table = table(data.id, x, y, x_deviation, y_deviation, deviation_product, ...
    'VariableNames', {'id','age','cholesterol','age_deviation','cholesterol_deviation','product'});
step_table
% P01的两个离差都为正，乘积约17.44。P08的年龄高于均数，胆固醇低于均数，乘积为负。

%% 问题4：用 Sxy/Sxx 手算斜率，再由均数点求截距
x_deviation_square = x_deviation .^ 2;
y_deviation_square = y_deviation .^ 2;
% Sxx、Syy是两列离差平方和，Sxy是配对离差乘积和。
Sxx = sum(x_deviation_square);
Sxy = sum(deviation_product);
Syy = sum(y_deviation_square);
% 比较正文式（6）。自变量是年龄，所以分母用年龄离差平方和 Sxx。
slope_manual = Sxy / Sxx;
intercept_manual = y_mean - slope_manual * x_mean;
manual_coefficients = table(intercept_manual, slope_manual, x_mean, y_mean, Sxx, Sxy, Syy);
manual_coefficients
mean_point_check = [intercept_manual + slope_manual * x_mean, y_mean];
mean_point_check
% 把平均年龄代入回归线，应得到平均胆固醇4.148889。这个结果检验直线是否通过均数点。

%% 问题5：用fitlm核验手算系数
fit = fitlm(x, y);
% fitlm拟合带截距的一元线性模型；Estimate第一项是截距，第二项是斜率。
coef_table = fit.Coefficients;
coef_table
fit_coefficients = coef_table.Estimate;
fit_coefficients
fit_intercept = fit_coefficients(1);
fit_slope = fit_coefficients(2);
coefficient_check = table(intercept_manual, fit_intercept, slope_manual, fit_slope, ...
    'VariableNames', {'manual_intercept','fitlm_intercept','manual_slope','fitlm_slope'});
coefficient_check
% 对照两种算法，截距约1.29098，斜率约0.06952 mmol/L 每岁。

%% 问题6：估计40、41、50岁人群的平均胆固醇，并看41岁这人的纵向残差
ages_to_estimate = [40; 41; 50];
% predict把这三个年龄代入已拟合直线，返回的是条件均数估计。
estimated_mean = predict(fit, ages_to_estimate);
age_estimates = table(ages_to_estimate, estimated_mean, ...
    'VariableNames', {'age','estimated_mean_cholesterol'});
age_estimates
% 第一行是40岁人群均数的估计。用第三行减第一行，得到50岁和40岁两组的估计均数差。
difference_10 = estimated_mean(3) - estimated_mean(1);
difference_10

fitted_value = fit.Fitted;
residual = fit.Residuals.Raw;
% residual=观测值−拟合值；41岁残差就是图中红色竖线的长度和方向。
residual_table = table(data.id, x, y, fitted_value, residual, ...
    'VariableNames', {'id','age','observed','fitted','residual'});
residual_table
% 逻辑下标选取年龄为41的行，冒号保留所有列。
is_41 = residual_table.age == 41;
person_41 = residual_table(is_41, :);
person_41
% 看 residual 列。4.67 减去约4.1412，得到正残差约0.529 mmol/L。

%% 问题7：在散点图上加最优直线，并标出41岁个体的纵向残差
figure
scatter(x, y, 36, 'k', 'filled')
hold on
% 用同一个排序下标让年龄与拟合值一一对应。
[x_sorted, order] = sort(x);
plot(x_sorted, fitted_value(order), 'Color', [0.27 0.51 0.71], 'LineWidth', 2)
scatter(person_41.age, person_41.observed, 50, [0.70 0.13 0.13], 'filled')
plot([person_41.age person_41.age], [person_41.fitted person_41.observed], ...
    'Color', [0.70 0.13 0.13], 'LineWidth', 2)
xlabel('年龄（岁）')
ylabel('血清总胆固醇（mmol/L）')
title('回归线与41岁个体的纵向残差')
hold off

%% 问题8：练习两条候选斜率，比较它们和最优线的RSS
% 各条线都经过均数点，每换一次斜率，截距也要跟着重算。
candidate_slopes = [0.05; 0.09; slope_manual];

number_of_candidates = length(candidate_slopes);
candidate_rss = zeros(number_of_candidates, 1);
% j 是斜率的序号。每次算出9个残差，逐项平方后相加，存进第 j 行。
for j = 1:number_of_candidates
    candidate_intercept = y_mean - candidate_slopes(j) * x_mean;
    candidate_fitted = candidate_intercept + candidate_slopes(j) * x;
    candidate_residual = y - candidate_fitted;
    candidate_squared_residual = candidate_residual .^ 2;
    candidate_rss(j) = sum(candidate_squared_residual);
end
rss_comparison = table(candidate_slopes, candidate_rss, ...
    'VariableNames', {'slope','RSS'});
rss_comparison
% 看RSS列，哪一行的残差平方和最小？再把第一条线的斜率改成手算斜率，比较并列的两行。
