% 统计课堂72　多元线性回归（UTF-8）
% 用16名婴儿的记录估计同一日龄下体重相差10盎司的平均收缩压差。
% 问题10另用 NHANES 成人教学数据。比较两个模型时使用相同的951人，查看 BMI 的估计、标准误及 VIF。
% 例11.43说明 Rosner 第8版表11.8 的体重在测血压时称量。
% 每行一人，age 为测压日龄（天），
% weight 为测压时体重（oz），sbp 为收缩压（mmHg）。问题1至10在同一会话中依次运行。
% 需 Statistics and Machine Learning Toolbox。当前文件夹设在这里，Run Section 逐节运行或 Run 整份运行。
% 在命令行窗口查看直接显示的对象，也可在工作区双击打开表格，不写出文件。

%% 问题1　表1中同为3日龄且体重相差10盎司的两次比较，平均实测收缩压差多少？
d = readtable('infant_bp.csv');
d
n = height(d);
% MATLAB 从1起编号。取首尾两行，冒号表示保留全部字段。
first_last = d([1 n], :);
first_last
gap_oz = d.weight(1) - d.weight(n);
gap_sbp = d.sbp(1) - d.sbp(n);
% 两人都在3日龄测压。看 raw_difference 的两项，1号重10 oz，实测收缩压高1 mmHg。
raw_difference = table(gap_oz, gap_sbp);
raw_difference
% 另一组取8号减12号：体重差（oz）与实测收缩压差（mmHg）。
other_gap_oz = d.weight(8) - d.weight(12);
other_gap_sbp = d.sbp(8) - d.sbp(12);
% 只平均这两次实测差，得到3.5 mmHg。这里只用4人，问题2的回归仍使用全部16人。
pair_average = (gap_sbp + other_gap_sbp) / 2;
other_gap_oz
other_gap_sbp
pair_average

%% 问题2　图1中哪个系数表示体重每相差1盎司的平均差？
% 左边是收缩压，右边同时放入日龄和体重。加号指定共同斜率，默认估计截距。
% 先看 fit_result 的完整输出。weight 行的系数约0.12558 mmHg/oz，标准误约0.03434。
% 双侧检验的原假设是控制日龄后体重斜率为0。t 约3.657，P 约0.0029。
% fitlm 用最小二乘法估计参数。看系数表中的 Estimate、SE、tStat 和 pValue。
fit = fitlm(d, 'sbp ~ age + weight');
fit_result = fit;
fit_result

%% 问题3　图2中实测差和拟合均值差为什么不同？
% prediction_table 保留16人。拟合值是同一日龄和体重条件下估计的均值，残差为实测减拟合。
fitted_sbp = fit.Fitted;
residual_sbp = fit.Residuals.Raw;
prediction_table = d;
prediction_table.fitted_sbp = fitted_sbp;
prediction_table.residual_sbp = residual_sbp;
prediction_table
ref_age = d.age(1);
ref_weight = d.weight(1);
ref_mean = fitted_sbp(1);
% 看表中1号、16号，拟合均值约88.07、86.81，残差约0.93、1.19 mmHg。
% 再看10号，95 减去约88.30，残差约6.70 mmHg。先核对这条观测，拟合仍使用全部16人。
% 固定1号的日龄和体重，另设一组日龄相同、测压时轻10 oz 的婴儿。
% 第二遍只把 comparison_gap 改为5，重跑问题3和4。predict 在新条件下估计均值。
comparison_gap = 10;
target_weight = ref_weight - comparison_gap;
target = table(ref_age, target_weight, 'VariableNames', {'age','weight'});
target_mean = predict(fit, target);
% 看 comparison_mean_difference。主例约1.26 mmHg，5 oz 的变式约0.63 mmHg。
comparison_mean_difference = ref_mean - target_mean;
comparison_mean_difference

%% 问题4　图3中怎样把斜率区间变成相差10盎司时的平均差区间？
% coefCI 第二个参数是显著性水平，0.05 对应双侧95%区间。先看全部系数区间。
ci_all = coefCI(fit, 0.05);
ci_all
% strcmp 标记恰好名为 weight 的系数行。冒号保留下限和上限。
coefficient_names = fit.CoefficientNames;
weight_index = strcmp(coefficient_names, 'weight');
ci_weight = ci_all(weight_index, :);
ci_weight
% 1 oz 时约为0.0514至0.1998 mmHg。差距为正时，两个端点都乘同一个体重差。
% ci_10 保留图3中约0.51至2.00 mmHg 的区间。ci_gap 随问题3的差距变化。
ci_10 = 10 * ci_weight;
ci_10
ci_gap = comparison_gap * ci_weight;
ci_gap

%% 问题5　图1的整体 F、决定系数与调整后的决定系数怎样计算？
% 先看表2第一行和第三行。总平方和以收缩压均数88.0625为中心，完整模型还剩79.902。
% 从只含截距到含3个回归参数，新增2个斜率，用去2个自由度。残差自由度为16−3＝13。
response_mean = mean(d.sbp);
deviations = d.sbp - response_mean;
% .^2 对每个人的离差分别平方。SSE 是完整模型的残差平方和。
squares = deviations.^2;
total_ss = sum(squares);
residual_ss = fit.SSE;
% 不给约束矩阵时，coefTest 检验截距之外的所有系数是否同时为0。
[overall_p, overall_F, model_df] = coefTest(fit);
residual_df = fit.DFE;
% 分子是两个斜率共同解释的平方和除以2，分母是完整模型的残差平方和除以13。
model_ss = total_ss - residual_ss;
model_ms = model_ss / model_df;
residual_ms = residual_ss / residual_df;
overall_F_recomputed = model_ms / residual_ms;
% R² 衡量解释的比例。调整 R² 时，分子和分母都先除以各自的自由度。
% 有截距时，复相关系数等于拟合值与实测值的相关系数，也等于 R² 的非负平方根。
r_squared = model_ss / total_ss;
total_ms = total_ss / (n - 1);
adjusted_r_squared = 1 - residual_ms / total_ms;
multiple_correlation = corr(fitted_sbp, d.sbp);
% 看 regression_overview。整体 F 两种算法都约48.08，R² 约0.8809，调整后约0.8626，复相关约0.9386。
regression_overview = table(total_ss, residual_ss, overall_F, ...
    overall_F_recomputed, r_squared, adjusted_r_squared, ...
    multiple_correlation);
regression_overview

%% 问题6　图4中只检验体重一项，为什么可以用 t² 核对？
% 用同样16人，保留日龄，只增加体重。新增1项，残差自由度由14降为13。
% 原假设为控制日龄后体重斜率为0。看新增项的 F 和右尾概率，再对照问题2的双侧检验。
% 仍先拟合只含日龄的模型。两次 SSE 的差就是加入体重后减少的平方和。
fit_age = fitlm(d, 'sbp ~ age');
age_ss = fit_age.SSE;
% 按系数名构造约束。weight 所在列是1，其余为0，表示只检验体重斜率。
weight_contrast = double(weight_index);
[partial_p, partial_F, added_df] = coefTest(fit, weight_contrast);
added_weight = table(age_ss, residual_ss, added_df, partial_F, partial_p);
added_weight
coefficient_table = fit.Coefficients;
weight_coefficient = coefficient_table.Estimate(weight_index);
weight_t = coefficient_table.tStat(weight_index);
% 看 test_decomposition。减少约82.219，除以完整模型的残差均方，得到13.377，P 约0.0029。
gain = age_ss - residual_ss;
partial_F_recomputed = gain / residual_ms;
weight_t_squared = weight_t.^2;
test_decomposition = table(gain, partial_F, partial_F_recomputed, ...
    weight_t_squared, partial_p);
test_decomposition

%% 问题7　偏相关与体重斜率的分母各是什么？
% 收缩压对日龄的回归已在问题6拟合。再让测压时体重对日龄回归，保留同一人的两项残差。
% 两个回归都含截距，每一列残差的均值都为0，残差本身就是相对于该列均值的离差。
weight_fit = fitlm(d, 'weight ~ age');
ex = weight_fit.Residuals.Raw;
ey = fit_age.Residuals.Raw;
id = d.id;
partial_residual_table = table(id, ex, ey);
partial_residual_table
partial_correlation = corr(ex, ey);
% 点乘把每名婴儿的两个残差相乘，点幂把每个残差分别平方。
products = ex .* ey;
squares_x = ex.^2;
partial_crossproduct = sum(products);
partial_weight_ss = sum(squares_x);
% 看 partial_residual_table 的1号。ex 约15.35 oz，ey 约2.86 mmHg。
% 斜率分母只用 ex 平方和，相关系数分母还用 ey 平方和（即问题6的 age_ss）。
% 两列乘积和约654.70，ex 平方和约5213.26。核对模型输出与残差算法。
partial_slope = partial_crossproduct / partial_weight_ss;
corr_denominator = sqrt(partial_weight_ss * age_ss);
residual_r = partial_crossproduct / corr_denominator;
% 同一减少量82.219，除以日龄模型剩余的162.121得到偏 R²，除以总平方和670.9375得到 R² 增量。
% 看 partial_results。无单位的偏相关约0.7121，斜率约0.12558 mmHg/oz，偏 R² 约0.5071，R² 增量约0.1225。
partial_r_squared = gain / age_ss;
r_squared_increment = gain / total_ss;
partial_results = table(partial_correlation, residual_r, weight_coefficient, ...
    partial_slope, partial_r_squared, r_squared_increment);
partial_results

%% 问题8　把盎司改成克，同一体重差对应的平均收缩压差会改变吗？
% 另存一张表。用1盎司约等于28.3495克换算全部体重，日龄和收缩压不变。
% 看 fit_grams_summary 的 weight_g 行，斜率改为每克约0.00443 mmHg。
d_grams = d;
d_grams.weight_g = d.weight * 28.3495;
fit_grams = fitlm(d_grams, 'sbp ~ age + weight_g');
fit_grams_summary = fit_grams;
fit_grams_summary
names_g = fit_grams.CoefficientNames;
index_g = strcmp(names_g, 'weight_g');
coef_g = fit_grams.Coefficients;
weight_g_slope = coef_g.Estimate(index_g);
% 别忘了把比较差距也换成克。10 oz 约为283.495 g。看 unit_check，最后两个均值差应相同。
% 改用克后，系数会缩小，实际比较的两种体重不变，估计的收缩压差也不变。
expected_g_slope = weight_coefficient / 28.3495;
gap_g = comparison_gap * 28.3495;
mean_difference_g = gap_g * weight_g_slope;
unit_check = table(weight_g_slope, expected_g_slope, gap_g, ...
    comparison_mean_difference, mean_difference_g);
unit_check

%% 问题9　婴儿体重与日龄的相关和VIF怎样核对？
% 保留问题2的 fit。先读两条系数行，再取日龄系数的95%区间。
coefficient_table = fit.Coefficients;
coefficient_names = fit.CoefficientNames;
age_index = strcmp(coefficient_names, 'age');
weight_index = strcmp(coefficient_names, 'weight');
age_row = coefficient_table(age_index, :);
weight_row = coefficient_table(weight_index, :);
age_b = age_row.Estimate;
age_se = age_row.SE;
age_p = age_row.pValue;
weight_b = weight_row.Estimate;
weight_se = weight_row.SE;
weight_p = weight_row.pValue;
age_ci_all = coefCI(fit);
age_ci = age_ci_all(age_index, :);
age_lo = age_ci(1);
age_hi = age_ci(2);
% 图1的 age 和 weight 两行检验不同的斜率。age 的区间约4.42至7.36 mmHg，比较体重相同、日龄差1天的婴儿。
% 图5只看两个自变量。相关约0.1068，两个方向的辅助回归都有 R²＝r²，所以两项 VIF 都约1.012。
infant_r = corr(d.age, d.weight);
% 用日龄预测体重，读取辅助模型普通 R²，按 1/(1−R²) 求体重的 VIF。
infant_age_aux = fitlm(d, 'weight ~ age');
infant_age_aux_r_squared = infant_age_aux.Rsquared.Ordinary;
infant_vif = 1 / (1 - infant_age_aux_r_squared);
infant_r_squared = infant_r.^2;
infant_vif_formula = 1 / (1 - infant_r_squared);
age_row
weight_row
age_lo
age_hi
infant_r
infant_vif
infant_vif_formula

%% 问题10　年龄和身高相同，比较 BMI 时是否还要固定体重？
% 成人表来自 NHANES 2017–2018 教学子样本，1000人。age 用岁，weight 用 kg，height 用 cm。
% bmi 用 kg/m²，sbp 为第2、3次收缩压的平均值（mmHg）。查看 adult_head 的前6行，原表保留在 adult_raw。
adult_raw = readtable('adult_bp.csv');
adult_head = adult_raw(1:6, :);
adult_head
% ismissing 标记空缺值。any 沿第2维检查每行，取反后仅保留五项都完整的人。
adult_missing = ismissing(adult_raw);
missing_any = any(adult_missing, 2);
adult_ok = ~missing_any;
adult = adult_raw(adult_ok, :);
n_adult = height(adult);
n_adult
% 两次都用5列均完整的951人，无权重，仅用于演示。先拟合图6，再拟合图7，只有后者允许体重不同。
% 看 adult_full_summary 和 adult_reduced_summary 的 bmi 行。图6中系数约−0.509，图7约0.529。
adult_full = fitlm(adult, 'sbp ~ age + weight + bmi + height');
adult_reduced = fitlm(adult, 'sbp ~ age + bmi + height');
adult_full_summary = adult_full;
adult_reduced_summary = adult_reduced;
adult_full_summary
adult_reduced_summary
adult_full_coefficient_table = adult_full.Coefficients;
adult_reduced_coefficient_table = adult_reduced.Coefficients;
adult_full_names = adult_full.CoefficientNames;
adult_reduced_names = adult_reduced.CoefficientNames;
adult_full_bmi_index = strcmp(adult_full_names, 'bmi');
adult_reduced_bmi_index = strcmp(adult_reduced_names, 'bmi');
adult_full_bmi_row = adult_full_coefficient_table(adult_full_bmi_index, :);
adult_reduced_bmi_row = adult_reduced_coefficient_table(adult_reduced_bmi_index, :);
bmi_full_b = adult_full_bmi_row.Estimate;
bmi_full_se = adult_full_bmi_row.SE;
bmi_full_p = adult_full_bmi_row.pValue;
bmi_reduced_b = adult_reduced_bmi_row.Estimate;
bmi_reduced_se = adult_reduced_bmi_row.SE;
bmi_reduced_p = adult_reduced_bmi_row.pValue;
% 每次轮流把一个自变量放到左边，用其余自变量预测它。这里不再使用收缩压。
% 图6用另外三项预测 BMI，图7只用年龄和身高预测 BMI。
adult_full_bmi_aux = fitlm(adult, 'bmi ~ age + weight + height');
adult_full_weight_aux = fitlm(adult, 'weight ~ age + bmi + height');
adult_full_age_aux = fitlm(adult, 'age ~ weight + bmi + height');
adult_full_height_aux = fitlm(adult, 'height ~ age + weight + bmi');
adult_reduced_bmi_aux = fitlm(adult, 'bmi ~ age + height');
adult_reduced_age_aux = fitlm(adult, 'age ~ bmi + height');
adult_reduced_height_aux = fitlm(adult, 'height ~ age + bmi');
% Rsquared.Ordinary 是辅助回归的普通决定系数。对每个自变量分别换算。
adult_full_bmi_vif = 1 / (1 - adult_full_bmi_aux.Rsquared.Ordinary);
adult_full_weight_vif = 1 / (1 - adult_full_weight_aux.Rsquared.Ordinary);
adult_full_age_vif = 1 / (1 - adult_full_age_aux.Rsquared.Ordinary);
adult_full_height_vif = 1 / (1 - adult_full_height_aux.Rsquared.Ordinary);
adult_reduced_bmi_vif = 1 / (1 - adult_reduced_bmi_aux.Rsquared.Ordinary);
adult_reduced_age_vif = 1 / (1 - adult_reduced_age_aux.Rsquared.Ordinary);
adult_reduced_height_vif = 1 / (1 - adult_reduced_height_aux.Rsquared.Ordinary);
adult_full_vif = table(adult_full_age_vif, adult_full_weight_vif, ...
    adult_full_bmi_vif, adult_full_height_vif);
adult_reduced_vif = table(adult_reduced_age_vif, adult_reduced_bmi_vif, ...
    adult_reduced_height_vif);
% 先比较两份 VIF 表，再把 bmi 和 weight 对应的数值单独列出。
adult_full_vif
adult_reduced_vif
bmi_full_vif = adult_full_bmi_vif;
bmi_reduced_vif = adult_reduced_bmi_vif;
weight_full_vif = adult_full_weight_vif;
% 表3中，BMI 的标准误从约0.578降到0.069，VIF 从约69.93降到1.0003。
% 身高和体重固定时，几乎无法单独比较 BMI。保留哪些变量取决于研究问题，不能为了减小 P 值去掉一项。
bmi_full_b
bmi_full_se
bmi_full_p
bmi_full_vif
bmi_reduced_b
bmi_reduced_se
bmi_reduced_p
bmi_reduced_vif
weight_full_vif
