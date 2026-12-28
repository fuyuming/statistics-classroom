% 统计课堂73　体重的 VIF 最高，为什么最后留下了它？——共线性与解释变量的选择（MATLAB）
% 数据来自 NHANES 2017—2018 成人教学子样本（adult_bp.csv，UTF-8）。age 岁、weight kg、bmi kg/m^2、height cm、sbp mmHg。
% MATLAB 需要 Statistics and Machine Learning Toolbox。
% 把 Current Folder 设为练习项目。依次 Run Section，结果在工作区，图在图窗。
% 统一使用五列均完整的成人记录。按 %% 逐节运行。对象名保留每一步的中间结果。

%% 问题1　先固定分析样本，1000人中五列完整的有多少人？
adult_raw = readtable('adult_bp.csv');
% 1:6 取前6行，冒号保留所有列。
adult_head = adult_raw(1:6, :);
adult_head
adult_columns = adult_raw.Properties.VariableNames;
adult_units = table({'岁'; 'kg'; 'kg/m^2'; 'cm'; 'mmHg'}, ...
    'VariableNames', {'unit'}, 'RowNames', {'age'; 'weight'; 'bmi'; 'height'; 'sbp'});
% 任一项缺失就不进入这几个方程，原始表仍留在 adult_raw。
adult_missing = ismissing(adult_raw);
adult_present = ~adult_missing;
% 沿第2个维度逐行检查，五项都齐全时才返回 true。
adult_ok = all(adult_present, 2);
adult = adult_raw(adult_ok, {'age', 'weight', 'bmi', 'height', 'sbp'});
n_raw = height(adult_raw);
n_adult = height(adult);
adult_check = table(n_raw, n_adult);
adult_check
adult_columns
adult_units

%% 问题2　四个解释变量同时进入模型，哪些斜率的 VIF 较大？
full_fit = fitlm(adult, 'sbp ~ age + weight + bmi + height');
full_cf = full_fit.Coefficients;
full_ci = coefCI(full_fit, 0.05);
full_fit
full_cf
full_ci

% 先以体重为因变量示范一轮辅助回归，截距不作为待解释变量，右侧是其余三项。
weight_demo_fit = fitlm(adult, 'weight ~ age + bmi + height');
weight_demo_r2 = weight_demo_fit.Rsquared.Ordinary;
weight_demo_vif = 1 / (1 - weight_demo_r2);
weight_demo_fit
weight_demo_r2
weight_demo_vif

% 第1项为截距。每轮把一项当成响应，用其余解释变量做辅助回归。
full_names = full_fit.CoefficientNames;
full_vif_names = full_names(2:end)';
full_vif_values = zeros(4, 1);
% 以体重这一轮为例。把 weight 移到左侧，跳过截距，用加号连接其余列名。
% 花括号取出一个列名，圆括号保留一组列名。原来的 full_names 不变。
for column_index = 2:5
    predictor_names = full_names;
    predictor_names(column_index) = [];
    response_name = full_names{column_index};
    remaining = predictor_names(2:end);
    right_side = strjoin(remaining, ' + ');
    auxiliary_formula = [response_name ' ~ ' right_side];
    auxiliary_fit = fitlm(adult, auxiliary_formula);
    auxiliary_r2 = auxiliary_fit.Rsquared.Ordinary;
    % 第2列对应第1个解释变量，存结果时列号减1。
    full_vif_values(column_index - 1) = 1 / (1 - auxiliary_r2);
end
full_vif = table(full_vif_names, full_vif_values, ...
    'VariableNames', {'variable', 'VIF'});
full_vif
figure
scatter(1:4, full_vif_values, 'filled')
axes_vif = gca;
set(axes_vif, 'YScale', 'log')
xlim([0.6 4.4])
hold on
yline(5, '--', '5')
yline(10, '--', '10')
hold off
xticks(1:4)
xticklabels(full_vif_names)
ylabel('VIF (log scale)')
title('Collinearity')

%% 问题3　体重的 VIF 如何由辅助回归的 R^2 推出？
% 此处的因变量是体重。先求未被其余三项解释的比例，再取倒数。
% 沿用问题2已经拟合好的体重辅助回归。
weight_aux_fit = weight_demo_fit;
weight_mean = mean(adult.weight);
weight_dev = adult.weight - weight_mean;
weight_tss = sum(weight_dev.^2);
weight_resid = weight_aux_fit.Residuals.Raw;
weight_rss = sum(weight_resid.^2);
weight_r2 = 1 - weight_rss / weight_tss;
tolerance = 1 - weight_r2;
weight_vif = 1 / tolerance;
se_factor = sqrt(weight_vif);
weight_aux_result = table(weight_tss, weight_rss, weight_r2, tolerance, ...
    weight_vif, se_factor);
weight_aux_result

%% 问题4　从图1出发，只去掉身高或只去掉 BMI，哪一个能回答甲的问题？
% 这里年龄、体重和 BMI 都保留，只去掉身高。比较条件已改变，不能回答同身高问题。
fit_no_height = fitlm(adult, 'sbp ~ age + weight + bmi');
no_height_names = fit_no_height.CoefficientNames;
vif_no_height_names = no_height_names(2:end)';
vif_no_height_values = zeros(3, 1);
for column_index = 2:4
    predictor_names = no_height_names;
    predictor_names(column_index) = [];
    response_name = no_height_names{column_index};
    remaining = predictor_names(2:end);
    right_side = strjoin(remaining, ' + ');
    auxiliary_formula = [response_name ' ~ ' right_side];
    auxiliary_fit = fitlm(adult, auxiliary_formula);
    auxiliary_r2 = auxiliary_fit.Rsquared.Ordinary;
    vif_no_height_values(column_index - 1) = 1 / (1 - auxiliary_r2);
end
vif_no_height = table(vif_no_height_names, vif_no_height_values, ...
    'VariableNames', {'variable', 'VIF'});
fit_no_height
vif_no_height
% 图4中体重、BMI 的 VIF 都约为4.79。此时解释体重斜率要固定年龄和 BMI，身高可不同。

% 图5回到原来的四项方程，只去掉 BMI。按变量名读出体重的斜率、区间和 VIF。
fit_weight = fitlm(adult, 'sbp ~ age + weight + height');
cf_weight = fit_weight.Coefficients;
weight_ci = coefCI(fit_weight, 0.05);
weight_names = fit_weight.CoefficientNames;
vif_weight_names = weight_names(2:end)';
vif_weight_values = zeros(3, 1);
for column_index = 2:4
    predictor_names = weight_names;
    predictor_names(column_index) = [];
    response_name = weight_names{column_index};
    remaining = predictor_names(2:end);
    right_side = strjoin(remaining, ' + ');
    auxiliary_formula = [response_name ' ~ ' right_side];
    auxiliary_fit = fitlm(adult, auxiliary_formula);
    auxiliary_r2 = auxiliary_fit.Rsquared.Ordinary;
    vif_weight_values(column_index - 1) = 1 / (1 - auxiliary_r2);
end
vif_weight = table(vif_weight_names, vif_weight_values, ...
    'VariableNames', {'variable', 'VIF'});
weight_index = strcmp(weight_names, 'weight');
weight_slope = cf_weight.Estimate(weight_index);
diff10 = 10 * weight_slope;
ci10 = 10 * weight_ci(weight_index, :);
fit_weight
cf_weight
vif_weight
diff10
ci10

%% 问题5　同年龄、同身高时比较 BMI，结果怎样改变？
% 乙要估计 BMI 的系数，允许体重随 BMI 变化。
fit_bmi = fitlm(adult, 'sbp ~ age + bmi + height');
cf_bmi = fit_bmi.Coefficients;
bmi_ci = coefCI(fit_bmi, 0.05);
bmi_names = fit_bmi.CoefficientNames;
vif_bmi_names = bmi_names(2:end)';
vif_bmi_values = zeros(3, 1);
for column_index = 2:4
    predictor_names = bmi_names;
    predictor_names(column_index) = [];
    response_name = bmi_names{column_index};
    remaining = predictor_names(2:end);
    right_side = strjoin(remaining, ' + ');
    auxiliary_formula = [response_name ' ~ ' right_side];
    auxiliary_fit = fitlm(adult, auxiliary_formula);
    auxiliary_r2 = auxiliary_fit.Rsquared.Ordinary;
    vif_bmi_values(column_index - 1) = 1 / (1 - auxiliary_r2);
end
vif_bmi = table(vif_bmi_names, vif_bmi_values, ...
    'VariableNames', {'variable', 'VIF'});
bmi_index = strcmp(bmi_names, 'bmi');
bmi_slope = cf_bmi.Estimate(bmi_index);
diff_bmi = bmi_slope;
ci_bmi = bmi_ci(bmi_index, :);
fit_bmi
cf_bmi
vif_bmi
diff_bmi
ci_bmi

%% 问题6　同一组比较，三个方程各估计多少？
% 只改本节的身高，观察10公斤对应的 BMI 差怎样变化。
height_m = 1.70;
delta_bmi = 10 / (height_m^2);
full_names = full_fit.CoefficientNames;
full_weight_index = strcmp(full_names, 'weight');
full_bmi_index = strcmp(full_names, 'bmi');
full_weight = full_cf.Estimate(full_weight_index);
full_bmi = full_cf.Estimate(full_bmi_index);
% 这里的两个系数都必须取自问题2的完整方程。
weight_part = 10 * full_weight;
bmi_part = delta_bmi * full_bmi;
via_full = weight_part + bmi_part;
via_weight = diff10;
via_bmi = delta_bmi * diff_bmi;
comparison_height = table(height_m, delta_bmi, full_weight, full_bmi, ...
    weight_part, bmi_part, via_full, via_weight, via_bmi);
comparison_height
% 把 height_m 改为1.60，再单独运行本节。

%% 问题7　前向、后向和双向筛选分别比较哪些模型？
% base 只含年龄、身高。weight 和 bmi 分别再加一项，full 两项都加。
base_fit = fitlm(adult, 'sbp ~ age + height');
labels = ["base"; "weight"; "bmi"; "full"];
rss = [base_fit.SSE; fit_weight.SSE; fit_bmi.SSE; full_fit.SSE];
% p 包括截距。与 R 的 step 一样，去掉各模型共同的常数。
p = [3; 4; 4; 5];
log_mse = log(rss / n_adult);
aic_values = n_adult * log_mse + 2 * p;
aic_table = table(labels, rss, p, aic_values);
aic_table

% 先示范前向第一轮，第1行是 base，第2、3行分别加入 weight、bmi 的候选。
forward_first = aic_table([1 2 3], :);
forward_first

% 每一行对应一个模型，按编号列出下一步允许比较的模型。
% 例如前向从1可以去2或3，到了2或3只能去4，到了4不能再加。
add = {[2 3], 4, 4, []};
drop = {[], 1, 1, [2 3]};
either = {[2 3], [1 4], [1 4], [2 3]};
moves = {add, drop, either};
starts = [1 4 1];
methods_used = ["forward"; "backward"; "both"];
paths = cell(3, 1);
choices = cell(3, 1);
% 外层 j 依次代表前向、后向、双向。内层每走一步，先把本轮的候选表存入 rounds。
for j = 1:3
    here = starts(j);
    direction_moves = moves{j};
    trail = labels(here);
    rounds = {};
    while true
        % 第一行是保持现状，等同 R 中的 <none>。其余是供比较的候选项。
        rows = [here direction_moves{here}];
        options = aic_table(rows, :);
        rounds{end+1} = options;
        % index 是本轮表中的行号，rows(index) 才是四行总表中的行号。
        % 如果连最小值都没有降低 AIC，break 结束这一种走法。
        [lowest, index] = min(options.aic_values);
        if lowest >= aic_values(here)
            break
        end
        here = rows(index);
        trail(end+1) = labels(here);
    end
    paths{j} = trail;
    choices{j} = rounds;
end
% choices 记录全部候选，paths 只列实际走过的模型。
paths_table = table(methods_used, paths);
% 查看每一轮实际参与比较的模型。逐轮打开表格，再看实际选中的模型。
for j = 1:3
    direction_name = methods_used(j);
    direction_name
    rounds = choices{j};
    round_count = numel(rounds);
    for i = 1:round_count
        round_table = rounds{i};
        round_table
    end
    chosen_path = paths{j};
    chosen_path
end
