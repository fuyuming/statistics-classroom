%% 统计课堂54：分类变量进入线性回归（UTF-8）
% 四种孔结构设计、20个独立试件；来源为课堂改编的支架CSV，单位是MPa。
% 把项目根目录设为Current Folder，从第1节按顺序运行；也可Run整文件。
% 依赖MATLAB及Statistics and Machine Learning Toolbox；只打印结果、不保存文件。
this_file = mfilename('fullpath');
if isempty(this_file)
    project_dir = pwd; % 在编辑器逐节运行时，用README指定的项目根目录。
else
    project_dir = fileparts(fileparts(this_file));
end

%% 1. 读取共享CSV：字段、组均数与样本量
d = readtable(fullfile(project_dir, 'data.csv')); % 读取共享CSV。
% height取总行数；(1:height(d))'生成从1开始的列向量行号。
d.id = (1:height(d))';
disp(d);
disp('字段：group=孔结构设计；modulus=有效压缩模量（MPa）；id=CSV行号。');
if any(ismissing(d(:, {'group','modulus'})), 'all')
    error('group、modulus不能缺失。');
end
d.group = categorical(d.group, {'A1','A2','A3','A4'});
% findgroups返回各行所属组编号及组名；splitapply按组计数、求均数。
[group_id, group_names] = findgroups(d.group);
group_sizes = splitapply(@numel, d.modulus, group_id);
group_means = splitapply(@mean, d.modulus, group_id);
disp(table(group_names, group_sizes, group_means, 'VariableNames', {'group','n','mean_modulus'}));

%% 2. 显式建立三列0/1指示变量（A1为参照）
% 比较先得到逻辑值，double把真/假转为1/0。
d.I_A2 = double(d.group == 'A2');
d.I_A3 = double(d.group == 'A3');
d.I_A4 = double(d.group == 'A4');
disp('A1为参照：I_A2、I_A3、I_A4分别表示是否属于对应设计；每行只有一个1或全为0。');
disp(d(:, {'id','group','I_A2','I_A3','I_A4'}));

%% 3. A1为参照：fitlm系数、逐件拟合值/残差与OLS小演示
% ~左边是模量，右边三列共同表示类别；fitlm默认包含截距。
fit_A1 = fitlm(d, 'modulus ~ I_A2 + I_A3 + I_A4'); % fitlm返回线性模型对象。
disp('Coefficients.Estimate是系数；predict给拟合值；观测减拟合值是残差，单位均为MPa。');
disp(fit_A1.Coefficients);
fitted_A1 = predict(fit_A1, d);
residual_A1 = d.modulus - fitted_A1;
disp(table(d.id, d.modulus, fitted_A1, residual_A1, 'VariableNames', {'id','observed','fitted','residual'}));
% OLS让每个观测等权；逐元素平方后求和比较两个共同拟合值。
% 括号中的条件筛选A1行；.^2逐元素平方，sum求和。
a1_values = d.modulus(d.group == 'A1');
a1_mean = mean(a1_values);
a1_fit_mean = a1_mean;
a1_fit_plus1 = a1_mean + 1;
sse_at_mean = sum((a1_values - a1_fit_mean).^2);
sse_at_plus1 = sum((a1_values - a1_fit_plus1).^2);
disp(table([a1_fit_mean; a1_fit_plus1], [sse_at_mean; sse_at_plus1], 'VariableNames', {'common_fitted','residual_sse'}));
fprintf('A1均数处SSE最小；上移1 MPa时SSE增加A1人数×1²=%.10f。\n', sse_at_plus1-sse_at_mean);

%% 4. 改A2及A4参照：三组差值与预测/残差核对
d.I_A1 = double(d.group == 'A1');
fit_A2 = fitlm(d, 'modulus ~ I_A1 + I_A3 + I_A4');
fit_A4 = fitlm(d, 'modulus ~ I_A1 + I_A2 + I_A3');
disp('A2参照（截距、A1−A2、A3−A2、A4−A2）：');
disp(fit_A2.Coefficients);
disp('A4参照（截距、A1−A4、A2−A4、A3−A4）：');
disp(fit_A4.Coefficients);
fitted_A2 = predict(fit_A2, d);
fitted_A4 = predict(fit_A4, d);
residual_A2 = d.modulus - fitted_A2;
residual_A4 = d.modulus - fitted_A4;
fprintf('A1/A2参照拟合值最大差：%.12g；残差最大差：%.12g\n', max(abs(fitted_A1-fitted_A2)), max(abs(residual_A1-residual_A2)));
fprintf('A1/A4参照拟合值最大差：%.12g；残差最大差：%.12g\n', max(abs(fitted_A1-fitted_A4)), max(abs(residual_A1-residual_A4)));

%% 5. 只含截距与四组模型：SSE、SSB、F与P
fit_null = fitlm(d, 'modulus ~ 1');
fit_group = fitlm(d, 'modulus ~ group');
sse_null = fit_null.SSE; % SSE是残差平方和，单位MPa²。
sse_group = fit_group.SSE;
df_model = fit_group.NumCoefficients - 1;
df_error = fit_group.DFE;
ssb = sse_null - sse_group;
mse = fit_group.MSE; % 误差均方，单位MPa²。
F_value = (ssb / df_model) / mse;
P_value = 1 - fcdf(F_value, df_model, df_error); % 1-CDF是F右尾。
fprintf('SST（共同均数模型SSE）=%.10f；四组模型SSE=%.10f；SSB=%.10f（单位均为MPa²）\n', sse_null, sse_group, ssb);
fprintf('df=(%d,%d)；MSE=%.10f；F=%.10f；P=%.12g\n', df_model, df_error, mse, F_value, P_value);
fprintf('原生fitlm交叉核对：F=%.10f；P=%.12g\n', fit_group.ModelFitVsNullModel.Fstat, fit_group.ModelFitVsNullModel.Pvalue);
if P_value < 0.05
    disp('整体F按alpha=0.05拒绝四组均数全相等。');
else
    disp('整体F按alpha=0.05尚不足以拒绝四组均数全相等。');
end

%% 6. 指定A3−A2：SE、t、P与未调整95%CI
% find找到组名对应的位置，随后按位置取该组均数和样本量。
idx_A2 = find(group_names == 'A2');
idx_A3 = find(group_names == 'A3');
diff_32 = group_means(idx_A3) - group_means(idx_A2);
n_A2 = group_sizes(idx_A2);
n_A3 = group_sizes(idx_A3);
se_32 = sqrt(mse * (1/n_A2 + 1/n_A3));
t_32 = diff_32 / se_32;
p_32 = 2 * tcdf(-abs(t_32), df_error); % tcdf取负绝对t左侧的尾概率；对称分布乘2得到双侧P。
% 双侧alpha=0.05，两尾各0.025；tinv返回累计概率0.975处的正侧界值。
t_cut = tinv(0.975, df_error); % 双侧0.05区间的正侧分位点。
ci_32 = diff_32 + [-1, 1] * t_cut * se_32;
fprintf('A3−A2=%.10f MPa；SE=%.10f MPa；t(%d)=%.10f；双侧P=%.12g\n', diff_32, se_32, df_error, t_32, p_32);
fprintf('未调整95%% CI=(%.10f, %.10f) MPa\n', ci_32(1), ci_32(2));
if p_32 < 0.05
    disp('A3−A2按alpha=0.05有统计学证据不为0。');
else
    disp('A3−A2按alpha=0.05尚无充分证据不为0。');
end
