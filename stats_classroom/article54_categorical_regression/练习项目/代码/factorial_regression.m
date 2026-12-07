%% 统计课堂54：分类变量进入线性回归（UTF-8）
% 学习目标：0/1编码、截距/均数差、拟合值/残差、换参照及整体F与单项t。
% 数据：项目根目录data.csv，三组12人的装配用时（秒），为本篇讲解构造。
% 依赖：MATLAB及Statistics and Machine Learning Toolbox；文件编码UTF-8。
% 运行：Current Folder设为项目根目录，从第1节按顺序运行或Run；详见README。
% 输出：只在命令窗口显示原表、计算步骤与解释，不自动保存文件或作图。
% 按%%逐节运行或从任意Current Folder整文件运行；只显示结果，不保存文件、不作图。

%% 1. 读取数据：字段、组均数与样本量
this_file = mfilename('fullpath');
if isempty(this_file)
    % 命令窗口逐节运行时，先把Current Folder设为项目根目录。
    project_dir = pwd;
else
    % 整文件运行时，脚本位于项目根目录下的“代码”文件夹。
    project_dir = fileparts(fileparts(this_file));
end
d = readtable(fullfile(project_dir, 'data.csv'));
disp(d);
disp('字段：id=受试者编号；group=手柄型号；seconds=用时（秒）。');
if any(ismissing(d(:, {'id','group','seconds'})), 'all')
    error('id、group、seconds不能缺失。');
end
d.group = categorical(d.group, {'A','B','C'});
% findgroups给每人一个组编号，并返回与编号对应的组名。
[group_id, group_names] = findgroups(d.group);
% splitapply按组编号分别应用numel（计数）和mean（均数）。
group_sizes = splitapply(@numel, d.seconds, group_id);
group_means = splitapply(@mean, d.seconds, group_id);
disp('各组样本量与均数（均数由当前CSV计算）：');
disp(table(group_names, group_sizes, group_means, 'VariableNames', {'group','n','mean_seconds'}));

%% 2. 把三组写成两列0/1指示变量
% logical比较逐行判断组别；double将true/false显示成1/0。
d.I_B = double(d.group == 'B');
d.I_C = double(d.group == 'C');
disp('A为参照：I_B=是否B，I_C=是否C；A=(0,0)、B=(1,0)、C=(0,1)。');
% 冒号选所有行，花括号中的列名指定要展示的四列。
disp(d(:, {'id','group','I_B','I_C'}));

%% 3. A为参照：fitlm的截距和两个系数，以及逐人拟合值
% fitlm用普通最小二乘；Coefficients.Estimate是系数，predict给拟合值。
fit_A = fitlm(d, 'seconds ~ I_B + I_C');
disp(fit_A.Coefficients);
fitted_A = predict(fit_A, d);
residual_A = d.seconds - fitted_A;
disp(table(d.id, d.seconds, fitted_A, residual_A, 'VariableNames', {'id','observed','fitted','residual'}));
disp('这些系数的单位均为秒；拟合值是所属组的平均预测。');
% 取出A组观测；每个观测等权，逐元素平方后求和得到共同拟合值的SSE。
a_seconds = d.seconds(d.group == 'A');
a_mean = mean(a_seconds);
a_fit_mean = a_mean;
a_fit_plus1 = a_mean + 1;
sse_at_mean = sum((a_seconds - a_fit_mean).^2);
sse_at_plus1 = sum((a_seconds - a_fit_plus1).^2);
disp(table([a_fit_mean; a_fit_plus1], [sse_at_mean; sse_at_plus1], ...
    'VariableNames', {'common_fitted','residual_sse'}));
fprintf('A组均数处SSE最小；拟合值偏离均数1秒时，SSE增加A组人数×1²=%.10f。\n', sse_at_plus1-sse_at_mean);

%% 4. 换参照组：B及C为参照，核对预测和残差
% C参照的系数由当前数据计算，不把本例的−5、+1写成固定输出。
d.I_A = double(d.group == 'A');
fit_B = fitlm(d, 'seconds ~ I_A + I_C');
fit_C = fitlm(d, 'seconds ~ I_A + I_B');
disp('B参照系数（截距、A−B、C−B）：');
disp(fit_B.Coefficients);
disp('C参照系数（截距、A−C、B−C）：');
disp(fit_C.Coefficients);
fitted_B = predict(fit_B, d);
residual_B = d.seconds - fitted_B;
fprintf('A/B参照拟合值最大差：%.12g；残差最大差：%.12g\n', max(abs(fitted_A-fitted_B)), max(abs(residual_A-residual_B)));
disp('换参照只改变系数的比较对象，不改变每个人的预测和残差。');

% C参照也逐人核对；极小的差（如1e-14）来自计算舍入。
fitted_C = predict(fit_C, d);
residual_C = d.seconds - fitted_C;
fprintf('A/C参照拟合值最大差：%.12g；残差最大差：%.12g\n', max(abs(fitted_A-fitted_C)), max(abs(residual_A-residual_C)));

%% 5. 只含截距与三组模型：SSE、SSB、F与P
% NullModel给所有人一个共同均数；group模型为三组各估计一个均数。
fit_null = fitlm(d, 'seconds ~ 1');
fit_group = fitlm(d, 'seconds ~ group');
sse_null = fit_null.SSE; % SSE是残差平方和。
sse_group = fit_group.SSE;
df_model = fit_group.NumCoefficients - 1; % 相对null模型增加的参数数。
df_error = fit_group.DFE; % 完整模型误差自由度。
ssb = sse_null - sse_group;
mse = fit_group.MSE;
F_value = (ssb / df_model) / mse;
P_value = 1 - fcdf(F_value, df_model, df_error); % 1-CDF是F右尾P。
fprintf('共同均数模型SSE=%.10f；三组模型SSE=%.10f；SSB=%.10f\n', sse_null, sse_group, ssb);
fprintf('df=(%d,%d)；MSE=%.10f；F=%.10f；P=%.10g\n', df_model, df_error, mse, F_value, P_value);
fprintf('原生fitlm交叉核对：F=%.10f；P=%.10g\n', fit_group.ModelFitVsNullModel.Fstat, fit_group.ModelFitVsNullModel.Pvalue);
if P_value < 0.05
    disp('整体F按alpha=0.05拒绝三组均数全相等。');
else
    disp('整体F按alpha=0.05尚不足以拒绝三组均数全相等。');
end

%% 6. 指定C−B：均数差、SE、t、P与未调整95%CI
% tinv(0.975,df)是双侧alpha=0.05的正侧界值；区间未作多重比较调整。
% find返回该组在汇总表中的行号，用它取对应均数和人数。
idx_B = find(group_names == 'B');
idx_C = find(group_names == 'C');
diff_CB = group_means(idx_C) - group_means(idx_B);
n_B = group_sizes(idx_B);
n_C = group_sizes(idx_C);
se_CB = sqrt(mse * (1/n_B + 1/n_C));
t_CB = diff_CB / se_CB;
p_CB = 2 * tcdf(-abs(t_CB), df_error); % t分布对称，左尾P(T≤−|t|)乘2得到双侧P。
t_cut = tinv(0.975, df_error);
ci_CB = diff_CB + [-1, 1] * t_cut * se_CB;
fprintf('C−B=%.10f；SE=%.10f；t(%d)=%.10f；双侧P=%.10g\n', diff_CB, se_CB, df_error, t_CB, p_CB);
fprintf('未调整95%% CI=(%.10f, %.10f)\n', ci_CB(1), ci_CB(2));
if p_CB < 0.05
    disp('C−B按alpha=0.05有统计学证据不为0。');
else
    disp('C−B按alpha=0.05尚无充分证据不为0。');
end
