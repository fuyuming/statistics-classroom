%% 统计课堂55：球形性与 Greenhouse–Geisser 校正
% 来源：颜艳、王彤《医学统计学》第5版例8-9；原题采用Friedman检验。
% 本练习借用同一张8人×4声音条件表，演示重复测量方差分析、球形性与GG。
% 把本目录设为MATLAB Current Folder，按第1—7节依次运行；仅打印结果，不写文件。

%% 1. 读取原始数据：每行是同一受试者的四个声音条件
csv_path = fullfile(pwd, '数据', '四种声音条件反应率.csv');
if ~isfile(csv_path)
    script_dir = fileparts(mfilename('fullpath'));
    project_dir = fileparts(script_dir);
    csv_path = fullfile(project_dir, '数据', '四种声音条件反应率.csv');
end
T = readtable(csv_path, 'TextType', 'string');
cond = {'A', 'B', 'C', 'D'};
disp('原始数据（每行=1名受试者；反应率单位：%）：');
disp(T);
if ~isequal(string(T.Properties.VariableNames), ["subject", "A", "B", "C", "D"])
    error('数据必须包含subject、A、B、C、D。');
end
y = T{:, 2:5};
[n, k] = size(y);
d = k - 1;
alpha = 0.05;
tol = 1e-10;
fprintf('字段：subject,A,B,C,D；n=%d人，k=%d条件，普通效应df=(%d,%d)\n', n, k, d, d * (n - 1));

%% 2. 条件均数、个人均数、平方和与原生重复测量函数
condition_mean = mean(y, 1);
subject_mean = mean(y, 2);
grand_mean = mean(y, 'all');
disp('条件均数：');
disp(array2table(condition_mean, 'VariableNames', cond));
fprintf('前3名个人均数：\n');
disp(subject_mean(1:min(3, n)));
ss_total = sum((y - grand_mean).^2, 'all');
ss_condition = n * sum((condition_mean - grand_mean).^2);
ss_subject = k * sum((subject_mean - grand_mean).^2);
ss_error = ss_total - ss_condition - ss_subject;
df_condition = d;
df_error = d * (n - 1);
F = (ss_condition / df_condition) / (ss_error / df_error);
% upper指定右尾：P(F参照值大于本次观察F)。
P = fcdf(F, df_condition, df_error, 'upper');
ss_table = table(["声音条件"; "受试者"; "剩余误差"], ...
    [ss_condition; ss_subject; ss_error], [df_condition; n-1; df_error], ...
    [ss_condition/df_condition; ss_subject/(n-1); ss_error/df_error], ...
    'VariableNames', {'source','SS','df','MS'});
disp('正文表2的SS、df、MS：');
disp(ss_table);
wide = array2table(y, 'VariableNames', cond);
within = table(categorical(cond'), 'VariableNames', {'condition'});
% A-D是同一人四个条件列；~1表示没有额外的人间分组或协变量。
% WithinDesign把四列对应到同一个人内因素condition的四个水平。
fit = fitrm(wide, 'A-D ~ 1', 'WithinDesign', within);
ran = ranova(fit, 'WithinModel', 'condition');
% 按行名称定位condition效应；后面取该行的F、pValue和pValueGG。
row = strcmp(ran.Properties.RowNames, '(Intercept):condition');
fprintf('SS_total=%.10f；SS_condition=%.10f；SS_subject=%.10f；SS_error=%.10f\n', ss_total, ss_condition, ss_subject, ss_error);
fprintf('手算F=%.10f；P=%.10g；ranova F=%.10f；P=%.10g\n', F, P, ran.F(row), ran.pValue(row));
assert(abs(F - ran.F(row)) < tol);
assert(abs(P - ran.pValue(row)) < tol);

%% 3. 六对同人差值与协方差：球形性比较差值方差
disp('各条件样本方差（var使用n-1分母）：');
disp(array2table(var(y, 0, 1), 'VariableNames', cond));
disp('六对同人差值样本方差：');
% i<j对应A-B、A-C、A-D、B-C、B-D、C-D六个配对。
for i = 1:(k - 1)
    for j = (i + 1):k
        difference = y(:, j) - y(:, i);
        fprintf('  %s-%s（列%d-列%d）：var=%.10f\n', cond{j}, cond{i}, j, i, var(difference, 0));
    end
end
C_AB = cov(y(:, 1), y(:, 2));
% cov返回2×2表，(1,2)取A与B的交叉格，而非整个矩阵。
fprintf('cov(A,B)（样本协方差，n-1分母）=%.10f\n', C_AB(1, 2));

%% 4. 去个人均值，得到V=cov(z)，再算GG epsilon
% subject_mean是n×1列向量，向四列扩展，每个人的四个数减去同一个均数。
z = y - subject_mean;
% cov默认使用n-1分母；行和为0会产生一个接近0的特征值。
V = cov(z);
trace_V = trace(V);
sum_V2 = sum(V.^2, 'all');
epsilon_GG = trace_V^2 / (d * sum_V2);
df1_GG = epsilon_GG * df_condition;
df2_GG = epsilon_GG * df_error;
P_GG = fcdf(F, df1_GG, df2_GG, 'upper');
disp('z前3行：');
disp(z(1:min(3, n), :));
disp('V=cov(z)：');
disp(V);
fprintf('trace(V)=%.12f；sum(V^2)=%.12f\n', trace_V, sum_V2);
fprintf('epsilon_GG=%.10f；GG df=(%.10f,%.10f)；P_GG=%.10g\n', epsilon_GG, df1_GG, df2_GG, P_GG);

%% 5. 两个df同乘epsilon；Mauchly一阶/二阶口径与标准函数
% eig取出方向方差，排列先后不影响合计；近零阈值与检验水准alpha无关。
eigenvalues = eig(V);
positive = eigenvalues(eigenvalues > 1e-10);
W = prod(positive) / mean(positive)^d;
rho = 1 - (2 * d^2 + d + 2) / (6 * d * (n - 1));
chi = -(n - 1) * rho * log(W);
df_mauchly = d * (d + 1) / 2 - 1;
P_mauchly_1 = chi2cdf(chi, df_mauchly, 'upper');
w2 = (d + 2) * (d - 1) * (d - 2) * (2 * d^3 + 6 * d^2 + 3 * k + 2);
w2 = w2 / (288 * ((n - 1) * d * rho)^2);
P_mauchly_2 = P_mauchly_1 + w2 * (chi2cdf(chi, df_mauchly + 4, 'upper') - P_mauchly_1);
standard_eps = epsilon(fit);
standard_mauchly = mauchly(fit);
fprintf('Mauchly W=%.10f；chi²=%.10f；df=%d\n', W, chi, df_mauchly);
fprintf('一阶近似P（MATLAB口径）=%.10g；二阶近似P（R口径）=%.10g\n', P_mauchly_1, P_mauchly_2);
fprintf('MATLAB epsilon(fit)=%.10f；mauchly W=%.10f；P=%.10g\n', standard_eps.GreenhouseGeisser(1), standard_mauchly.W(1), standard_mauchly.pValue(1));
disp('两种P是同一检验的不同近似，不应强行要求数值相同。');
assert(abs(ran.pValueGG(row) - P_GG) < tol);
assert(abs(standard_eps.GreenhouseGeisser(1) - epsilon_GG) < tol);
assert(abs(standard_mauchly.W(1) - W) < tol);
assert(abs(standard_mauchly.pValue(1) - P_mauchly_1) < tol);

%% 6. 方向方差：特征值与有效自由度nu
nu = sum(positive)^2 / sum(positive.^2);
disp('三个正特征值（方向方差；已排除近零特征值）：');
disp(positive');
fprintf('nu=(sum(lambda))^2/sum(lambda^2)=%.10f；3*epsilon_GG=%.10f；一致=%d\n', nu, d * epsilon_GG, abs(nu - d * epsilon_GG) < tol);

%% 7. 教学变式：只反转D列，均值/方差不变但配对结构改变
reverse = y;
reverse(:, 4) = flipud(y(:, 4));

% 比较同一条件对在反转前后的样本方差；两次都在受试者内作差。
disp('六对差值方差（原表 -> 反转D）：');
for i = 1:(k - 1)
    for j = (i + 1):k
        before_diff = y(:, j) - y(:, i);
        after_diff = reverse(:, j) - reverse(:, i);
        fprintf('  %s-%s: %.10f -> %.10f\n', cond{j}, cond{i}, var(before_diff, 0), var(after_diff, 0));
    end
end

reverse_subject_mean = mean(reverse, 2);
reverse_condition_mean = mean(reverse, 1);
reverse_grand_mean = mean(reverse, 'all');
reverse_ss_condition = n * sum((reverse_condition_mean - reverse_grand_mean).^2);
reverse_ss_subject = k * sum((reverse_subject_mean - reverse_grand_mean).^2);
reverse_ss_error = sum((reverse - reverse_grand_mean).^2, 'all') - reverse_ss_condition - reverse_ss_subject;
reverse_F = (reverse_ss_condition / d) / (reverse_ss_error / df_error);
reverse_z = reverse - reverse_subject_mean;
reverse_V = cov(reverse_z);
reverse_epsilon = trace(reverse_V)^2 / (d * sum(reverse_V.^2, 'all'));
reverse_P_GG = fcdf(reverse_F, reverse_epsilon * d, reverse_epsilon * df_error, 'upper');
same_mean = all(abs(condition_mean - reverse_condition_mean) < tol);
same_variance = all(abs(var(y, 0, 1) - var(reverse, 0, 1)) < tol);
fprintf('原表与反转D列的均数一致=%d；样本方差一致=%d\n', same_mean, same_variance);
fprintf('reverse_D：F=%.10f；epsilon_GG=%.10f；GG df=(%.10f,%.10f)；P_GG=%.10g\n', reverse_F, reverse_epsilon, reverse_epsilon * d, reverse_epsilon * df_error, reverse_P_GG);
fprintf('alpha=%.2f时原表拒绝均值相等=%d；reverse_D拒绝均值相等=%d\n', alpha, P_GG < alpha, reverse_P_GG < alpha);

if P_GG < alpha
    disp('原表GG整体检验：在指定alpha下拒绝四个总体均数相等的原假设。');
else
    disp('原表GG整体检验：在指定alpha下尚无充分证据拒绝四个总体均数相等。');
end
disp('整体检验考察四个均数是否全相同；具体条件对需要另作配对比较。');
