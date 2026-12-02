%% 1. 读取教学设例
% 打开项目根目录或本文件后逐节运行。每人一个完整28天二元结局。
script_path = mfilename('fullpath');
if isempty(script_path)
    project = pwd;
else
    project = fileparts(fileparts(script_path));
end
input_path = fullfile(project, '数据', '共享教学数据.csv');
dat = readtable(input_path);
disp(dat);
n = dat.n(1);
x = dat.x(1);
a0 = dat.prior_a(1);
b0 = dat.prior_b(1);
target = dat.target(1);
future_n = dat.future_n(1);
assert(n > 0 && n == floor(n));
assert(x >= 0 && x <= n && x == floor(x));
assert(a0 > 0 && b0 > 0 && target >= 0 && target <= 1);
assert(future_n >= 0 && future_n == floor(future_n));
out = fullfile(project, '运行结果', 'MATLAB');
if ~exist(out, 'dir')
    mkdir(out);
end

%% 2. 贝叶斯公式：先验与似然形成后验
coin = readtable(fullfile(project, '数据', '硬币更新.csv'));
assert(abs(sum(coin.prior) - 1) < 1e-10);
% binopdf给出在每个候选正面概率下，观察到当前结果的概率。
coin.likelihood = binopdf(coin.heads, coin.tosses, coin.p_heads);
coin.weight = coin.prior .* coin.likelihood;
% 对全部候选解释的联合权重求和，再归一化。
coin_evidence = sum(coin.weight);
coin.posterior = coin.weight ./ coin_evidence;
writetable(coin, fullfile(out, 'coin_update.csv'));
fprintf('硬币更新的数据概率P(D)=%.6f\n', coin_evidence);
disp(coin);

%% 3. Beta密度高度与区间概率
% betapdf返回密度；两个betacdf之差返回区间面积，二者含义不同。
beta22_density_half = betapdf(0.5, 2, 2);
beta22_middle = betacdf(0.6, 2, 2) - betacdf(0.4, 2, 2);
beta22_variance = 2 * 2 / ((2 + 2)^2 * (2 + 2 + 1));
fprintf('Beta(2,2)：p=.5密度 %.6f，.4到.6概率 %.6f，方差 %.6f\n', ...
    beta22_density_half, beta22_middle, beta22_variance);

%% 3b. Gamma/Beta函数与 d/p/q/r：逐项计算并导出核对表
% gamma和beta给函数值；B(2,2)用Gamma函数比值核对。
gamma2 = gamma(2);
gamma4 = gamma(4);
beta22 = beta(2, 2);
beta22_gamma_ratio = gamma(2) * gamma(2) / gamma(4);
gamma_density_x1 = gampdf(1, 2, 1);
beta_density_half = betapdf(0.5, 2, 2);
beta_cdf_04 = betacdf(0.4, 2, 2);
beta_cdf_06 = betacdf(0.6, 2, 2);
beta_interval_04_06 = beta_cdf_06 - beta_cdf_04;
beta_q975 = betainv(0.975, 2, 2);
beta_cdf_q975 = betacdf(beta_q975, 2, 2);
distribution_functions = table( ...
    ["Gamma_2"; "Gamma_4"; "Beta_2_2"; "Beta_2_2_gamma_ratio"; ...
    "Gamma_density_shape2_rate1_x1"; "Beta_density_2_2_x0.5"; ...
    "Beta_cdf_2_2_x0.4"; "Beta_cdf_2_2_x0.6"; ...
    "Beta_interval_2_2_0.4_0.6"; "Beta_q_2_2_0.975"; ...
    "Beta_cdf_at_q_2_2_0.975"], ...
    [gamma2; gamma4; beta22; beta22_gamma_ratio; gamma_density_x1; ...
    beta_density_half; beta_cdf_04; beta_cdf_06; beta_interval_04_06; ...
    beta_q975; beta_cdf_q975], ...
    'VariableNames', {'metric', 'value'});
writetable(distribution_functions, fullfile(out, 'distribution_functions.csv'));
rng(20261201);
beta_random5 = table((1:5)', betarnd(2, 2, 5, 1), ...
    'VariableNames', {'draw', 'value'});
writetable(beta_random5, fullfile(out, 'beta_random5.csv'));
disp('Gamma/Beta函数、密度、累计概率与分位点：');
disp(distribution_functions);
disp('从Beta(2,2)生成的5个值：');
disp(beta_random5);

%% 4. 后验更新和先验对照
% 每行给一套先验；循环逐行使用同一公式，保存可比较的结果。
prior_shapes = [a0, b0; 8, 12];
summary = table(strings(0,1), strings(0,1), zeros(0,1), ...
    'VariableNames', {'scenario', 'metric', 'value'});
posterior_metrics = ["posterior_a"; "posterior_b"; "posterior_mean"; ...
    "posterior_mode"; "posterior_sd"; "credible_025"; "credible_975"; ...
    "P_p_gt_target"; "P_p_gt_0.5"];
for prior_index = 1:size(prior_shapes, 1)
    prior_a = prior_shapes(prior_index, 1);
    prior_b = prior_shapes(prior_index, 2);
    a = prior_a + x;
    b = prior_b + n - x;
    mean_p = a / (a + b);
    variance_p = a * b / ((a + b)^2 * (a + b + 1));
    mode_p = NaN;
    if a > 1 && b > 1
        mode_p = (a - 1) / (a + b - 2);
    elseif a <= 1 && b > 1
        mode_p = 0;
    elseif a > 1 && b <= 1
        mode_p = 1;
    end
    % betainv把累计概率转成参数横轴上的分位点。
    credible = betainv([0.025; 0.975], a, b);
    % 'upper'直接算右尾，减少1减接近1的数产生的消减误差。
    above_target = betacdf(target, a, b, 'upper');
    above_half = betacdf(0.5, a, b, 'upper');
    label = "Beta(" + prior_a + "," + prior_b + ")";
    values = [a; b; mean_p; mode_p; sqrt(variance_p); credible; above_target; above_half];
    current = table(repmat(label, 9, 1), posterior_metrics, values, ...
        'VariableNames', {'scenario', 'metric', 'value'});
    summary = [summary; current];
end
baseline_label = "Beta(" + a0 + "," + b0 + ")";

%% 5. Wald区间与似然比
phat = x / n;
estimated_se = sqrt(phat * (1 - phat) / n);
z = norminv(0.975);
wald_values = [phat; phat - z * estimated_se; phat + z * estimated_se];
wald = table(repmat("Wald", 3, 1), ["estimate"; "ci_025"; "ci_975"], ...
    wald_values, 'VariableNames', {'scenario', 'metric', 'value'});
log_likelihood_ratio = x * log(0.4 / 0.6) + (n - x) * log(0.6 / 0.4);
likelihood = table("Likelihood", "L_0.4_over_L_0.6", exp(log_likelihood_ratio), ...
    'VariableNames', {'scenario', 'metric', 'value'});
summary = [summary; wald; likelihood];

%% 6. 完整后验预测与整数分位点
% 恢复主分析后验，避免将上一节对照先验误用于预测。
a = a0 + x;
b = b0 + n - x;
k = (0:future_n)';
% gammaln给阶乘的对数；betaln给Beta归一化常数的对数。
log_choose = gammaln(future_n + 1) - gammaln(k + 1) - gammaln(future_n - k + 1);
log_pmf = log_choose + betaln(k + a, future_n - k + b) - betaln(a, b);
pmf = exp(log_pmf);
assert(abs(sum(pmf) - 1) < 1e-8);
cdf = cumsum(pmf);
% 累计概率首次达到0.025/0.975时，对应整数就是分位点。
q025 = k(find(cdf >= 0.025, 1));
q975 = k(find(cdf >= 0.975, 1));
interval_mass = sum(pmf(k >= q025 & k <= q975));
predictive_mean = sum(k .* pmf);
future_tail = sum(pmf(k >= 10));
metrics = ["predictive_mean"; "predictive_q025"; "predictive_q975"; ...
    "predictive_interval_mass"; "P_Y_ge_10"; "predictive_sum"];
values = [predictive_mean; q025; q975; interval_mass; future_tail; sum(pmf)];
prediction = table(repmat(baseline_label, 6, 1), metrics, values, ...
    'VariableNames', {'scenario', 'metric', 'value'});
% 插件法把p固定为样本率，使用普通二项分布的分位点。
plugin = table(repmat("Plugin_Binomial", 2, 1), ["q025"; "q975"], ...
    binoinv([0.025; 0.975], future_n, phat), ...
    'VariableNames', {'scenario', 'metric', 'value'});
illustration = table(repmat("Beta_illustration", 3, 1), ...
    ["density_at_half_2_2"; "P_0.4_to_0.6_2_2"; "variance_2_2"], ...
    [beta22_density_half; beta22_middle; beta22_variance], ...
    'VariableNames', {'scenario', 'metric', 'value'});
summary = [summary; prediction; plugin; illustration];
predictive = table(k, pmf, repmat(baseline_label, future_n + 1, 1), ...
    'VariableNames', {'k', 'probability', 'scenario'});
writetable(summary, fullfile(out, 'summary.csv'));
writetable(predictive, fullfile(out, 'predictive.csv'));
disp(summary);
fprintf('预测区间%d至%d包含端点，实际预测概率 %.10f\n', q025, q975, interval_mass);
fprintf('MATLAB %s\n', version);
