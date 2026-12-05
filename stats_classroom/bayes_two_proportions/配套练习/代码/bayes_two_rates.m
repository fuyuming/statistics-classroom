% 目标：比较两组独立28天缓解率；输入在数据/，CSV输出在运行结果/MATLAB。
% 依赖Statistics and Machine Learning Toolbox；图保存到运行结果/MATLAB/图。
%% 1. 读取同一份数据与分析设置
project = pwd;
script_path = mfilename('fullpath');
if ~isempty(script_path)
    candidate = fileparts(fileparts(script_path));
    if isfile(fullfile(candidate, '数据', '两组教学数据.csv'))
        project = candidate;
    end
end
if ~isfile(fullfile(project, '数据', '两组教学数据.csv'))
    project = fileparts(project);
end
d = readtable(fullfile(project, '数据', '两组教学数据.csv'), 'TextType', 'string');
s = readtable(fullfile(project, '数据', '分析设置.csv'));
s = s(1, :);
assert(height(d) == 2 && isequal(sort(d.group), ["A"; "B"]));
assert(all(isfinite(d{:, 2:end}), 'all'));
assert(all(d.n > 0 & d.n == floor(d.n) & d.x == floor(d.x)));
assert(all(d.x >= 0 & d.x <= d.n & d.prior_a > 0 & d.prior_b > 0));
S = s.n_draws;
seed = s.seed;
margin = s.margin;
level = s.credible_level;
null_a = s.null_prior_a;
null_b = s.null_prior_b;
prior_prob_H1 = s.prior_prob_H1;
assert(S > 0 && S == floor(S) && margin > 0 && margin < 1 && level > 0 && level < 1);
assert(null_a > 0 && null_b > 0 && prior_prob_H1 > 0 && prior_prob_H1 < 1);
assert(ceil(level * S) < S, '抽样次数太小，无法构造指定水平的滑窗HDI');
out = fullfile(project, '运行结果', 'MATLAB');
fig_dir = fullfile(out, '图');
if ~isfolder(fig_dir), mkdir(fig_dir); end
disp(d);
disp(s);

%% 2. 共轭更新与各组后验摘要
post = d;
post.sample_rate = d.x ./ d.n;
post.posterior_a = d.prior_a + d.x;
post.posterior_b = d.prior_b + d.n - d.x;
a = post.posterior_a;
b = post.posterior_b;
post.posterior_mean = a ./ (a + b);
post.posterior_sd = sqrt(a .* b ./ ((a + b).^2 .* (a + b + 1)));
tails = [(1 - level) / 2, (1 + level) / 2];
post.credible_lower = betainv(tails(1), a, b);
post.credible_upper = betainv(tails(2), a, b);
writetable(post, fullfile(out, 'posterior_parameters.csv'));
disp(post);

%% 3. 独立抽样与两目标概率：每次从两个后验各取一个值
A = post(post.group == "A", :);
B = post(post.group == "B", :);
% 表行筛选保留A/B各一行；MATLAB表索引从1开始。
rng(seed);
p_A = betarnd(A.posterior_a, A.posterior_b, S, 1);
p_B = betarnd(B.posterior_a, B.posterior_b, S, 1);
delta = p_B - p_A;
q0 = mean(delta > 0);
qm = mean(delta > margin);

%% 4. 等尾区间与HDI：都基于同一批率差抽样
% quantile把累计概率转换为等尾区间端点；q(1)/q(2)分别为下/上端点。
q = quantile(delta, tails);
% 相邻k+1个排序值的窗口，概率质量约为level。
k_hdi = ceil(level * S);
ordered = sort(delta);
starts = ordered(1:(S - k_hdi));
ends = ordered((1:(S - k_hdi)) + k_hdi);
[~, hdi_index] = min(ends - starts);
% starts/ends是排序抽样的滑动窗口；min给出最窄窗口的位置。
hdi_lower = starts(hdi_index);
hdi_upper = ends(hdi_index);

%% 5. 边际似然与BF：先在参数先验下平均数据概率
mean_exact = B.posterior_mean - A.posterior_mean;
% log_comb是两组二项组合数的对数；log_m0共享p，log_m1两率独立。
log_comb = gammaln(A.n + 1) - gammaln(A.x + 1) - gammaln(A.n - A.x + 1) + ...
    gammaln(B.n + 1) - gammaln(B.x + 1) - gammaln(B.n - B.x + 1);
log_m0 = log_comb + betaln(null_a + A.x + B.x, null_b + A.n + B.n - A.x - B.x) - betaln(null_a, null_b);
log_m1 = log_comb + betaln(A.posterior_a, A.posterior_b) - betaln(A.prior_a, A.prior_b) + ...
    betaln(B.posterior_a, B.posterior_b) - betaln(B.prior_a, B.prior_b);
log_BF10 = log_m1 - log_m0;
m0 = exp(log_m0);
m1 = exp(log_m1);
BF10 = exp(log_BF10);
log_posterior_odds = log(prior_prob_H1) - log1p(-prior_prob_H1) + log_BF10;
posterior_prob_H1 = 0.5 * (1 + tanh(log_posterior_odds / 2));

%% 6. 汇总输出：CSV保留原始抽样与可复核摘要
metric = ["mean_exact"; "mean_mc"; "cri_lower"; "cri_upper";
    "hdi_lower"; "hdi_upper"; "P_delta_gt0"; "P_delta_gt_margin"; "mcse_gt0";
    "mcse_gt_margin"; "n_draws"; "margin"; "credible_level";
    "log_m0"; "log_m1"; "m0"; "m1"; "log_BF10"; "BF10"; "prior_prob_H1"; "posterior_prob_H1"];
value = [mean_exact; mean(delta); q(1); q(2); hdi_lower; hdi_upper; q0; qm;
    sqrt(q0 * (1 - q0) / S); sqrt(qm * (1 - qm) / S); S; margin; level];
value = [value; log_m0; log_m1; m0; m1; log_BF10; BF10; prior_prob_H1; posterior_prob_H1];
sm = table(metric, value);
writetable(sm, fullfile(out, 'comparison_summary.csv'));
k = 1:min(10, S);
first_draws = table(p_A(k), p_B(k), delta(k), ...
    'VariableNames', {'p_A', 'p_B', 'delta'});
writetable(first_draws, fullfile(out, 'draws_first10.csv'));
disp(sm);
disp('指标含义：mean=率差均值；P_delta=率差超过阈值的概率；m0/m1=H0/H1边际似然；BF10=模型证据比。');
fprintf('边际似然 m0=%.15g（H0），m1=%.15g（H1）；BF10=m1/m0=%.12f；H1后验概率=%.12f（不是P(Δ>0)）\n', m0, m1, BF10, posterior_prob_H1);

%% 7. 绘图：英文标签便于不同操作系统直接使用
blue = [0.157, 0.490, 0.714];
orange = [0.910, 0.580, 0.267];
z = linspace(0, 1, 600);
f = figure('Visible', 'off');
plot(z, betapdf(z, A.posterior_a, A.posterior_b), 'Color', blue);
hold on;
plot(z, betapdf(z, B.posterior_a, B.posterior_b), 'Color', orange);
xline(A.posterior_mean, '--', 'Color', blue);
xline(B.posterior_mean, '--', 'Color', orange);
xlabel('Remission probability p'); ylabel('Posterior density');
title('Group posteriors'); legend('A', 'B');
exportgraphics(f, fullfile(fig_dir, '图1_两组后验.png'), 'Resolution', 200);
close(f);

f = figure('Visible', 'off');
ix = round(linspace(1, S, min(3000, S)));
scatter(p_A(ix), p_B(ix), 3, blue, 'filled', 'MarkerFaceAlpha', 0.2);
hold on;
h1 = plot([0 1], [0 1], 'k--');
h2 = plot([0 1-margin], [margin 1], '--', 'Color', orange);
xlim([0 1]); ylim([0 1]); xlabel('p_A'); ylabel('p_B');
title('Joint posterior draws');
legend([h1 h2], 'p_B = p_A', sprintf('p_B = p_A + %.2f', margin), 'Location', 'northwest');
exportgraphics(f, fullfile(fig_dir, '图2_配对取差.png'), 'Resolution', 200);
close(f);

% 横轴换算为百分点；纵轴为该坐标下的概率密度。
delta_pp = 100 * delta;
edges = unique([linspace(min(delta_pp), max(delta_pp), 101), 0, 100 * margin]);
heights = histcounts(delta_pp, edges, 'Normalization', 'pdf');
f = figure('Visible', 'off');
hold on;
for j = 1:numel(heights)
    center = (edges(j) + edges(j+1)) / 2;
    color = [0.718, 0.745, 0.780];
    if center > 100 * margin
        color = orange;
    elseif center > 0
        color = blue;
    end
    patch([edges(j) edges(j+1) edges(j+1) edges(j)], ...
        [0 0 heights(j) heights(j)], color, 'EdgeColor', 'none');
end
xline(0, 'k--'); xline(100 * margin, '--', 'Color', [0.64, 0.32, 0.09]);
y_interval = max(heights) * 0.07;
h = plot(100*q, [y_interval y_interval], 'k|-', 'LineWidth', 2);
h_hdi = plot(100*[hdi_lower hdi_upper], [y_interval*1.8 y_interval*1.8], 'm|--', 'LineWidth', 2);
xlabel('p_B - p_A (percentage points)'); ylabel('Posterior density');
title('Rate-difference posterior');
legend([h h_hdi], {sprintf('%.0f%% equal-tail credible interval', 100 * level), sprintf('%.0f%% HDI', 100 * level)}, 'Location', 'northwest');
exportgraphics(f, fullfile(fig_dir, '图3_率差后验.png'), 'Resolution', 200);
close(f);
disp('区间和概率为Monte Carlo近似；结果保存在运行结果/MATLAB。');
