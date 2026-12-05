% 统计课堂52：从四级疗效频数表到KW整体检验（UTF-8）
% 来源：颜艳、王彤《医学统计学》第5版，例8-7表8-11，p.133。
% 把本目录设为Current Folder，按节运行；需Statistics and Machine Learning Toolbox。
% 第1—5节核对KW，第6节分析完整四级列联表，第7节改编码。
% 本脚本直接调用MATLAB函数；后续小节使用前面小节产生的变量。
% 仅打印结果，不弹图或写文件。

%% 1. 读取频数表：每一行是某组某等级的人数
% 整文件运行时定位脚本目录；分节运行时也可使用Current Folder。
project_dir = fileparts(mfilename('fullpath'));
csv_path = fullfile(project_dir, '数据.csv');
if ~isfile(csv_path)
    csv_path = fullfile(pwd, '数据.csv');
end
% readtable读取表格；TextType=string把组名读为字符串，便于按组筛选。
d = readtable(csv_path, 'TextType', 'string');
disp(d);
disp('level 1/2/3/4依次为无效/好转/显效/痊愈。');
if any(ismissing(d.group)) || any(~isfinite(d.level)) || any(~isfinite(d.count))
    error('组名、等级和频数不能缺失。');
end
if any(d.count < 0) || any(d.count ~= fix(d.count)) || any(~ismember(d.level, 1:4))
    error('频数须为非负整数，level须为1至4。');
end
% unique取不同组名；stable沿用CSV中第一次出现的组别顺序。
groups = unique(d.group, 'stable');
if numel(groups) ~= 3
    error('本题需要三个方案组。');
end
alpha = 0.05;

%% 2. 按频数展开：repmat重复该行的等级和组名
x = [];
g = strings(0, 1);
for i = 1:height(d)
    % repmat重复当前等级count次；分号将新条目接到已有列的下方。
    x = [x; repmat(d.level(i), d.count(i), 1)];
    g = [g; repmat(d.group(i), d.count(i), 1)];
end
if numel(unique(x)) < 2
    error('全体只有同一个等级时，KW的校正分母为0。');
end
N = numel(x);
fprintf('展开后人数N=%d；前5行：\n', N);
disp(table(g(1:min(5,N)), x(1:min(5,N)), 'VariableNames', {'group','level'}));

%% 3. 合并编秩：tiedrank将相等等级分配到中秩
r = tiedrank(x);
levels = unique(x);
midranks = zeros(numel(levels), 1);
tie_counts = zeros(numel(levels), 1);
for i = 1:numel(levels)
    in_level = x == levels(i);
    midranks(i) = mean(r(in_level));
    tie_counts(i) = sum(in_level);
end
disp(table(levels, tie_counts, midranks, 'VariableNames', {'level','count','midrank'}));

%% 4. 由各组秩和计算H，再做并列校正
sample_sizes = zeros(3, 1);
rank_sums = zeros(3, 1);
for j = 1:3
    % 逻辑索引选出第j组患者。
    in_group = g == groups(j);
    sample_sizes(j) = sum(in_group);
    rank_sums(j) = sum(r(in_group));
end
if any(sample_sizes == 0)
    error('每个方案组至少需要一人。');
end
mean_ranks = rank_sums ./ sample_sizes;
for j = 1:3
    fprintf('%s: n=%d; R=%.1f; 平均秩=%.4f\n', groups(j),sample_sizes(j),rank_sums(j),mean_ranks(j));
end
rank_center = (N + 1) / 2;
% .^和./表示逐元素平方、相除。
% 对照正文的秩和公式，先逐组计算R²/n，再相加。
rank_terms = rank_sums.^2 ./ sample_sizes;
H = 12 / (N * (N + 1)) * sum(rank_terms) - 3 * (N + 1);
Ttie = sum(tie_counts.^3 - tie_counts);
% 另一条路径用各组平均秩的离差平方和B；无并列秩方差为s0_squared。
B = sum(sample_sizes .* (mean_ranks - rank_center).^2);
s0_squared = N * (N + 1) / 12;
% var(r)默认使用N-1作分母，得到实际中秩样本方差。
sc_squared = var(r);
% delta_ss是并列减少的平方离差和；除以N-1才是减少的样本方差。
delta_ss = Ttie / 12;
C = 1 - Ttie / (N^3 - N);
Hc = H / C;
H_from_B = B / s0_squared;
Hc_from_B = B / sc_squared;
C_from_variance = sc_squared / s0_squared;
% tol仅用于浮点数值核对，不是显著性水平alpha。
tol = 1e-10;
fprintf('实际秩方差/基准方差=%.10f；与C一致：%d\n', ...
    C_from_variance,abs(C_from_variance-C)<tol);
df = numel(groups) - 1;
% 'upper'直接计算卡方右尾，避免用1减去接近1的累计概率。
P = chi2cdf(Hc, df, 'upper');
fprintf('N=%d; 秩中心=%.4f; 总秩和=%.1f\n', N,rank_center,sum(rank_sums));
fprintf('H=%.8f; T=%.0f; C=%.10f; Hc=%.8f; df=%d; P=%.10g\n', H,Ttie,C,Hc,df,P);
fprintf('B=%.11f; s0_squared=%.11f; sc_squared=%.11f; delta_ss=T/12=%.1f\n', B,s0_squared,sc_squared,delta_ss);
fprintf('B/s0_squared=%.11f; B/sc_squared=%.11f; 方差路径与秩和路径一致：H=%d，Hc=%d\n', ...
    H_from_B,Hc_from_B,abs(H_from_B-H)<tol,abs(Hc_from_B-Hc)<tol);

%% 5. 原生KW核对：第二个返回值是统计结果表
% 'off'关闭原生图；原生统计量已做并列校正。
[P_native, native_table] = kruskalwallis(x, g, 'off');
% native_table第2行第5列是组间 Chi-sq，即并列校正后的H。
% 花括号{}取出格中的数值，供下面格式化显示。
H_native = native_table{2,5};
fprintf('MATLAB原生：Hc=%.8f; P=%.10g\n', H_native,P_native);
if P < alpha
    fprintf('按alpha=%.2f，拒绝三组总体分布相同的原假设。\n', alpha);
else
    fprintf('按alpha=%.2f，尚无充分证据拒绝三组总体分布相同。\n', alpha);
end
disp('平均秩描述方向；整体P尚未定位具体组对。');

%% 6. 完整四级构成：Pearson χ²与期望频数
counts34 = zeros(3,4);
for i = 1:height(d)
    % 逻辑索引按组名定位行、等级定位列，并累加而非覆盖频数。
    counts34(groups == d.group(i), d.level(i)) = counts34(groups == d.group(i), d.level(i)) + d.count(i);
end
disp('完整四级频数表（行=方案，列=疗效等级）：');
disp(array2table(counts34,'VariableNames',{'无效','好转','显效','痊愈'},'RowNames',cellstr(groups)));
[X34,chi34,p34] = crosstab(g,x); % 三个返回值依次为频数表、Pearson X2和P。
% crosstab返回表的组别次序可能与CSV不同；统计量不依赖行的排列。
% 保留原生X34/chi34/p34核对；带标签矩阵从CSV顺序的counts34计算。
% E=(行合计×列合计)/N；Q=(O-E)^2/E。
row34 = sum(counts34,2);
col34 = sum(counts34,1);
N34 = sum(counts34,'all');
expected34 = row34 * col34 / N34;
Q34 = (counts34 - expected34).^2 ./ expected34;
% size(X34,1)/size(X34,2)分别是行数/列数。
df34 = (size(X34,1)-1) * (size(X34,2)-1);
fprintf('原3x4完整构成表 X2=%.12f; df=%d; P=%.12g; min_expected=%.12f\n',chi34,df34,p34,min(expected34,[],'all'));
disp('带CSV组名/疗效名的3x4期望频数E：');
disp(array2table(expected34,'VariableNames',{'无效','好转','显效','痊愈'},'RowNames',cellstr(groups)));
disp('带CSV组名/疗效名的3x4各格贡献Q=(O-E)^2/E：');
disp(array2table(Q34,'VariableNames',{'无效','好转','显效','痊愈'},'RowNames',cellstr(groups)));
q34_ok = abs(sum(Q34,'all') - chi34) < tol;
fprintf('3x4 sum(Q)=%.12f；与原生X2差=%.3g；一致：%d\n',sum(Q34,'all'),abs(sum(Q34,'all')-chi34),q34_ok);
west_i = find(groups == "西药组",1);
fprintf('正文示范格（完整西药组-显效）：O=%g; E=%.12f; Q=%.12f\n',counts34(west_i,3),expected34(west_i,3),Q34(west_i,3));
if p34 < alpha
    fprintf('按alpha=%.2f，拒绝三组总体的四类疗效构成相同的原假设（Pearson整体P=%.10g）。\n',alpha,p34);
else
    fprintf('按alpha=%.2f，尚无充分证据拒绝三组总体的四类疗效构成相同（Pearson整体P=%.10g）。\n',alpha,p34);
end

%% 7. 严格单调改编码：间隔变化，顺序和频数不变
new_codes = [1; 2; 5; 10];
x_recoded = new_codes(x);
[P_recoded, recoded_table] = kruskalwallis(x_recoded, g, 'off');
H_recoded = recoded_table{2,5};
fprintf('改为1,2,5,10：Hc=%.8f; P=%.10g\n', H_recoded,P_recoded);
h_diff = H_recoded-H_native;
p_diff = P_recoded-P_native;
fprintf('改编码与原编码的H差=%.3g; P差=%.3g；数值核对一致（tol=%.1g）：%d\n', h_diff,p_diff,tol,abs(h_diff)<tol && abs(p_diff)<tol);
disp('严格递增改编码保留所有秩次和并列关系，因此KW统计量与P应保持不变。');

