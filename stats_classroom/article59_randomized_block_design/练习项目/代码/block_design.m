% 统计课堂59｜从完全随机设计到随机区组设计（MATLAB）
% 设“练习项目”为当前文件夹。从第1节开始运行，依赖 Statistics and Machine Learning Toolbox。
% 20个断裂力是假设读数。表4的出生体重（g）来自《医学统计学》第5版例4-3、例4-4。
% UTF-8。结果显示在命令窗口，不保存文件。

%% 1. 图1中的两种实验方案：完全随机设计与随机区组设计
% 先自己抽一次签。rng固定随机种子，randperm把给定数量的位置随机重排。
rng(12)
trt = ["A","B","C","D"];
tickets = repelem(trt,5);                 % 每种处理各有5张签
shuffled = tickets(randperm(20));         % 20张放在一起抽
random_crd = reshape(shuffled,4,5).';      % 先填满4个位置，再转成每行一天
random_crd
% 按天分区组时，每天都重新打乱同样的4张签。
random_rcbd = strings(5,4);
for day = 1:5
    random_rcbd(day,:) = trt(randperm(4));
end
random_rcbd
% 不同软件的抽签结果可以不同。下面换回正文中保存的两张分配表，方便对照图1。
% 每行代表一天，每行4个位置；固定表与R脚本逐格相同，便于复算。
crd = ['ADCA'; 'DCDB'; 'CDCB'; 'BABC'; 'AADB'];
rcbd = ['BDAC'; 'DCAB'; 'DACB'; 'ADBC'; 'ABDC'];
% string把每行的四个字母合为一项。比较第一行，A和B各出现了几次？
schedule = table(string(crd), string(rcbd), ...
    'VariableNames', {'完全随机设计','随机区组设计'});
schedule
% shift_N是第一天四个读数共同增加的数值；把10改为15后重跑第1至3节。
shift_N = 10;
% (:)取全部位置，(1,:)只取第1行。sum计算符合条件的位置数。
n_A_crd = sum(crd(:) == 'A');
n_B_crd = sum(crd(:) == 'B');
n_A_rcbd = sum(rcbd(:) == 'A');
n_B_rcbd = sum(rcbd(:) == 'B');
day1_A_crd = sum(crd(1,:) == 'A');
day1_B_crd = sum(crd(1,:) == 'B');
day1_A_rcbd = sum(rcbd(1,:) == 'A');
day1_B_rcbd = sum(rcbd(1,:) == 'B');
delta_crd = shift_N * (day1_B_crd / n_B_crd - day1_A_crd / n_A_crd);
delta_rcbd = shift_N * (day1_B_rcbd / n_B_rcbd - day1_A_rcbd / n_A_rcbd);
design_sensitivity = table([shift_N; shift_N], [delta_crd; delta_rcbd], ...
    'VariableNames', {'首日增加量_N','B减A变化_N'}, ...
    'RowNames', {'完全随机设计','随机区组设计'});
design_sensitivity
% 第一行A均数增加4 N，B均数保持不变。第二行两组均增加2 N，作差时抵消。

%% 2. 20个假设读数，怎样按日期和处理分析？（表1、表2）
data_dir = '数据';
if ~isfolder(data_dir)
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '数据');
end
% 按实验时记录的分配表读数。plots是位置编号，force_N的单位是牛顿。
force = readtable(fullfile(data_dir,'force.csv'));
force.block = categorical(force.block,1:5);
force.trt = categorical(force.trt,{'A','B','C','D'});
force_head = force(1:4,:);
force_head
% 按日期和处理计数，每格应当恰好有一件。再按处理顺序把同一天的读数排在一行。
force_counts = groupsummary(force,{'block','trt'});
force_counts
force_table = unstack(force(:,{'block','trt','force_N'}),'force_N','trt');
force_table
force_means = groupsummary(force,'trt','mean','force_N');
force_means

% block用类别表示，允许五天的平均水平各不相同。加号表示假定处理差在各天相同。
% 每天每种处理只有一件，无法把日期与处理的交互作用单独估出来。
fit_day = fitlm(force,'force_N ~ block + trt');
anova_force = anova(fit_day,'components');
anova_force
% 取处理一行的均方。end指误差行。实际计算用未舍入的值。
trt_row = strcmp(anova_force.Properties.RowNames,'trt');
ms_trt = anova_force.MeanSq(trt_row);
ms_error = anova_force.MeanSq(end);
f_trt = ms_trt / ms_error;
f_trt

%% 3. 第一天四个读数共同升高，处理F会变吗？（表3）
% 复制一份原表，避免改动原始数据。day1只选出第一天的四个试件。
changed = force;
day1 = changed.block == categorical(1);
changed.force_N(day1) = changed.force_N(day1) + shift_N;
fit_changed = fitlm(changed,'force_N ~ block + trt');
day_shifted = anova(fit_changed,'components');
day_shifted
% 对照anova_force的SumSq列，哪一行吸收了第一天共同的变化？
% 再看103号试件。拟合值与实测值一起增加，实测减拟合得到的残差会怎样？
is103 = force.plots == 103;
observed_N = [force.force_N(is103); changed.force_N(is103)];
fitted_N = [fit_day.Fitted(is103); fit_changed.Fitted(is103)];
case103 = table(observed_N, fitted_N, observed_N - fitted_N, ...
    'VariableNames',{'实测_N','拟合_N','残差_N'},'RowNames',{'原始','改后'});
case103
% 两张均数表都按A、B、C、D排列。取第2行减第1行，比较两次B减A。
after = groupsummary(changed,'trt','mean','force_N');
before_N = force_means.mean_force_N;
after_N = after.mean_force_N;
mean_change = table(force_means.trt,before_N,after_N,after_N-before_N, ...
    'VariableNames',{'trt','原均数_N','新均数_N','增量_N'});
mean_change
difference_N = [before_N(2) - before_N(1); after_N(2) - after_N(1)];
difference_N

% 同一份右图数据，暂时遮住日期作对照。保留日期才符合这次的分配方案。
ignore_before = fitlm(force,'force_N ~ trt');
ignore_after = fitlm(changed,'force_N ~ trt');
no_day = anova(ignore_before,'components');
no_day_shifted = anova(ignore_after,'components');
% 两个单因素模型只有处理和误差两行。双因素模型用上面找到的trt_row取处理。
mse_old = [no_day.MeanSq(end); anova_force.MeanSq(end)];
mse_new = [no_day_shifted.MeanSq(end); day_shifted.MeanSq(end)];
f_old = [no_day.F(1); anova_force.F(trt_row)];
f_new = [no_day_shifted.F(1); day_shifted.F(trt_row)];
force_compare = table(mse_old,mse_new,f_old,f_new, ...
    'VariableNames',{'原误差均方','改后误差均方','原处理F','改后处理F'}, ...
    'RowNames',{'忽略日期','保留日期'});
force_compare
% 看最后两列。哪一种模型的处理F始终为47.96？

%% 4. 读入教材数据，先验证10个完整区组
csv_path = fullfile(data_dir, 'birth_weight.csv');
birth = readtable(csv_path);
% 固定合法类别，便于发现写错的编号。区组编号是类别。
birth.block = categorical(birth.block, 1:10);
birth.supplement = categorical(birth.supplement, {'A','B','C'});
birth_head = birth(1:5,:);
birth_head
% 按两个变量分组。GroupCount列告诉我们每一种组合有几人。
counts = groupsummary(birth, {'block','supplement'});
counts
% 10个区组各有三种补充剂，GroupCount列的30个数都应为1。

%% 5. 出生体重的区组均数、处理均数和十个B减A（表4、图2）
block_mean = groupsummary(birth, 'block', 'mean', 'weight');
treat_mean = groupsummary(birth, 'supplement', 'mean', 'weight');
block_mean
treat_mean
% unstack把同一区组的三种补充剂整理到同一行。
wide = unstack(birth, 'weight', 'supplement');
wide.B_minus_A = wide.B - wide.A;
table4 = wide(:, {'block','A','B','C','B_minus_A'});
table4
contrast = mean(wide.B_minus_A);
contrast

%% 6. 从区组9的A到表5的两种标准误（式1）
% 区组9的A拟合值 = A处理均数 + 区组9均数 − 总均数。
grand_mean = mean(birth.weight);
block9_mean = block_mean.mean_weight(block_mean.block == categorical(9));
treatA_mean = treat_mean.mean_weight(treat_mean.supplement == categorical({'A'}));
observed_block9_A = birth.weight(birth.block == categorical(9) & birth.supplement == categorical({'A'}));
fitted_block9_A = treatA_mean + block9_mean - grand_mean;
residual_block9_A = observed_block9_A - fitted_block9_A;
% 先遮住区组，只用A组均数预测。同一个实测值在两个模型里分别偏离了多少？
residual_ignore = observed_block9_A - treatA_mean;
block9_case = table(["忽略区组"; "保留区组"], ...
    [observed_block9_A; observed_block9_A], [treatA_mean; fitted_block9_A], ...
    [residual_ignore; residual_block9_A], ...
    'VariableNames', {'model','weight_g','fitted_g','residual_g'});
block9_case

% 表5，忽略区组与保留固定区组
% categorical使区组编号成为类别，而不是一条1到10的直线趋势。
fit_ignore = fitlm(birth, 'weight ~ supplement');
fit_block = fitlm(birth, 'weight ~ block + supplement');
anova_ignore = anova(fit_ignore, 'components');
anova_block = anova(fit_block, 'components');
% end表示最后一行，即误差行。SumSq是平方和，DF是自由度。
sse_ignore = anova_ignore.SumSq(end);
df_ignore = anova_ignore.DF(end);
sse_block = anova_block.SumSq(end);
df_block = anova_block.DF(end);
mse_ignore = sse_ignore / df_ignore;
mse_block = sse_block / df_block;
% 每种处理各10人。两个均数的方差估计相加再开方，见式（1）。
se_ignore = sqrt(2 * mse_ignore / 10);
se_block = sqrt(2 * mse_block / 10);
comparison = table(["忽略区组"; "保留固定区组"], ...
    [sse_ignore; sse_block], [df_ignore; df_block], ...
    [mse_ignore; mse_block], [se_ignore; se_block], ...
    'VariableNames', {'model','SSE','df','MSE','SE_B_minus_A'});
comparison
% 比较最后一列。保留区组后，误差自由度减少9，标准误也从136.30 g降到104.21 g。

%% 7. 整体F、预先指定B-A区间和三对同时区间对照
anova_ignore
anova_block
% 按行名取补充剂的检验。F是补充剂均方除以误差均方，P取该行的右尾概率。
supplement_row = find(strcmp(anova_block.Properties.RowNames, 'supplement'));
F_supplement = anova_block.F(supplement_row);
P_supplement = anova_block.pValue(supplement_row);
% 双侧95%区间两边各留2.5%，tinv取左侧累计概率0.975的临界值。
t_critical = tinv(0.975, df_block);
ci_B_minus_A = contrast + [-1, 1] * t_critical * se_block;
overall_F = table(F_supplement, P_supplement, df_block, ...
    'VariableNames', {'F','P','df_error'});
overall_F
specified_BA = table(contrast, ci_B_minus_A(1), ci_B_minus_A(2), ...
    'VariableNames', {'difference_g','lower_g','upper_g'});
specified_BA

% anovan的linear模型只加区组和处理两项。Dimension=2指定第二项，即补充剂。
% multcompare默认用第一组减第二组。为与正文一致，交换方向时区间两端也要对调并变号。
[~, ~, stats_block] = anovan(birth.weight, {birth.block, birth.supplement}, ...
    'model', 'linear', 'varnames', {'block','supplement'}, 'display', 'off');
pair_table = multcompare(stats_block, 'Dimension', 2, ...
    'CType', 'tukey-kramer', 'Display', 'off');
labels = string(categories(birth.supplement));
pair_labels = labels(pair_table(:,2)) + "-" + labels(pair_table(:,1));
% 原结果的第3至5列依次是下限、均数差、上限，第6列是调整后的P值。
tukey_difference = -pair_table(:,4);
tukey_lower = -pair_table(:,5);
tukey_upper = -pair_table(:,3);
tukey_p = pair_table(:,6);
tukey_table = table(pair_labels, tukey_difference, tukey_lower, ...
    tukey_upper, tukey_p, 'VariableNames', {'contrast','difference','lower','upper','p_adjusted'});
tukey_table
% 将B-A行的区间与指定一对的 specified_BA 对照。哪一个区间需要同时保护三对比较？
% 请先用p_adjusted判断哪两组还不能区分，再看正文中的字母。
% 这里B减A与R中HSD.test列出的A减B方向相反，调整后的P值相同。
