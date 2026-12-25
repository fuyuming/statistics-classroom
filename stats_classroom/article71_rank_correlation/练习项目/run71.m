% 统计课堂71 Spearman与Kendall秩相关（UTF-8）
% 工作目录设为本文件所在练习项目。按问题1至问题8逐节运行，直接查看命名变量。
% 需要 Statistics and Machine Learning Toolbox（tiedrank、corr）。图中文字使用英文以便跨平台。
% 从数值到秩，再从单个人到不同人的配对，复算正文图1、表1至表3与式（1）至（4）。
% age.csv 来自颜艳等《医学统计学》第5版表9-1，apgar.csv 来自 Rosner 第8版表11.15。
% 三幅散点图在绘图窗口中查看。表格和系数保留在当前会话，直接输入相应对象名即可查看。

%% 问题1　每一步翻倍，原值、对数与秩各给出什么结果？
% 与图1对照。X 从0到15，growth_base 是相邻两行 Y 的倍数。第二遍可将2改为3，只重跑问题1。
curve_x = (0:15)';
growth_base = 2;
curve_y = growth_base .^ curve_x;
curve_raw = table(curve_x, curve_y, 'VariableNames', {'x','y'});
curve_raw
% corr 的 Type 指定相关系数。这里每行是一对数，.^ 让每个 x 分别作指数。
curve_r = corr(curve_x, curve_y, 'Type', 'Pearson');
curve_rs = corr(curve_x, curve_y, 'Type', 'Spearman');
curve_tau = corr(curve_x, curve_y, 'Type', 'Kendall');
curve_log2_y = log2(curve_y);
log_r = corr(curve_x, curve_log2_y, 'Type', 'Pearson');
% 查看 curve_coefficients。原值的 Pearson 约0.6774，另外三项都为1。取对数改变距离，保留次序。
curve_coefficients = table(curve_r, curve_rs, curve_tau, log_r);
curve_coefficients
figure
scatter(curve_x, curve_y, 30, 'filled')
xlabel('x')
ylabel('y')
title('Exponential curve: raw values')

figure
scatter(curve_x, curve_log2_y, 30, 'filled')
xlabel('x')
ylabel('log2(y)')
title('Log2-transformed curve')

% 图1下图以7.5为对称轴。fold_coefficients 的三项均为0或接近机器舍入误差，散点仍有明确规律。
fold_y = (curve_x - 7.5) .^ 2;
fold_raw = table(curve_x, fold_y, 'VariableNames', {'x','y'});
fold_raw
fold_r = corr(curve_x, fold_y, 'Type', 'Pearson');
fold_rs = corr(curve_x, fold_y, 'Type', 'Spearman');
fold_tau = corr(curve_x, fold_y, 'Type', 'Kendall');
fold_coefficients = table(fold_r, fold_rs, fold_tau);
fold_coefficients
figure
scatter(curve_x, fold_y, 30, 'filled')
xlabel('x')
ylabel('(x - 7.5)^2')
title('Fold-back curve')

%% 问题2　表1中哪两个人的名次换了？
% age.csv 每行1人。P03 是表1的3号。原始两列是年龄（岁）和血清总胆固醇（mmol/L）。
% 检查 age_ranks 的两列秩。P03 的 x_rank、y_rank 分别是5、6，P08 分别是6、5。
age_data = readtable('age.csv');
age_raw = age_data;
age_raw
age_n = height(age_data);
age_x = age_data.x_age_years;
age_y = age_data.y_cholesterol_mmol_L;
% tiedrank 分别给两列排秩，并列就取平均位置。
age_x_rank = tiedrank(age_x);
age_y_rank = tiedrank(age_y);
% x_rank 和 y_rank 是年龄秩 X、胆固醇秩 Y，保留每个人的两列秩配对。
age_ranks = table(age_data.id, age_x, age_x_rank, age_y, age_y_rank, ...
    'VariableNames', {'id','x_age_years','x_rank','y_cholesterol_mmol_L','y_rank'});
age_order = sortrows(age_ranks, 'x_age_years');
age_ranks = age_order;
age_ranks
% tiedrank 对每列单独平均秩。sortrows 只改变展示，id 保持同一人的配对。
[~, age_sort_index] = sort(age_x);
age_sorted_x = age_x(age_sort_index);
age_sorted_y = age_y(age_sort_index);
age_sorted_id = age_data.id(age_sort_index);

%% 问题3　对两列秩算 Pearson，和对原值算 Spearman 一样吗？
% 式（1）要用两列秩的离差。先各减均秩5，再逐人求平方与乘积。
age_rank_x_mean = mean(age_x_rank);
age_rank_y_mean = mean(age_y_rank);
age_rank_x_deviation = age_x_rank - age_rank_x_mean;
age_rank_y_deviation = age_y_rank - age_rank_y_mean;
age_rank_x_square = age_rank_x_deviation .^ 2;
age_rank_y_square = age_rank_y_deviation .^ 2;
age_rank_product = age_rank_x_deviation .* age_rank_y_deviation;
% age_Sxx 和 age_Syy 是两列秩的离差平方和，都为60。age_Sxy 是两列秩的离差乘积和，为59。
age_Sxx = sum(age_rank_x_square);
age_Syy = sum(age_rank_y_square);
age_Sxy = sum(age_rank_product);
age_square_product = age_Sxx * age_Syy;
age_denominator = sqrt(age_square_product);
age_rs = age_Sxy / age_denominator;
age_rank_pearson = corr(age_x_rank, age_y_rank, 'Type', 'Pearson');
age_rs_software = corr(age_x, age_y, 'Type', 'Spearman');
% 比较下面三项。按式（1）手算、对两列秩算 Pearson、对原值算 Spearman，均约为0.9833。
age_spearman_check = table(age_rs, age_rank_pearson, age_rs_software);
age_spearman_check

% 图3用原始的年龄和胆固醇计算 Pearson，衡量线性关系。
% corr 的第一个返回值是系数，第二个是双侧 P 值。原值检验假定观测对独立、总体服从二元正态。
[age_pearson_raw, age_pearson_p] = corr(age_x, age_y, 'Type', 'Pearson');
age_pearson_raw
age_pearson_p
% 对照0.9456和问题3中用两列秩得到的0.9833。原值的双侧 P 约0.000117。

%% 问题4　图2中一处交叉代表几对逆向？
age_C = 0;
age_D = 0;
% 下标 i、j 只取 i 小于 j，每对只比较一次。两差同号记同向 C，异号记逆向 D。
age_inverse_i = [];
age_inverse_j = [];
% 这里按年龄升序后的 age_sorted_x、age_sorted_y 比较36对。编号来自同一排序后的 id。
for i = 1:(age_n - 1)
    for j = (i + 1):age_n
        age_pair_product = (age_sorted_x(i) - age_sorted_x(j)) * (age_sorted_y(i) - age_sorted_y(j));
        if age_pair_product > 0
            age_C = age_C + 1;
        end
        if age_pair_product < 0
            age_D = age_D + 1;
            age_inverse_i(end+1,1) = i;
            age_inverse_j(end+1,1) = j;
        end
    end
end
left_ids = age_sorted_id(age_inverse_i);
right_ids = age_sorted_id(age_inverse_j);
age_inverse_pair = table(left_ids, right_ids, ...
    'VariableNames', {'id_1','id_2'});
age_inverse_pair
% 图2中 P03 和 P08 的线交叉。查看 age_inverse_pair，再看 age_kendall_check 的35对同向、1对逆向，τ 为34/36。
age_tau = (age_C - age_D) / (age_C + age_D);
age_tau_software = corr(age_x, age_y, 'Type', 'Kendall');
age_kendall_check = table(age_C, age_D, age_tau, age_tau_software);
age_kendall_check

%% 问题5　9人的两种精确检验为什么得到相同的 P 值？
% 用 perms 列出9个名次的全部配法，每行对应一组胆固醇秩，年龄秩保持固定。
% 本节专用于表1的9人无并列例。排列数按阶乘增长，不能对24人照做。
% 按表1从小到大固定年龄顺序，本例无并列，年龄秩依次为1到9。只重新分配胆固醇秩。
rank_order = 1:age_n;
permutation_ranks = perms(rank_order);
age_permutation_count = size(permutation_ranks, 1);

% 固定年龄秩，逐行减去均秩后相乘并求和，得到每个排列的 Sxy。
permutation_rank_deviation = permutation_ranks - age_rank_y_mean;
fixed_rank_deviation = rank_order - age_rank_x_mean;
permutation_products = permutation_rank_deviation .* fixed_rank_deviation;
% 第二个参数为2，沿每一行横向加，得到该排列的秩离差乘积和。
permutation_Sxy = sum(permutation_products, 2);
% 每次排列的分母都是60，直接比较分子的绝对值是否达到59，就能同时数到正负两端。
rs_scores = abs(permutation_Sxy);
observed_score = abs(age_Sxy);
rs_extreme = rs_scores >= observed_score;
age_count_rs = sum(rs_extreme);
age_p_exact = age_count_rs / age_permutation_count;

% 每次比较两列名次。若右边的名次更小，这一行就多一对逆向。
inverse_counts = zeros(age_permutation_count, 1);
for i = 1:(age_n-1)
    for j = (i+1):age_n
        inverted = permutation_ranks(:,i) > permutation_ranks(:,j);
        inverse_counts = inverse_counts + inverted;
    end
end
% 36对里有 D 对逆向，便有 36−D 对同向。比较式（2）分子 |36−2D|。
pair_count = age_C + age_D;
tau_scores = abs(pair_count - 2 * inverse_counts);
observed_tau_score = abs(age_C - age_D);
tau_extreme = tau_scores >= observed_tau_score;
age_count_tau = sum(tau_extreme);
age_kendall_p = age_count_tau / age_permutation_count;

test_names = ["Spearman";"Kendall"];
extreme = [age_count_rs; age_count_tau];
p_two_sided = [age_p_exact; age_kendall_p];
% extreme 两行都为18。双侧 P 均为18/362880，约0.0000496。换一组名次未必相同。
age_exact_check = table(test_names, extreme, p_two_sided);
age_exact_check

%% 问题6　表2中同分者的平均秩怎样配回每个孩子？
% apgar.csv 每行1名新生儿。原始两列为1分钟、5分钟的 Apgar 评分（分）。
apgar_data = readtable('apgar.csv');
apgar_raw = apgar_data;
apgar_raw
apgar_n = height(apgar_data);
apgar_x = apgar_data.apgar_1min;
apgar_y = apgar_data.apgar_5min;
% crosstab 按分数从小到大列出频数。先看行、列分别对应哪些分数，再读矩阵。
x_levels = unique(apgar_x);
x_levels
y_levels = unique(apgar_y);
y_levels
apgar_frequency_table = crosstab(apgar_x, apgar_y);
apgar_frequency_table
% 沿每行加总用2，沿每列加总用1，分别得到表2右侧和下方的合计。
apgar_x_frequency = sum(apgar_frequency_table, 2);
apgar_x_frequency
apgar_y_frequency = sum(apgar_frequency_table, 1);
apgar_y_frequency
% 对照表2的 apgar_frequency_table，1分钟8分、5分钟9分这组有7人。两列都在24人中排秩，同分取所占位置的平均数。
apgar_x_rank = tiedrank(apgar_x);
apgar_y_rank = tiedrank(apgar_y);
% 核对 apgar_ranks 的 N03。8分占第6至14位，平均秩10。9分占第3至14位，平均秩8.5。
apgar_ranks = table(apgar_data.id, apgar_x, apgar_x_rank, apgar_y, apgar_y_rank, ...
    'VariableNames', {'id','apgar_1min','x_rank','apgar_5min','y_rank'});
apgar_ranks
% tiedrank 把同分者放在所占秩区间的平均位置，并按 id 保留配对。

%% 问题7　由两列秩计算 Spearman 系数，核对 F＝t² 并求近似 P 值
% 7.1　两列均秩都是12.5。问题6已给同分者取平均秩，按式（3a）计算系数。
apgar_x_rank_mean = mean(apgar_x_rank);
apgar_y_rank_mean = mean(apgar_y_rank);
apgar_x_rank_deviation = apgar_x_rank - apgar_x_rank_mean;
apgar_y_rank_deviation = apgar_y_rank - apgar_y_rank_mean;
apgar_x_rank_square = apgar_x_rank_deviation .^ 2;
apgar_y_rank_square = apgar_y_rank_deviation .^ 2;
apgar_rank_product = apgar_x_rank_deviation .* apgar_y_rank_deviation;
% 在 apgar_rank_deviation_table 中看 N03 那一行。dx 为−2.5，dy 为−4，乘积为10。有7人相同，合计70。
apgar_rank_deviation_table = table(apgar_data.id, apgar_x_rank_deviation, ...
    apgar_y_rank_deviation, apgar_x_rank_square, apgar_y_rank_square, apgar_rank_product, ...
    'VariableNames', {'id','dx','dy','dx2','dy2','dxdy'});
apgar_rank_deviation_table
apgar_Sxx = sum(apgar_x_rank_square);
apgar_Syy = sum(apgar_y_rank_square);
apgar_Sxy = sum(apgar_rank_product);
apgar_deviation_sums = table(apgar_Sxx, apgar_Syy, apgar_Sxy);
apgar_deviation_sums
% 式（3a）的分子为583，分母是1046.5和924.5乘积的平方根。使用完整精度计算后续的 t。
apgar_square_product = apgar_Sxx * apgar_Syy;
apgar_denominator = sqrt(apgar_square_product);
apgar_rs = apgar_Sxy / apgar_denominator;
apgar_rs

% 7.2　用回归核对式（3b）的 t 值。先用1分钟的秩 X 拟合5分钟的秩 Y。
% 斜率等于离差乘积和除以 X 的离差平方和。拟合值的离差等于 X 的离差乘以斜率。
apgar_slope = apgar_Sxy / apgar_Sxx;
apgar_slope_sq = apgar_slope ^ 2;
apgar_ss_reg = apgar_slope_sq * apgar_Sxx;
apgar_ss_error = apgar_Syy - apgar_ss_reg;
% 7.3　为什么要减去两个自由度？用问题7.1的两列秩离差检查残差的两个约束。
% 直线经过均数点。拟合值的离差为斜率乘以 X 离差，残差为 Y 离差减去拟合值的离差。
apgar_fitted_deviation = apgar_slope * apgar_x_rank_deviation;
apgar_residual = apgar_y_rank_deviation - apgar_fitted_deviation;
% 第一项是残差的和。第二项先把同一人的 X 离差和残差相乘，再将24个乘积相加。
apgar_residual_sum = sum(apgar_residual);
apgar_dx_residual = apgar_x_rank_deviation .* apgar_residual;
apgar_dx_residual_sum = sum(apgar_dx_residual);
% 第二个和等于 Sxy − b × Sxx。由于 b = Sxy / Sxx，两个和都应为0。极小的非零值来自舍入。
apgar_residual_sum
apgar_dx_residual_sum
% 只用截距时，每人的预测秩都是12.5。加入 X 后只多估计一个斜率，回归自由度为1。
% 拟合直线共估计截距和斜率两个参数，残差自由度为24−2＝22。
apgar_df_reg = 1;
apgar_df = apgar_n - 2;
apgar_ms_reg = apgar_ss_reg / apgar_df_reg;
apgar_ms_error = apgar_ss_error / apgar_df;
apgar_F = apgar_ms_reg / apgar_ms_error;
% 回归平方和约324.79，残差平方和约599.71。两者相加应等于式（3a）中 Y 的离差平方和924.5。
apgar_ss_reg
apgar_ss_error
apgar_F

% 7.4　双侧检验的原假设是两次评分的总体 Spearman 秩相关系数为0。
% 式（3b）用保留正负号的 r_s 求 t。比较 t 的平方和上面的均方比 F。
apgar_rs_sq = apgar_rs ^ 2;
apgar_unexplained = 1 - apgar_rs_sq;
apgar_scale_sq = apgar_df / apgar_unexplained;
apgar_scale = sqrt(apgar_scale_sq);
apgar_t = apgar_rs * apgar_scale;
apgar_t_sq = apgar_t ^ 2;
% Rosner 第8版式11.38的 n≥10 针对用 t 分布近似求 P 值这一步。本例有24人。
% tcdf 的 'upper' 取 |t| 右侧的概率。t 分布对称，乘2得到双侧 P。
apgar_abs_t = abs(apgar_t);
apgar_right_tail = tcdf(apgar_abs_t, apgar_df, 'upper');
apgar_p = 2 * apgar_right_tail;
apgar_rs
apgar_t
apgar_p
apgar_rs_software = corr(apgar_x, apgar_y, 'Type', 'Spearman');
apgar_rs_software
% 在 apgar_test_check 中，F 和 t_squared 都约为11.91。r_s 约为0.5927，t 约为3.452。
% 本例双侧 p 约为0.0023，小于0.05。结合正号，1分钟评分较高的孩子，5分钟评分也倾向于较高。
apgar_test_check = table(apgar_rs, apgar_df, apgar_F, apgar_t_sq, apgar_t, apgar_p, ...
    'VariableNames', {'r_s','df','F','t_squared','t','p'});
apgar_test_check

%% 问题8　复算表3的同向对、逆向对，再校正并列计算 Kendall τ-b
% 逐对比较两次评分。一列同分就在该列计为并列。只要有一列并列，这对就不进 C 或 D。
apgar_C = 0;
apgar_D = 0;
apgar_x_tie_total = 0;
apgar_y_tie_total = 0;
apgar_both_tie_total = 0;
% 表3按两人中较低的1分钟评分归行。x_levels 在问题6得到，去掉没有更高对手的最后一档。
lower_score = x_levels(1:end-1);
n_rows = numel(lower_score);
row_C = zeros(n_rows, 1);
row_D = zeros(n_rows, 1);
% 这里按 apgar.csv 原行号逐对比较。id 保持原表顺序，秩并列由数值相等判断。
for i = 1:(apgar_n - 1)
    for j = (i + 1):apgar_n
        dx_pair = apgar_x(i) - apgar_x(j);
        dy_pair = apgar_y(i) - apgar_y(j);
        if dx_pair == 0 && dy_pair == 0
            apgar_both_tie_total = apgar_both_tie_total + 1;
        end
        if dx_pair == 0
            apgar_x_tie_total = apgar_x_tie_total + 1;
        end
        if dy_pair == 0
            apgar_y_tie_total = apgar_y_tie_total + 1;
        end
        first_score = apgar_x(i);
        second_score = apgar_x(j);
        low = min(first_score, second_score);
        slot = lower_score == low;
        if dx_pair * dy_pair > 0
            apgar_C = apgar_C + 1;
            row_C(slot) = row_C(slot) + 1;
        end
        if dx_pair * dy_pair < 0
            apgar_D = apgar_D + 1;
            row_D(slot) = row_D(slot) + 1;
        end
    end
end
% 找到 apgar_pair_rows 中较低分为8的一行，49对同向，6对逆向。
apgar_pair_rows = table(lower_score, row_C, row_D, 'VariableNames', {'lower_score','C','D'});
apgar_pair_rows
% 同向118对、逆向16对。67和111各自都包含36对双重并列。只在一列并列的对数用于核账。
apgar_x_tie_only = apgar_x_tie_total - apgar_both_tie_total;
apgar_y_tie_only = apgar_y_tie_total - apgar_both_tie_total;
apgar_total_pairs = apgar_n * (apgar_n - 1) / 2;
apgar_x_ordered_pairs = apgar_total_pairs - apgar_x_tie_total;
apgar_y_ordered_pairs = apgar_total_pairs - apgar_y_tie_total;
% 式（4）的两列各用276减去本列并列数，得到209和165。取几何平均，不再重复扣除36对。
apgar_ordered_product = apgar_x_ordered_pairs * apgar_y_ordered_pairs;
apgar_tau_denominator = sqrt(apgar_ordered_product);
apgar_tau = (apgar_C - apgar_D) / apgar_tau_denominator;
% 对照图5。两次评分都有并列，Kendall 系数约0.5493。
% 本机 R2025a 的 corr 作了连续性校正，双侧 P 约0.00315。图5中 R 默认不作此校正，约0.00286。
[apgar_tau_software, apgar_tau_p] = corr(apgar_x, apgar_y, 'Type', 'Kendall');
apgar_tau_p
apgar_kendall_counts = table(apgar_C, apgar_D, apgar_x_tie_total, apgar_y_tie_total, ...
    apgar_both_tie_total, apgar_x_tie_only, apgar_y_tie_only);
apgar_kendall_counts
apgar_kendall_check = table(apgar_tau, apgar_tau_software, ...
    apgar_x_ordered_pairs, apgar_y_ordered_pairs);
apgar_kendall_check
% 核对 apgar_kendall_check 中的手算和软件结果，均约0.5493。两次评分的相对次序倾向于一致。
