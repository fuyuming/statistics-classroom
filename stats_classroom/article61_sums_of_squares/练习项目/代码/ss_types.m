%% 1. 每个瘤系里都有四种组分吗？
% 统计课堂61。将“练习项目”设为当前文件夹，选中本节按 Ctrl+Enter，依次运行到第6节。
% 使用 Statistics and Machine Learning Toolbox。每节都沿用前面已创建的对象。
if isfolder('数据')
    data_dir = '数据';
else
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '数据');
end
yd = readtable(fullfile(data_dir,'youden.csv'));
% 原始记录中每行对应一只裸鼠。剂量是三个实验水平，不能当作一个连续线性斜率。
yd.line = categorical(yd.line);
yd.dose = categorical(yd.dose);
yd.component = categorical(yd.component);
yd
% 行按瘤系1至4排列，列按组分A至D排列。每行有一个0，说明那种组分没有出现在该瘤系。
line_by_component = crosstab(yd.line,yd.component);
line_by_component
dose_by_component = crosstab(yd.dose,yd.component);
dose_by_component

%% 2. 改变顺序后，哪一项的平方和变了？
% anovan 的第二个输出是方差分析表。linear 只放主效应，sstype 为1时按给定次序加入各项。
% 第二张表将组分放在最后，回答控制瘤系和剂量以后，组分还能解释多少变异。
first_terms = {yd.component,yd.line,yd.dose};
last_terms = {yd.line,yd.dose,yd.component};
[~,first_table] = anovan(yd.response,first_terms,'model','linear','sstype',1, ...
    'varnames',{'component','line','dose'},'display','off');
[~,last_table] = anovan(yd.response,last_terms,'model','linear','sstype',1, ...
    'varnames',{'line','dose','component'},'display','off');
% 表首行是列名，随后三个因素行按输入排列。固定显示顺序后再逐行比较。
source_name = ["component";"line";"dose";"error"];
first_SS = cell2mat(first_table(2:5,2));
last_SS = cell2mat(last_table([4 2 3 5],2));
order_table = table(source_name,first_SS,last_SS);
order_table
% 读组分所在行的自由度、F 与右尾概率。误差来自放入全部三项的模型。
component_tests = [first_table(1,:); first_table(2,:); last_table(4,:)];
component_tests
fit_first = fitlm(yd,'response ~ component + line + dose');
fit_last = fitlm(yd,'response ~ line + dose + component');
max_fit_difference = max(abs(fit_first.Fitted-fit_last.Fitted));
max_fit_difference

%% 3. 两次减少的残差平方和各是多少？
% 只有截距时，预测值是总均数。加组分后，每只鼠的预测值是所属组分的均数。
only_component = fitlm(yd,'response ~ component');
background = fitlm(yd,'response ~ line + dose');
% 对照正文的三列数，第一行是实际值、控制瘤系和剂量后的预测值、再加组分后的预测值。
predictions = table(yd.response,background.Fitted,fit_last.Fitted, ...
    'VariableNames',{'y','bg','full'});
predictions
% SSE 是每个实测值与其预测值之差的平方和，即正文的 RSS。
rss_mean = sum((yd.response-mean(yd.response)).^2);
rss_component = only_component.SSE;
rss_bg = background.SSE;
rss_full = fit_last.SSE;
rss_table = table(rss_mean,rss_component,rss_bg,rss_full);
rss_table
ss_before_adjustment = rss_mean-rss_component;
ss_after_adjustment = rss_bg-rss_full;
ss_before_adjustment
ss_after_adjustment
% 组分有4个水平，相对参照水平有3个独立差。DFE 为完整模型的残差自由度。
df_component = numel(categories(yd.component))-1;
df_error = fit_last.DFE;
F_component = (ss_after_adjustment/df_component)/(rss_full/df_error);
P_component = fcdf(F_component,df_component,df_error,'upper');
F_component
P_component

%% 4. 为什么交换声音和受试者的顺序结果相同？
sound = readtable(fullfile(data_dir,'sound.csv'));
values = sound{:,{'A','B','C','D'}};
% tiedrank 按列编秩，先转置，让每一列对应一名受试者。再转回原来的行列顺序。
ranks = tiedrank(values')';
ranks
subject_means = mean(ranks,2);
subject_means
rank_sums = sum(ranks,1);
rank_sums
[n,k] = size(ranks);
% MATLAB 用列依次展开，前8个秩都来自声音A。两个分组变量必须照同一顺序展开。
rank_values = ranks(:);
subject = repmat(sound.subject,k,1);
condition = repelem((1:k)',n);
sound_terms = {condition,subject};
[~,sound_a] = anovan(rank_values,sound_terms,'model','linear','sstype',1,'display','off');
[~,sound_b] = anovan(rank_values,{subject,condition},'model','linear','sstype',1,'display','off');
% 只取声音的平方和。这里分解的是秩变异，不用 anovan 的 F 代替 Friedman 检验。
SS_sound_first = sound_a{2,2};
SS_sound_last = sound_b{3,2};
SS_total = sum((rank_values-mean(rank_values)).^2);
SS_sound = sum((rank_sums-mean(rank_sums)).^2)/n;
SS_subject = k*sum((subject_means-mean(rank_values)).^2);
SS_remaining = SS_total-SS_sound-SS_subject;
rank_table = table(SS_total,SS_sound,SS_subject,SS_remaining);
rank_table

%% 5. 在这两个加性模型中，哪种顺序与Ⅱ、Ⅲ型吻合？
% 同样按组分、瘤系、剂量的顺序输入。这里只改 sstype，仍然没有交互项。
[~,tab2] = anovan(yd.response,first_terms,'model','linear','sstype',2,'display','off');
[~,tab3] = anovan(yd.response,first_terms,'model','linear','sstype',3,'display','off');
type_II = cell2mat(tab2(2:5,2));
type_III = cell2mat(tab3(2:5,2));
ss_comparison = table(source_name,first_SS,last_SS,type_II,type_III);
ss_comparison
% 将每个因素都按调整其他项后计算，三项加残差还能回到总平方和吗？
sum_of_adjusted_terms = sum(type_II);
sum_of_adjusted_terms
rss_mean
[~,sound2] = anovan(rank_values,sound_terms,'model','linear','sstype',2,'display','off');
[~,sound3] = anovan(rank_values,sound_terms,'model','linear','sstype',3,'display','off');
sound_comparison = table(round(SS_sound_first,4),round(SS_sound_last,4), ...
    round(sound2{2,2},4),round(sound3{2,2},4), ...
    'VariableNames',{'first','last','type_II','type_III'});
sound_comparison

%% 6. 有交互时，平均差怎样加权？
% 假设例。行分别为未涂层和涂层，列分别为未打磨和打磨，均数单位为 N。
% 每行两格的件数相同，各件独立且方差相同。n1、n2 是每行每格件数，
% 不是两列的总件数。这里只用均数和件数算平方和，不模拟原始数据或 P 值。
cell_means = [10 14; 20 16];
n_per_cell = [2;6];
differences = cell_means(:,2)-cell_means(:,1);
differences
% Ⅱ型主效应对应各行按件数比例加权。Ⅲ型在两个因素均用和为零的对比时等权。
weighted_difference = sum(n_per_cell.*differences)/sum(n_per_cell);
equal_difference = mean(differences);
weighted_difference
equal_difference

% 三个效应的平方和。I先A 与 I先B 是两种加入顺序，II、III 为调整后的结果。
n1 = n_per_cell(1);
n2 = n_per_cell(2);
row_means = mean(cell_means,2);
row_difference = row_means(2)-row_means(1);
interaction_difference = differences(2)-differences(1);
% A代表打磨，B代表涂层。两列里涂层比例相同，两个主效应正交，所以Ⅰ型交换次序结果不变。
% 每个对比只有1个自由度。对比值平方除以方差系数，得到该项的平方和。
% 每列有 n1+n2 件。两列均数相减时，方差系数为 1/(n1+n2) 加 1/(n1+n2)。
SS_A_I_first = weighted_difference^2/(2/(n1+n2));
SS_A_II = SS_A_I_first;
% 每行打磨差的方差系数为 2/n。两行等权时，每个系数乘 (1/2) 的平方，再相加。
SS_A_III = equal_difference^2/((2/n1+2/n2)/4);
% 涂层比较两行均数，件数分别为 2*n1 和 2*n2。两行里打磨件均占一半。
SS_B_I_first = row_difference^2/(1/(2*n1)+1/(2*n2));
SS_B_II = SS_B_I_first;
SS_B_III = SS_B_I_first;
% 交互作用比较两行的打磨差。两行独立，所以方差系数相加。
SS_AB = interaction_difference^2/(2/n1+2/n2);
effect_name = ["打磨A";"涂层B";"交互作用AB"];
ss_table = table(effect_name, ...
    [SS_A_I_first;SS_B_I_first;SS_AB], ...
    [SS_A_I_first;SS_B_I_first;SS_AB], ...
    [SS_A_II;SS_B_II;SS_AB], ...
    [SS_A_III;SS_B_III;SS_AB], ...
    'VariableNames',{'effect','I_first_A','I_first_B','type_II','type_III'});
ss_table

% 尝试将 n_per_cell 改为 [6;2] 后重跑本节。哪个平均差改变了？
