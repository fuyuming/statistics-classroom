%% 1. 30人的资料，交换补充剂和区组，结果相同吗？
% 用 MATLAB 打开“练习项目”，从第1节起按顺序运行。需要 Statistics and Machine Learning Toolbox。
% 整份运行时，run 会临时进入代码目录。下面同时兼顾从项目目录分节运行的情形。
if isfolder('数据')
    data_dir = '数据';
else
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '数据');
end
birth = readtable(fullfile(data_dir,'birth_weight.csv'));
% 区组编号只作分类标记。每行是一名孕妇的补充剂信息与新生儿出生体重。
S = categorical(birth.supplement);
B = categorical(birth.block);
y = birth.weight;
% crosstab 只用第一个返回值，数每一格有几人。应为10行3列，每格1人。
counts30 = crosstab(B,S);
counts30
% 每格只有1人。行对应原始区组编号，列对应 A、B、C。mean(cell1,2) 横向求均数。
% 末行是各列均数，右下角是全部30人的总均数。只在展示时四舍五入。
cell1 = accumarray([birth.block,double(S)],y);
table1 = array2table(round([cell1, mean(cell1,2); mean(cell1,1), mean(y)],2), ...
    'VariableNames',{'A','B','C','Mean'}, ...
    'RowNames',[compose('Block%d',(1:10)'); {'Mean'}]);
table1
% linear 指只放主效应，sstype 指定平方和类型，off 关闭图窗。第二个返回值是分析表。
[~,s30] = anovan(y,{S,B},'model','linear','sstype',1,'display','off');
[~,b30] = anovan(y,{B,S},'model','linear','sstype',1,'display','off');
% 第一行是标题，第2、3行是两个因素，第4行是误差。第2列为平方和。
% 对照两张表的同一个因素。补充剂在第一张表排第2行，在第二张表排第3行。
birth_weight_30 = table(s30{2,2},b30{3,2},s30{4,2},b30{4,2}, ...
    'VariableNames',{'S_first','S_last','RSS_first','RSS_last'});
birth_weight_30

%% 2. 假设第1区组的A少一份记录，再交换顺序
% 表里有两个3300。用区组和补充剂定位，先看到第1区组A这条记录，再取其余29人。
omit = birth.block == 1 & S == 'A';
birth(omit,:)
y29 = y(~omit);
s = S(~omit);
b = B(~omit);
counts29 = crosstab(b,s);
counts29
% 第1区组只剩B、C，用两条记录的均数说明缺失后的区组信息。
block1_BC_mean = mean(y29(b == '1'));
block1_BC_mean
[~,s29] = anovan(y29,{s,b},'model','linear','sstype',1,'display','off');
[~,b29] = anovan(y29,{b,s},'model','linear','sstype',1,'display','off');
% 同一批人，最终模型相同，RSS不变。只看同一行在两种计算顺序下的变化。
birth_weight_29_order = table(cell2mat(s29(2:4,2)),cell2mat(b29([3 2 4],2)), ...
    'VariableNames',{'S_first','S_last'},'RowNames',{'supplement','block','RSS'});
birth_weight_29_order

%% 3. 这两个补充剂平方和分别是哪一步减少的残差平方和？
% 只用总均数时，残差是每个人的体重减总均数。只有一个因素时，各组用本组均数预测。
rss0 = sum((y29-mean(y29)).^2);
[~,onlyS] = anovan(y29,{s},'model','linear','display','off');
[~,onlyB] = anovan(y29,{b},'model','linear','display','off');
% 只放一个因素时，误差在第3行。两个因素的加性模型中，误差在第4行。
rssS = onlyS{3,2};
rssB = onlyB{3,2};
rssBoth = b29{4,2};
rss = table(rss0,rssS,rssB,rssBoth);
rss
% 前者从总均数出发，后者先考虑区组。比较Ⅱ型和Ⅲ型分别接近哪个数。
[~,type2] = anovan(y29,{s,b},'model','linear','sstype',2,'display','off');
[~,type3] = anovan(y29,{s,b},'model','linear','sstype',3,'display','off');
birth_weight_adjusted_ss = table(rss0-rssS,rssB-rssBoth,type2{2,2},type3{2,2}, ...
    'VariableNames',{'S_first','S_last','II','III'});
birth_weight_adjusted_ss

%% 4. 27名产妇，交互作用显著时三类平方和会不同吗？
pain = readtable(fullfile(data_dir,'analgesic.csv'));
% 两个剂量因素按类别比较。第1个因素为A药，第2个为B药，结局是分钟。
A = categorical(pain.A);
Bdrug = categorical(pain.B);
minutes = pain.duration;
counts27 = crosstab(A,Bdrug);
counts27
% interaction 同时拟合两个主效应和交互项。这里的Ⅲ型对应对另一因素各水平等权平均。
[~,ab27] = anovan(minutes,{A,Bdrug},'model','interaction','sstype',1,'display','off');
[~,ba27] = anovan(minutes,{Bdrug,A},'model','interaction','sstype',1,'display','off');
[~,ii27] = anovan(minutes,{A,Bdrug},'model','interaction','sstype',2,'display','off');
[~,iii27] = anovan(minutes,{A,Bdrug},'model','interaction','sstype',3,'display','off');
% 交换顺序后，第二张表的A在第3行，B在第2行。交互项始终在第4行。
columns = {'A_first','B_first','II','III'};
rows = {'A','B','A_by_B'};
analgesic_27_ss = table(cell2mat(ab27(2:4,2)),cell2mat(ba27([3 2 4],2)), ...
    cell2mat(ii27(2:4,2)),cell2mat(iii27(2:4,2)), ...
    'VariableNames',columns,'RowNames',rows);
analgesic_27_ss
% 第6、7列依次是F和P。先找交互项行，再核对正文表4之后的检验。
interaction_test = table(ii27{4,6},ii27{4,7},'VariableNames',{'F','P'});
interaction_test

%% 5. 左上格的105分钟没有记录，其余26人的结果怎样？
% 另一个105分钟不能一起排除。该格现在2人，另外8格仍各3人。
no_record = pain.A == 1 & pain.B == 5 & minutes == 105;
pain(no_record,:)
a26 = A(~no_record);
b26 = Bdrug(~no_record);
y26 = minutes(~no_record);
counts26 = crosstab(a26,b26);
counts26
[~,ab] = anovan(y26,{a26,b26},'model','interaction','sstype',1,'display','off');
[~,ba] = anovan(y26,{b26,a26},'model','interaction','sstype',1,'display','off');
[~,ii] = anovan(y26,{a26,b26},'model','interaction','sstype',2,'display','off');
[~,iii] = anovan(y26,{a26,b26},'model','interaction','sstype',3,'display','off');
analgesic_26_ss = table(cell2mat(ab(2:4,2)),cell2mat(ba([3 2 4],2)), ...
    cell2mat(ii(2:4,2)),cell2mat(iii(2:4,2)), ...
    'VariableNames',columns,'RowNames',rows);
analgesic_26_ss
% 累计每格的总分钟数，逐格除以人数。每行三格等权平均，再和按产妇人数算的第一行比较。
cell26 = accumarray([double(a26),double(b26)],y26)./counts26;
row26 = mean(cell26,2);
row26
first_by_person = mean(y26(double(a26)==1));
first_by_person
% 三个独立格均数等权平均后，方差系数为三个1/n的和除以9。按估计精度合并三行。
precision = 9./sum(1./counts26,2);
center = sum(precision.*row26)/sum(precision);
ss_A_III = sum(precision.*(row26-center).^2);
ss_A_III

%% 6. 回到29人的补充剂检验
% 分子是调整区组后的补充剂均方，分母是完整加性模型的误差均方。
% s 是第一个因素，读 type2 的第2行。第2、6、7列分别是平方和、F和P。
birth_weight_29_test = table(type2{2,2},type2{2,6},type2{2,7}, ...
    'VariableNames',{'SS','F','P'});
birth_weight_29_test
