%% 1. 27名产妇，先看每个剂量组合有几人和均数
% 用 MATLAB 打开“练习项目”，从第1节起按顺序运行。需要 Statistics and Machine Learning Toolbox。
if isfolder('数据')
    data_dir = '数据';
else
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '数据');
end
pain = readtable(fullfile(data_dir,'analgesic.csv'));
A = categorical(pain.A);
B = categorical(pain.B);
minutes = pain.duration;
% crosstab 数每个剂量组合有几人，应为3×3且每格3人。
counts27 = crosstab(A,B);
counts27
% 累计每格总分钟数再除以人数，得到九格均数。
cell27 = accumarray([double(A),double(B)],minutes)./counts27;
cell27

%% 2. 27人四列平方和、交互作用的F和P
% interaction 同时拟合两个主效应和交互项。sstype 的1、2、3依次指定Ⅰ、Ⅱ、Ⅲ型。
% 交换顺序时要把第二张表的A药取回第一行。B先放时，原表第3、2、4行依次是A、B、交互项。
[~,ab27] = anovan(minutes,{A,B},'model','interaction','sstype',1,'display','off');
[~,ba27] = anovan(minutes,{B,A},'model','interaction','sstype',1,'display','off');
[~,ii27] = anovan(minutes,{A,B},'model','interaction','sstype',2,'display','off');
[~,iii27] = anovan(minutes,{A,B},'model','interaction','sstype',3,'display','off');
columns = {'A_first','B_first','II','III'};
rows = {'A','B','A_by_B'};
analgesic_27_ss = table(cell2mat(ab27(2:4,2)),cell2mat(ba27([3 2 4],2)), ...
    cell2mat(ii27(2:4,2)),cell2mat(iii27(2:4,2)), ...
    'VariableNames',columns,'RowNames',rows);
analgesic_27_ss
% 第6、7列依次是F和P，先找交互项行。
interaction_test = table(ii27{4,6},ii27{4,7},'VariableNames',{'F','P'});
interaction_test

%% 3. 左上格删去105分钟后，比较两种顺序、Ⅱ型和Ⅲ型
% 另一个105分钟属于不同剂量组合，不能一起排除。
no_record = pain.A == 1 & pain.B == 5 & minutes == 105;
pain(no_record,:)
a26 = A(~no_record);
b26 = B(~no_record);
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
% 依次核对只用总均数、只A、只B、A+B和含交互的五个误差平方和。
% anovan 表的第二列是平方和。误差行在单因素表第3行、加性表第4行和含交互项的表第5行。
[~,onlyA] = anovan(y26,{a26},'model','linear','display','off');
[~,onlyB] = anovan(y26,{b26},'model','linear','display','off');
[~,additive] = anovan(y26,{a26,b26},'model','linear','display','off');
rss = table(sum((y26-mean(y26)).^2),onlyA{3,2},onlyB{3,2},additive{4,2},ab{5,2}, ...
    'VariableNames',{'mean_only','A_only','B_only','additive','interaction'});
rss

%% 4. 两种平均与精度加权，核算A主效应的Ⅲ型平方和
% 第一行第一格只有两人，第一行共有8人。比较三个格均数的等权平均和8人的平均。
cell26 = accumarray([double(a26),double(b26)],y26)./counts26;
cell26
row26 = mean(cell26,2);
row26
first_by_person = mean(y26(double(a26)==1));
first_by_person
% 每行三个格均数独立，各乘1/3。方差系数为三个1/n之和除以9，取倒数作为精度权重。
precision = 9./sum(1./counts26,2);
precision
center = sum(precision.*row26)/sum(precision);
center
% 给行平均的偏差平方乘以各行精度，三项相加后与第3节A行的III列核对。
ss_A_III = sum(precision.*(row26-center).^2);
ss_A_III
