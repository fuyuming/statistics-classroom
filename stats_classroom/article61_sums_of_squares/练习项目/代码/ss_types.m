%% 1. 27名产妇，每个剂量组合有几人，平均镇痛多长时间？
% 本文件按 UTF-8 保存。用 MATLAB 打开“练习项目”，从第1节起按顺序运行。
% 数据来自颜艳、王彤主编《医学统计学》第5版第178—179页例11-2、表11-7。
% 需要 Statistics and Machine Learning Toolbox；四节共用本节创建的对象。
% 结果显示在命令窗口，可与“运行结果/MATLAB.txt”对照。脚本不保存文件。
% 第1节先核对字段和前6行，第2节比较27人的A药F值，第3、4节使用同一批26人。
if isfolder('数据')
    data_dir = '数据';
else
    data_dir = fullfile(fileparts(mfilename('fullpath')), '..', '数据');
end
pain = readtable(fullfile(data_dir,'analgesic.csv'));
field_names = pain.Properties.VariableNames;
field_names
% 逗号前选前6行，冒号保留全部列。
pain_head = pain(1:6,:);
pain_head
A = categorical(pain.A);
B = categorical(pain.B);
minutes = pain.duration;
% categorical 把剂量当作分类水平；double(A)、double(B)只是表格行列索引，
% 不表示剂量大小。crosstab 的两个输入是两个分类因素，输出每个组合的人数。
% A为mg，B为μg，duration为分钟。每行对应一名产妇。
counts27 = crosstab(A,B);
counts27
% accumarray 按 [A行,B列] 累计每格总分钟数，再除以人数得到九格均数。
cell27 = accumarray([double(A),double(B)],minutes)./counts27;
cell27
% 同一列内用5 mg组减去1 mg组，三个B剂量下相差26.67、−5.00和91.67分钟。
a_difference = cell27(3,:) - cell27(1,:);
a_difference
% 试一试。把第3行换成第2行，比较的A药剂量发生了什么变化？

%% 2. 每格3人时，四列A药的F值相同吗？
% anovan 是工具箱的多因素方差分析函数。第一个参数是镇痛时间，第二个参数列出因素。
% ~ 跳过第一个返回值并保留方差分析表。display 设为 off，避免弹出单独的结果窗口。
% interaction 同时拟合两个主效应和交互项。sstype 的1、2、3依次指定Ⅰ、Ⅱ、Ⅲ型。
% 交换顺序时要把第二张表的A药取回第一行。B先放时，原表第3、2、4行依次是A、B、交互项。
[~,ab27] = anovan(minutes,{A,B},'model','interaction','sstype',1,'display','off');
[~,ba27] = anovan(minutes,{B,A},'model','interaction','sstype',1,'display','off');
[~,ii27] = anovan(minutes,{A,B},'model','interaction','sstype',2,'display','off');
[~,iii27] = anovan(minutes,{A,B},'model','interaction','sstype',3,'display','off');
columns = {'A_first','B_first','II','III'};
rows = {'A','B','A_by_B'};
% 圆括号取出多行单元格，cell2mat 把其中的数字合成一列。花括号直接读取单格的值。
analgesic_27_ss = table(cell2mat(ab27(2:4,2)),cell2mat(ba27([3 2 4],2)), ...
    cell2mat(ii27(2:4,2)),cell2mat(iii27(2:4,2)), ...
    'VariableNames',columns,'RowNames',rows);
analgesic_27_ss
% anovan 返回表的第2、3、5、6、7列依次是SS、自由度、MS、F和P。
% 直接取A行的F，四列分别对应A先、B先、Ⅱ型、Ⅲ型；结果应为1×4表。
f_A27 = table(ab27{2,6},ba27{3,6},ii27{2,6},iii27{2,6}, ...
    'VariableNames',columns);
f_A27
f_A27_df = table(ab27{2,3},ab27{5,3}, ...
    'VariableNames',{'df_A','df_error'});
f_A27_df
% 用均方逐步核对：每列A的平方和除以2，误差平方和除以18。两者之比就是F。
msa_A27 = analgesic_27_ss{1,:} / ab27{2,3};
mse27 = ab27{5,2} / ab27{5,3};
% array2table 将算出的四个F排成有列名的表，和上面的软件输出一一比较。
f_A27_by_ms = array2table(msa_A27/mse27,'VariableNames',columns);
f_A27_by_ms
% 试一试。把上面取A行的第1行换为第2行，B的自由度也为2。四个F还相同吗？
% 交互项的P约为0.00647。即使有交互作用，27人每格人数相同时A的四个F仍相同。
interaction_test = table(ii27{4,6},ii27{4,7},'VariableNames',{'F','P'});
interaction_test

%% 3. 假设左上格少了105分钟这条记录，A药先放和后放差多少？
% 另一个105分钟属于不同剂量组合，不能一起排除。
no_record = pain.A == 1 & pain.B == 5 & minutes == 105;
omitted_row = pain(no_record,:);
omitted_row
% ~no_record 选中剩下的26人，原表 pain 保留27行。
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
% 同一批26人中，四列A的F也直接取原生anovan的A行；B先放时A在第3行。
f_A = table(ab{2,6},ba{3,6},ii{2,6},iii{2,6}, ...
    'VariableNames',columns);
f_A
% 保留原来的精度进行计算，另用两位小数与正文表3对照。
table3_F = array2table(round(f_A{1,:},2),'VariableNames',columns);
table3_F
f_A_df = table(ab{2,3},ab{5,3},'VariableNames',{'df_A','df_error'});
f_A_df
% A的自由度仍为2，误差自由度变为26−9＝17。四列都用完整模型的同一误差均方。
msa_A = analgesic_26_ss{1,:} / ab{2,3};
mse26 = ab{5,2} / ab{5,3};
f_A_by_ms = array2table(msa_A/mse26,'VariableNames',columns);
f_A_by_ms
% 计算A的Ⅱ型时调整B，Ⅲ型时同时调整B和交互项。
% A的四个F约为9.23、10.34、10.34、9.85。试比较B行的Ⅱ型与哪列相等。
% 依次核对只用总均数、只A、只B、A+B和含交互项的五个误差平方和。
% table 的每一列对应一个模型；先看列名，再用下一对象查看加入指定项后的RSS减少量。
% anovan 表的第二列是平方和。误差行在单因素表第3行、加性表第4行和含交互项的表第5行。
[~,onlyA] = anovan(y26,{a26},'model','linear','display','off');
[~,onlyB] = anovan(y26,{b26},'model','linear','display','off');
[~,additive] = anovan(y26,{a26,b26},'model','linear','display','off');
rss = table(sum((y26-mean(y26)).^2),onlyA{3,2},onlyB{3,2},additive{4,2},ab{5,2}, ...
    'VariableNames',{'mean_only','A_only','B_only','additive','interaction'});
rss
% 顺序平方和是加入前RSS减去加入后RSS：总均数→A、B→A+B、A+B→完整模型。
rss_drop = table(rss{1,1}-rss{1,2},rss{1,3}-rss{1,4},rss{1,4}-rss{1,5}, ...
    'VariableNames',{'A_first','A_after_B','interaction'});
rss_drop

%% 4. 按人平均和按剂量平均差多少？怎样核对Ⅲ型平方和？
% ./ 表示每一格的总和分别除以对应人数。
% 第一行第一格只有两人，第一行共有8人。比较三个格均数的等权平均和8人的平均。
cell26 = accumarray([double(a26),double(b26)],y26)./counts26;
cell26
% mean(cell26,2) 按行取三个B剂量格均数；第一行三格各有2、3、3人，这里每格仍各占1/3。
row26 = mean(cell26,2);
row26
% 直接按人平均时，第一行只有8名产妇；两种平均回答的问题不同。
% double(a26)==1 指第一个剂量水平。改为2后，按人平均和 row26(2) 还相等吗？
first_by_person = mean(y26(double(a26)==1));
first_by_person
% 每行三个格均数独立，各乘1/3。sum(...,2) 按行求三个1/n；除以9是等权平均的方差系数。
% 取倒数作为精度权重，counts26 的第一行体现缺1人后的较低精度。
precision = 9./sum(1./counts26,2);
precision
center = sum(precision.*row26)/sum(precision);
center
% .^2 分别对三个偏差求平方，.* 逐行乘精度权重，最后将三项加起来。
ss_A_III = sum(precision.*(row26-center).^2);
ss_A_III
% 这里的平方和与analgesic_26_ss的A行III列核对；两者应同为7274.72。
