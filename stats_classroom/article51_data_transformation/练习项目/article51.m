%% 统计课堂51：数据变换、log ANOVA与秩检验（MATLAB R2025a）
% 数据为ng/mL的15个教学样本，三组各5个独立观测，行号不配对。

% 先把Current Folder设为“第51篇练习”，再从第1节依次运行。
% 第1—5节复现正文，第6节为换单位练习；%开头是注释。
% 第2、6节需调用R，安装与路径配置见README。

%% 1. 读取数据与原值描述
project_dir = fileparts(mfilename('fullpath'));
csv_path = fullfile(project_dir,'数据.csv');
if ~isfile(csv_path)
    project_dir = pwd;
    csv_path = fullfile(project_dir,'数据.csv');
end
d = readtable(csv_path,'TextType','string');
% d是数据表，d.value取浓度列，d.group取组别列。
v = d.value;
groups = d.group;
assert(isequal(sort(unique(groups)),["A";"B";"C"]),'组别应为A、B、C。');
assert(all(isfinite(v)) && all(v>0),'浓度必须是有限正值。');
assert(all(groupcounts(categorical(groups))>=3) && all(groupcounts(categorical(groups))<=5000),'Shapiro要求每组3至5000个观察。');
disp(d)
% groups==g产生筛选条件；括号()选出本组观测。var默认除以n−1。
raw_variances = zeros(3,1);
labels = ["A";"B";"C"];
for j = 1:3
    raw_variances(j) = var(v(groups==labels(j)));
end
fprintf('原值最大/最小样本方差比=%.6f\n',max(raw_variances)/min(raw_variances));
for g = ["A","B","C"]
    x = v(groups==g);
    fprintf('%s: n=%d, mean=%.6f, variance=%.6f\n',g,numel(x),mean(x),var(x));
end
raw_diff = mean(v(groups=="A"))-mean(v(groups=="B"));
fprintf('原尺度A-B均数差=%.6f ng/mL\n',raw_diff);

%% 2. 原值/ln值 Shapiro-Wilk 与 log 方差
d.ln_value = log(v);
% MATLAB R2025a没有内置swtest；此处透明调用项目内R原生shapiro.test。
% 下面是R后端配置与调用，可先整节运行；路径无需写进统计计算。
% system执行外部命令；status=0表示调用成功，sw保存R算出的W和P。
rscript_cmd = getenv('ARTICLE51_RSCRIPT');
if isempty(rscript_cmd)
    rscript_cmd = 'Rscript';
end
backend = fullfile(project_dir,'shapiro_check.R');
temp_csv = [tempname,'.csv'];
quoted_r = ['"',strrep(rscript_cmd,'"','\"'),'"'];
quoted_backend = ['"',strrep(backend,'"','\"'),'"'];
quoted_input = ['"',strrep(csv_path,'"','\"'),'"'];
quoted_output = ['"',strrep(temp_csv,'"','\"'),'"'];
command = sprintf('%s %s %s %s',quoted_r,quoted_backend,quoted_input,quoted_output);
[status,command_output] = system(command);
if status ~= 0
    error('Shapiro-Wilk后端失败。请安装R并设置ARTICLE51_RSCRIPT；输出：%s',command_output);
end
sw = readtable(temp_csv,'TextType','string');
delete(temp_csv);
disp(sw)
log_variances = zeros(3,1);
for j = 1:3
    log_variances(j) = var(d.ln_value(groups==labels(j)));
end
fprintf('ln值最大/最小样本方差比=%.6f\n',max(log_variances)/min(log_variances));
% 对照两个方差比，并结合正文Q–Q图；不能只看Shapiro的P值。
for g = ["A","B","C"]
    raw_row = sw.group==g & sw.scale=="raw";
    log_row = sw.group==g & sw.scale=="ln";
    fprintf('%s 原值: W=%.11f, P=%.11f\n',g,sw.W(raw_row),sw.p(logical(raw_row)));
    fprintf('%s ln值: W=%.11f, P=%.11f\n',g,sw.W(logical(log_row)),sw.p(logical(log_row)));
    z = d.ln_value(groups==g);
    fprintf('%s ln方差=%.12f\n',g,var(z));
end
disp('P>.05表示未拒绝正态性零假设；n=5检出力有限，不证明总体正态，也不按P值自动选变换。')

%% 3. 三组 log ANOVA：手算分解与anova1原生核对
% 按log正态同方差模型演算；Shapiro用于诊断，不作自动筛选。
% SS为平方和，df为自由度，MS为均方；MSE3是三组共同的误差均方。
labels = ["A";"B";"C"];
grand_log_mean = mean(d.ln_value);
group_log_means = zeros(3,1);
group_counts = zeros(3,1);
SS_between = 0;
SS_within = 0;
for j=1:3
    z = d.ln_value(groups==labels(j));
    group_counts(j) = numel(z);
    group_log_means(j) = mean(z);
    SS_between = SS_between + group_counts(j)*(group_log_means(j)-grand_log_mean)^2;
    SS_within = SS_within + sum((z-group_log_means(j)).^2);
end
df_between = 2;
df_within = numel(v)-3;
MS_between = SS_between/df_between;
MSE3 = SS_within/df_within;
F_value = MS_between/MSE3;
% upper取F分布右尾概率；anova1中的off关闭自动作图。
F_p = fcdf(F_value,df_between,df_within,'upper');
fprintf('log总均值=%.12f\n',grand_log_mean);
fprintf('SS_between=%.12f df_between=%d MS_between=%.12f\n',SS_between,df_between,MS_between);
fprintf('SS_within=%.12f df_within=%d MSE=%.12f\n',SS_within,df_within,MSE3);
fprintf('F=%.12f 右尾P=%.12f\n',F_value,F_p);
p_native_anova = anova1(d.ln_value,groups,'off');
% assert只核对两种算法是否一致；无报错即通过，不是显著性判断。
assert(abs(p_native_anova-F_p)<1e-12);
fprintf('原生anova1右尾P=%.12f\n',p_native_anova);

%% 4. 反变换几何均数与预先指定A/B的等方差t区间
for g = ["A","B","C"]
    z = d.ln_value(groups==g);
    fprintf('%s 几何均数=%.6f ng/mL\n',g,exp(mean(z)));
end
la = d.ln_value(groups=="A");
lb = d.ln_value(groups=="B");
% ttest2为两独立组；Vartype=equal只合并A、B的方差；Alpha=.05给95%区间。
% ~略去是否拒绝零假设的输出，保留P、log差区间和t统计量。
[~,p_native_t,ci_native_t,stats_t] = ttest2(la,lb,'Vartype','equal','Alpha',0.05);
% exp(组log均值)为几何均数；exp(A−B的log差)为A/B几何均数比。
% 区间两个端点也分别取exp；比值相等的参照为1。
D = mean(la)-mean(lb);
GMR = exp(D);
GMR_CI = exp(ci_native_t);
fprintf('A/B log差=%.7f df=%d t=%.7f 双侧P=%.7f\n',D,stats_t.df,stats_t.tstat,p_native_t);
fprintf('log差95%% CI=(%.6f, %.6f)\n',ci_native_t(1),ci_native_t(2));
fprintf('A/B几何均数比=%.6f 95%% CI=(%.6f, %.6f)\n',GMR,GMR_CI(1),GMR_CI(2));

%% 5. Kruskal-Wallis：原值与ln值的原生核对
% off关闭秩检验自动作图；花括号{}从结果表取出数值。
[p_raw_kw,raw_kw_table,~] = kruskalwallis(v,groups,'off');
[p_log_kw,log_kw_table,~] = kruskalwallis(d.ln_value,groups,'off');
% 表第2行第5列为原生Kruskal-Wallis统计量；P为卡方渐近P。
raw_kw_H = raw_kw_table{2,5};
log_kw_H = log_kw_table{2,5};
fprintf('原值KW：H=%.10f 原生P=%.10f\n',raw_kw_H,p_raw_kw);
fprintf('ln值KW：H=%.10f 原生P=%.10f\n',log_kw_H,p_log_kw);
disp('零假设是各组同分布；只有形状与离散程度相同时才解释为位置/中位数差异。')

%% 6. 单位变式：×1000后重算log ANOVA、GMR、CI和Shapiro
% 另建变量保留原数据。先猜测：单位改变后，哪些结果应随之变化？
v1000 = 1000*v;
logv1000 = log(v1000);
p_anova1000 = anova1(logv1000,groups,'off');
la1000 = logv1000(groups=="A");
lb1000 = logv1000(groups=="B");
[~,p_t1000,ci_t1000] = ttest2(la1000,lb1000,'Vartype','equal','Alpha',0.05);
GMR1000 = exp(mean(la1000)-mean(lb1000));
GMR_CI1000 = exp(ci_t1000);
fprintf('×1000后log ANOVA原生P=%.12f\n',p_anova1000);
fprintf('×1000后GMR=%.6f CI=(%.6f, %.6f)\n',GMR1000,GMR_CI1000(1),GMR_CI1000(2));
[p_raw1000,raw1000_table,~] = kruskalwallis(v1000,groups,'off');
[p_log1000,log1000_table,~] = kruskalwallis(logv1000,groups,'off');
fprintf('×1000后KW原值H=%.10f P=%.10f；ln值H=%.10f P=%.10f\n',raw1000_table{2,5},p_raw1000,log1000_table{2,5},p_log1000);
% 以下assert带微小浮点容差，核对换单位前后的关系。
assert(abs(p_anova1000-F_p)<1e-12);
assert(abs(p_t1000-p_native_t)<1e-12 && max(abs(ci_t1000-ci_native_t))<1e-12);
assert(abs(GMR1000-GMR)<1e-12 && max(abs(GMR_CI1000-GMR_CI))<1e-12);
% 换单位后重新调用同一Shapiro后端，并与原结果逐项核对。
scaled_input = [tempname,'.csv'];
scaled_output = [tempname,'.csv'];
scaled_data = table(groups,v1000,'VariableNames',{'group','value'});
writetable(scaled_data,scaled_input);
quoted_scaled_input = ['"',strrep(scaled_input,'"','\"'),'"'];
quoted_scaled_output = ['"',strrep(scaled_output,'"','\"'),'"'];
[scaled_status,scaled_command_output] = system(sprintf('%s %s %s %s',quoted_r,quoted_backend,quoted_scaled_input,quoted_scaled_output));
if scaled_status ~= 0
    delete(scaled_input);
    error('换单位后的Shapiro后端失败：%s',scaled_command_output);
end
sw1000 = readtable(scaled_output,'TextType','string');
delete(scaled_input);
delete(scaled_output);
disp(sw1000)
assert(max(abs(sw1000.W-sw.W))<1e-10 && max(abs(sw1000.p-sw.p))<1e-10);
raw_diff1000 = mean(v1000(groups=="A"))-mean(v1000(groups=="B"));
fprintf('换单位后A-B均数差=%.6f pg/mL\n',raw_diff1000);
assert(abs(raw_diff1000-1000*raw_diff)<1e-10 && abs(p_raw1000-p_raw_kw)<1e-10 && abs(p_log1000-p_log_kw)<1e-10);
disp('单位练习通过：原尺度差换单位；log ANOVA、GMR/CI与SW结论不变。')
