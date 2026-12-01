%% 0. 参数与路径：请先从此节运行
% 统计课堂49 · Tukey–Kramer比较不等组量，Tukey HSD与SNK比较整族误报。MATLAB Current Folder设为项目根目录后运行。
unit_text=getenv('UNIT_SCALE');
if isempty(unit_text)
    UNIT_SCALE=1;
else
    UNIT_SCALE=str2double(unit_text);
end
SAVE_RESULTS=strcmpi(getenv('SAVE_RESULTS'),'TRUE');

here=fileparts(mfilename('fullpath'));
root=pwd;
if ~exist(fullfile(root,'data','scaffold.csv'),'file')
    root=fullfile(here,'..');
end;
addpath(fullfile(root,'code'));
out=fullfile(root,'results','MATLAB');

if SAVE_RESULTS && ~exist(out,'dir')
    mkdir(out);
end
save_table=@(x,name) write_if(x,fullfile(out,name),SAVE_RESULTS);

%% 1. 等n支架汇总：从原始20个观测计算
raw=readtable(fullfile(root,'data','scaffold.csv'));
raw.modulus=raw.modulus*UNIT_SCALE;

groups=unique(raw.group,'stable');
means=zeros(numel(groups),1);
ns_equal=zeros(numel(groups),1);

for a=1:numel(groups)
    ix=strcmp(raw.group,groups{a});
    means(a)=mean(raw.modulus(ix));
    ns_equal(a)=sum(ix);
end
N=height(raw);
k=numel(groups);
df=N-k;
SSE=0;

for a=1:k
    ix=strcmp(raw.group,groups{a});
    SSE=SSE+sum((raw.modulus(ix)-means(a)).^2);
end
MSE=SSE/df;
qscale=sqrt(MSE/ns_equal(1));
q13_obs=abs(means(1)-means(3))/qscale;
qcrit=studentized_range_inv(.95,k,df);
HSD=qcrit*qscale;

disp(table(string(groups),means,ns_equal,'VariableNames',{'group','mean','n'}));
fprintf('MSE %.10f df %d\n',MSE,df);

save_table(table(string(groups),means,ns_equal,'VariableNames',{'group','mean','n'}),'section1_equal_summary.csv');

%% 2. Q2与Q4右尾
q2_tail=2*tcdf(-q13_obs/sqrt(2),df);
q4_tail=studentized_range_cdf(q13_obs,k,df,'upper');

section2=table([2;k],[q13_obs;q13_obs],[q2_tail;q4_tail],'VariableNames',{'nmeans','q','right_tail'});
fprintf('同一q门槛，指定一对与全部组对的参照概率不同。\n');
disp(section2);
save_table(section2,'section2_q2_q4.csv');

%% 3. 全局零假设模拟：独立标准正态和卡方尺度
B=100000;
rng(20261130);
Z=randn(B,4);
den=sqrt(chi2rnd(df,B,1)/df);

q13_sim=abs(Z(:,1)-Z(:,3))./den;
qmax_sim=(max(Z,[],2)-min(Z,[],2))./den;
single_t_cut=sqrt(2)*tinv(.975,df);

event_matrix=[q13_sim>=q13_obs,qmax_sim>=q13_obs,qmax_sim>qcrit,qmax_sim>=single_t_cut];
estimate=mean(event_matrix,1)';
theory=[q2_tail;q4_tail;.05;studentized_range_cdf(single_t_cut,k,df,'upper')];

section3=table(string({'q13>=observed';'maxq>=observed';'maxq>qcrit';'all_single_t'}),estimate,theory,sqrt(estimate.*(1-estimate)/B),'VariableNames',{'event','estimate','theory','mc_se'});
disp(section3);
save_table(section3,'section3_simulation.csv');

%% 4. 正文一、二节：从表1的试件值算Tukey–Kramer的q、区间和调整P（表2）
raw_unequal=readtable(fullfile(root,'data','scaffold_unequal.csv'));
raw_unequal.modulus=raw_unequal.modulus*UNIT_SCALE;
groups_unequal=unique(raw_unequal.group,'stable'); k_unequal=numel(groups_unequal);
means_unequal=zeros(k_unequal,1); ns=zeros(k_unequal,1); sse_group=zeros(k_unequal,1);
for a=1:k_unequal
    ix=strcmp(raw_unequal.group,groups_unequal{a});
    x=raw_unequal.modulus(ix);
    means_unequal(a)=mean(x); ns(a)=sum(ix); sse_group(a)=sum((x-means_unequal(a)).^2);
end
N_unequal=height(raw_unequal); df_unequal=N_unequal-k_unequal; SSE_unequal=sum(sse_group); MSE_unequal=SSE_unequal/df_unequal;
grand_unequal=mean(raw_unequal.modulus);
ss_between_unequal=sum(ns.*(means_unequal-grand_unequal).^2);
F_unequal=(ss_between_unequal/(k_unequal-1))/MSE_unequal;
fprintf('表1：总均数 %.6f 组间平方和 %.6f F %.6f\n',grand_unequal,ss_between_unequal,F_unequal);
qcrit_unequal=studentized_range_inv(.95,k_unequal,df_unequal);
unequal_summary=table(string(groups_unequal),ns,means_unequal,sse_group,'VariableNames',{'group','n','mean','SSE_group'});
fprintf('不等n原始表汇总：N %d SSE %.10f df(MSE) %d MSE %.10f\n',N_unequal,SSE_unequal,df_unequal,MSE_unequal);
disp(unequal_summary);
save_table(unequal_summary,'section4_unequal_summary.csv');
rows=zeros(k_unequal*(k_unequal-1)/2,12);
z=1;

for i=1:k_unequal-1
    for j=i+1:k_unequal
        diff=means_unequal(i)-means_unequal(j);
        se=sqrt(MSE_unequal*(1/ns(i)+1/ns(j)));
        q_scale=se/sqrt(2);
        q=abs(diff)/q_scale; % Tukey学生化极差统计量（本对差值/本对q分母）
        crit_diff=qcrit_unequal*q_scale;

        rows(z,:)=[i,j,ns(i),ns(j),diff,se,q_scale,q,studentized_range_cdf(q,k_unequal,df_unequal,'upper'),qcrit_unequal,crit_diff,diff-crit_diff];
        z=z+1;

    end
end
% 额外的upper列与下界按行补齐，确保学生可见完整区间。
section4=array2table(rows,'VariableNames',{'i','j','n_i','n_j','diff','se','q_scale','q','p_tukey','q_critical','crit_diff','lower'});
section4.upper=section4.diff+section4.crit_diff;
section4.pair=string(groups_unequal(section4.i))+"-"+string(groups_unequal(section4.j));
disp('表2：q_scale是本对的q分母，q_critical是各对共用的q临界值。');
disp(section4);
save_table(section4,'section4_tukey_kramer.csv');

%% 5. 单位变换结果
measure_unit=string('MPa');
if UNIT_SCALE==1000
    measure_unit=string('kPa');
end;
diff13=means(1)-means(3);
se13=sqrt(MSE*(1/ns_equal(1)+1/ns_equal(3)));
section5=table(string({'diff_A1_A3';'SE_A1_A3';'MSE';'HSD';'q13';'p_tukey'}),[diff13;se13;MSE;HSD;q13_obs;q4_tail],[repmat(measure_unit,2,1);measure_unit+"²";measure_unit;"无量纲";"无量纲"],'VariableNames',{'quantity','value','unit'});
disp(section5);
save_table(section5,'section5_units.csv');

% SNK的父区间已带更外层限制；step取所有包含当前两端点区间的最大局部P。
%% 6. 观察题SNK：逐步门控
[~,ord]=sort(means,'descend');
crit_snk=NaN(1,4);
for rr=2:4
    crit_snk(rr)=studentized_range_inv(.95,rr,df);
end;
rej=false(k,k);
rows=[];
z=1;

for r=4:-1:2
    for i=1:(k-r+1)
        j=i+r-1;
        q=(means(ord(i))-means(ord(j)))/qscale;
        lp=studentized_range_cdf(q,r,df,'upper');
        gate=(i==1||rej(i-1,j))&&(j==k||rej(i,j+1));
        rr=gate&&(q>crit_snk(r));
        rej(i,j)=rr;
        rows(z,:)=[i,j,r,q,lp,rr];
        z=z+1;
    end
end
snk=rows;
step=zeros(size(snk,1),1);
for a=1:size(snk,1)
    step(a)=max(snk(snk(:,1)<=snk(a,1)&snk(:,2)>=snk(a,2),5));
end
SNK_observed=table(snk(:,1),snk(:,2),snk(:,3),snk(:,4),snk(:,5),step,logical(snk(:,6)),'VariableNames',{'i','j','r','q','local_p','step_p','reject'});
SNK_observed.pair=string(groups(ord(SNK_observed.i)))+"-"+string(groups(ord(SNK_observed.j)));
fprintf('局部P与逐步门控水平分开解释，不称强FWER调整P。\n');
disp(SNK_observed);
save_table(SNK_observed,'SNK_observed.csv');

% 原组标签随样本均数排序；只有真实相等的端点被拒绝才计误报。
%% 7. 正文三、四节：Tukey HSD与SNK怎样逐轮计误报（表3）
B=100000;
model_n=5;
model_df=4*(model_n-1);
model_crit=NaN(1,4);
for r=2:4
    model_crit(r)=studentized_range_inv(.95,r,model_df);
end
rng(20261130);
Z=randn(B,4);
U=chi2rnd(model_df,B,1);
model_sigma=UNIT_SCALE;
cluster_gap=4*UNIT_SCALE;
scale_q=model_sigma*sqrt(U/model_df/model_n);
[~, count_equal]=snk_case_mat([0 0 0 0],Z,scale_q,model_crit,model_crit(4),model_sigma,model_n);
[~, count_clusters]=snk_case_mat([0 0 cluster_gap cluster_gap],Z,scale_q,model_crit,model_crit(4),model_sigma,model_n);
fwer=table(string({'全相等';'两簇分别相等'}), [B; B], ...
    [count_equal(1); count_clusters(1)], [count_equal(2); count_clusters(2)], ...
    'VariableNames',{'scenario','rounds','Tukey_false_rounds','SNK_false_rounds'});
fwer.Tukey=fwer.Tukey_false_rounds/B;
fwer.SNK=fwer.SNK_false_rounds/B;
fwer.Tukey_mc_se=sqrt(fwer.Tukey.*(1-fwer.Tukey)/B);
fwer.SNK_mc_se=sqrt(fwer.SNK.*(1-fwer.SNK)/B);
fprintf('表3：每种方法每轮只记0或1。误报轮数除以总轮数，就是该方法的整族误报率估计。\n');
disp(fwer);
save_table(fwer,'FWER_scenarios.csv');


% 完整四组门槛下，一对真零的尾概率与两对联合误报上界。
null_pair_tail=studentized_range_cdf(model_crit(4),2,model_df,'upper');
partial_bound=table(null_pair_tail,2*null_pair_tail,'VariableNames',{'single_true_pair','two_pair_union_bound'});
disp(partial_bound);
save_table(partial_bound,'partial_null_bound.csv');

%% 8. 正文第五节：用三篇论文的源表复算四个比较
study_raw = readtable(fullfile(root,'data','study_figures.csv'), ...
    'Delimiter',',','VariableNamingRule','preserve','TextType','string');
comparisons = [
    "Zhang",   "D1",                 "Control",            "Tukey–Kramer";
    "Mohanty", "HADF EFF + scramble","HADF",               "Tukey HSD";
    "Murao",   "IEL-pretreated PMNs","Sham",               "SNK";
    "Murao",   "IEL-pretreated PMNs","IEL-untreated PMNs", "SNK"
];
study_rows = cell(size(comparisons,1),1);
for idx = 1:size(comparisons,1)
    study = comparisons(idx,1);
    first = comparisons(idx,2);
    second = comparisons(idx,3);
    method = comparisons(idx,4);
    values = study_raw(study_raw.study == study,:);
    [groups,~,group_index] = unique(values.group);
    sizes = accumarray(group_index,1);
    group_means = accumarray(group_index,values.value,[],@mean);
    k_study = numel(groups);
    df_study = height(values) - k_study;
    sse_study = sum((values.value - group_means(group_index)).^2);
    mse = sse_study / df_study;
    i = find(groups == first);
    j = find(groups == second);
    n_i = sizes(i);
    n_j = sizes(j);
    diff = group_means(i) - group_means(j);
    q_scale = sqrt(mse * (1/n_i + 1/n_j) / 2);
    q = abs(diff) / q_scale;

    span = k_study;
    outer_pass = true;
    if method == "SNK"
        % 图5J的三组样本量相等，先按均数排序，再确定当前组对的跨度。
        assert(k_study == 3 && all(sizes == sizes(1)), '图5J的这个SNK演算适用于三个等组量组。');
        [~,ordered] = sort(group_means);
        span = abs(find(ordered == i) - find(ordered == j)) + 1;
        outer_q = (max(group_means) - min(group_means)) / q_scale;
        outer_pass = span == k_study || outer_q > studentized_range_inv(.95,k_study,df_study);
    end
    q_critical = studentized_range_inv(.95,span,df_study);
    reject = outer_pass && q > q_critical;
    tail_p = studentized_range_cdf(q,span,df_study,'upper');
    p_tukey_report = string(missing);
    p_local_snk = NaN;
    if method == "SNK"
        if outer_pass
            p_local_snk = tail_p;
        end
    elseif tail_p < 0.0001
        p_tukey_report = "<0.0001";
    else
        p_tukey_report = string(sprintf('%.7g',tail_p));
    end
    pair = first + " - " + second;
    study_rows{idx} = table(study,method,pair,n_i,n_j,df_study,mse,diff,q_scale,q,span, ...
        q_critical,q_critical*q_scale,reject,p_tukey_report,p_local_snk, ...
        'VariableNames',{'study','method','pair','n_i','n_j','df','mse','diff','q_scale', ...
        'q','span','q_critical','crit_diff','reject','p_tukey_report','p_local_snk'});
end
study_results = vertcat(study_rows{:});
disp(study_results);
save_table(study_results,'section8_study_comparisons.csv');
