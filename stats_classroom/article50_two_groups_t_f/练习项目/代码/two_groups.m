%% 统计课堂50：只有两个组，单因素方差分析为什么会得到F＝t²？
% 教学传感器独立读数，单位秒，B-A，双侧alpha=.05，95%CI。
% 按节顺序运行或运行全文件；需Statistics and Machine Learning Toolbox；不写文件。
% tcdf/fcdf为累积概率，tinv(.975,df)给出双侧95%CI的正侧分位点。
% %开头是说明；disp/fprintf显示结果。按0—5节依次运行，后节使用前节变量。
%% 0. 读取数据
project = fileparts(fileparts(mfilename('fullpath')));
T = readtable(fullfile(project,'data.csv'),'TextType','string');
% T是数据表，T.seconds取稳定时间列，T.group取型号列。
assert(all(ismember(["group","seconds"],string(T.Properties.VariableNames))));
assert(isequal(sort(unique(T.group)),["A";"B"]));
assert(all(isfinite(T.seconds)) && all(groupcounts(categorical(T.group))>=2));
disp(T)

%% 1. 样本量、均数和样本方差
label = '主例';
% 条件T.group=="A"筛出A组。numel是样本量，mean是均数，var默认使用n−1。
A = T.seconds(T.group=="A");
B = T.seconds(T.group=="B");
nA = numel(A);
nB = numel(B);
meanA = mean(A);
meanB = mean(B);
varA = var(A);
varB = var(B);
% var使用样本方差，分母n-1
assert(varA>0 && varB>0);
% delta是正文的样本均数差d，默认B−A。
delta = meanB-meanA;
direction = 'B-A';
%% 2. 共同方差法：MSE、t和独立计算的经典F
% 本节问题：F的组间、组内均方各由什么算出？
% 两组各估计一个均数；(n−1)s²换回组内平方和。
df = nA+nB-2;
ssWithin = (nA-1)*varA+(nB-1)*varB;
mse = ssWithin/df;
% 总均数按人数加权；.^2是逐个观测平方，sum再相加。
grand = (nA*meanA+nB*meanB)/(nA+nB);
ssBetween = nA*(meanA-grand)^2+nB*(meanB-grand)^2;
ssTotal = sum((T.seconds-grand).^2);
fprintf('ANOVA平方和：总=%.8f，组内=%.8f，组间=%.8f；总df=%d，组间df=1，组内df=%d。\n',ssTotal,ssWithin,ssBetween,nA+nB-1,df)
% 组均数方差是个体方差/n；两组独立，所以差值方差相加。
se = sqrt(mse*(1/nA+1/nB));
t = delta/se;
F = ssBetween/mse;
% tcdf给左尾概率；用−abs(t)后乘2，得到双侧P。
pT = 2*tcdf(-abs(t),df);
pF = fcdf(F,1,df,'upper');
% tinv(.975,df)取正侧分位点；[-1 1]同时生成下限和上限。
ci = delta+[-1 1]*tinv(.975,df)*se;
%% 3. Welch法：两个均数各自的方差、权重与自由度
% 本节问题：两组各用自己的方差时，SE和自由度怎样改变？
% component对应正文的v=s²/n；./、.^分别表示逐项相除与平方。
component = [varA/nA varB/nB];
weight = 1./component;
weightedMean = (weight(1)*meanA+weight(2)*meanB)/sum(weight);
seW = sqrt(sum(component));
dfNumerator = sum(component)^2;
dfDenominator = sum(component.^2./[nA-1 nB-1]);
dfW = dfNumerator/dfDenominator;
ciW = delta+[-1 1]*tinv(.975,dfW)*seW;
tW = delta/seW;
FW = sum(weight.*([meanA meanB]-weightedMean).^2);
pTW = 2*tcdf(-abs(tW),dfW);
pFW = fcdf(FW,1,dfW,'upper');
%% 4. 主例输出与MATLAB原生函数核对
% Vartype='equal'合并方差，'unequal'使用Welch；ttest2默认equal。
% 读法：SE是差值标准误，df是参考分布自由度；CI与delta保留比较方向。
% ttest2返回P、区间和结构体stats；stats.tstat是t，stats.df是自由度。
fprintf('\n=== %s: %s（秒）===\n',label,direction)
fprintf('nA=%d,nB=%d; A均值=%.8f,B均值=%.8f,差=%.8f\n',nA,nB,meanA,meanB,delta)
fprintf('经典: SS组内=%.8f,MSE=%.8f,SS组间=%.8f,SE=%.8f,t=%.8f,F=%.8f,df=%d,p_t=%.8f,p_F=%.8f\n',ssWithin,mse,ssBetween,se,t,F,df,pT,pF)
fprintf('Welch: 权重=(%.8f,%.8f),加权均值=%.8f,SE=%.8f,t=%.8f,F=%.8f,df=%.8f,p_t=%.8f,p_F=%.8f\n',weight(1),weight(2),weightedMean,seW,tW,FW,dfW,pTW,pFW)
fprintf('公式95%%CI: 共同=(%.8f,%.8f), Welch=(%.8f,%.8f)\n',ci(1),ci(2),ciW(1),ciW(2))
[~,pEqual,ciEqual,statsEqual] = ttest2(B,A,'Vartype','equal');
fprintf('MATLAB ttest2 equal: t=%.8f,df=%d,p=%.8f,CI=(%.8f,%.8f)\n',statsEqual.tstat,df,pEqual,ciEqual(1),ciEqual(2))
[~,pUnequal,ciUnequal,statsUnequal] = ttest2(B,A,'Vartype','unequal');
fprintf('MATLAB ttest2 unequal: t=%.8f,df=%.8f,p=%.8f,CI=(%.8f,%.8f)\n',statsUnequal.tstat,statsUnequal.df,pUnequal,ciUnequal(1),ciUnequal(2))
[pA,anovaTable,~] = anova1([A;B],[repmat("A",nA,1);repmat("B",nB,1)],'off');
fprintf('MATLAB anova1: F=%.8f,p=%.8f,df=(1,%d)\n',anovaTable{2,5},pA,df)
% assert只核对手算与原生函数、F=t²和两种尾概率；无报错不是显著性结论。
assert(abs(statsEqual.tstat-t) <= 1e-10*max(1,abs(t)));
assert(abs(anovaTable{2,5}-F) <= 1e-10*max(1,abs(F)));
assert(abs(statsUnequal.tstat-tW) <= 1e-10*max(1,abs(tW)));
assert(abs(statsUnequal.df-dfW) <= 1e-10*max(1,abs(dfW)));
assert(abs(F-t^2) <= 1e-10*max(1,abs(F)));
assert(abs(FW-tW^2) <= 1e-10*max(1,abs(FW)));
assert(abs(pT-pF)<1e-10 && abs(pTW-pFW)<1e-10);
fprintf('手算、原生函数及两套F=t²核对一致。\n');

alpha = 0.05;
methodNames = ["共同方差法", "Welch法"];
pValues = [pT pTW];
for index = 1:2
    if pValues(index) < alpha
        decision = "拒绝";
    else
        decision = "未拒绝";
    end
    fprintf('%s: P=%.6f，在α=%.2f下%s两总体均数相等的原假设。\n',methodNames(index),pValues(index),alpha,decision)
end

%% 5. 变式：数据副本不覆盖主例；只交换作差方向不改时间
% 运行前先预测：改动读数会怎样改变均数和方差？F=t²还能成立吗？
% variant保留数据副本，不写回CSV，也不覆盖主例变量。
variant = T;
b_index = find(T.group=="B");
variant.seconds(b_index(end)) = 17;
run_case(variant,'B最后一个观测改为17',false)
% 先预测：t和差值变号，CI由[L,U]变成[−U,−L]，F、df及双侧P不变。
run_case(T,'交换方向',true)

% 下方局部函数仅供变式复用，运算与主例各节一致。
function run_case(T,label,reverse)
    A = T.seconds(T.group=="A");
    B = T.seconds(T.group=="B");
    nA = numel(A);
    nB = numel(B);
    meanA = mean(A);
    meanB = mean(B);
    varA = var(A);
    varB = var(B);
    % var使用样本方差，分母n-1
    if reverse
        first = B;
        second = A;
        delta = meanA-meanB;
        direction = 'A-B';
    else
        first = A;
        second = B;
        delta = meanB-meanA;
        direction = 'B-A';
    end
    df = nA+nB-2;
    ssWithin = (nA-1)*varA+(nB-1)*varB;
    mse = ssWithin/df;
    grand = (nA*meanA+nB*meanB)/(nA+nB);
    ssBetween = nA*(meanA-grand)^2+nB*(meanB-grand)^2;
    se = sqrt(mse*(1/nA+1/nB));
    t = delta/se;
    F = ssBetween/mse;
    pT = 2*tcdf(-abs(t),df);
    pF = fcdf(F,1,df,'upper');
    ci = delta+[-1 1]*tinv(.975,df)*se;
    component = [varA/nA varB/nB];
    weight = 1./component;
    weightedMean = (weight(1)*meanA+weight(2)*meanB)/sum(weight);
    seW = sqrt(sum(component));
    dfW = sum(component)^2/sum(component.^2./[nA-1 nB-1]);
    ciW = delta+[-1 1]*tinv(.975,dfW)*seW;
    tW = delta/seW;
    FW = sum(weight.*([meanA meanB]-weightedMean).^2);
    pTW = 2*tcdf(-abs(tW),dfW);
    pFW = fcdf(FW,1,dfW,'upper');
    fprintf('\n=== %s: %s（秒）===\n',label,direction)
    fprintf('nA=%d,nB=%d; A均值=%.8f,B均值=%.8f,差=%.8f\n',nA,nB,meanA,meanB,delta)
    fprintf('经典: SS组内=%.8f,MSE=%.8f,SS组间=%.8f,SE=%.8f,t=%.8f,F=%.8f,df=%d,p_t=%.8f,p_F=%.8f\n',ssWithin,mse,ssBetween,se,t,F,df,pT,pF)
    fprintf('Welch: 权重=(%.8f,%.8f),加权均值=%.8f,SE=%.8f,t=%.8f,F=%.8f,df=%.8f,p_t=%.8f,p_F=%.8f\n',weight(1),weight(2),weightedMean,seW,tW,FW,dfW,pTW,pFW)
    fprintf('公式95%%CI: 共同=(%.8f,%.8f), Welch=(%.8f,%.8f)\n',ci(1),ci(2),ciW(1),ciW(2))
    [~,pEqual,ciEqual,statsEqual] = ttest2(second,first,'Vartype','equal');
    fprintf('MATLAB ttest2 equal: t=%.8f,df=%d,p=%.8f,CI=(%.8f,%.8f)\n',statsEqual.tstat,df,pEqual,ciEqual(1),ciEqual(2))
    [~,pUnequal,ciUnequal,statsUnequal] = ttest2(second,first,'Vartype','unequal');
    fprintf('MATLAB ttest2 unequal: t=%.8f,df=%.8f,p=%.8f,CI=(%.8f,%.8f)\n',statsUnequal.tstat,statsUnequal.df,pUnequal,ciUnequal(1),ciUnequal(2))
    [pA,anovaTable,~] = anova1([A;B],[repmat("A",nA,1);repmat("B",nB,1)],'off');
    fprintf('MATLAB anova1: F=%.8f,p=%.8f,df=(1,%d)\n',anovaTable{2,5},pA,df)
    % assert只核对手算与原生函数、F=t²和两种尾概率；无报错不是显著性结论。
    assert(abs(statsEqual.tstat-t) <= 1e-10*max(1,abs(t)));
    assert(abs(anovaTable{2,5}-F) <= 1e-10*max(1,abs(F)));
    assert(abs(statsUnequal.tstat-tW) <= 1e-10*max(1,abs(tW)));
    assert(abs(statsUnequal.df-dfW) <= 1e-10*max(1,abs(dfW)));
    assert(abs(F-t^2) <= 1e-10*max(1,abs(F)));
    assert(abs(FW-tW^2) <= 1e-10*max(1,abs(FW)));
    assert(abs(pT-pF)<1e-10 && abs(pTW-pFW)<1e-10);
    fprintf('手算、原生函数及两套F=t²核对一致。\n');

end
