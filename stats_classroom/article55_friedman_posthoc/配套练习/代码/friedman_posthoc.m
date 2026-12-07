%% 1. 读取全表、n/g与输入检查
folder = fileparts(fileparts(mfilename('fullpath')));
raw = readtable(fullfile(folder,'数据','颜书例8-9.csv'),'VariableNamingRule','preserve');
% table2array(raw(:,2:end))去掉subject列；先检查有限性，再乘10取整。
rawValues = table2array(raw(:,2:end));
if any(~isfinite(rawValues),'all'), error('反应率必须是有限数'); end
x = round(rawValues*10); [n,g] = size(x);
if n~=8 || g~=4 || any(~isfinite(x),'all'), error('需要8行、4列且无缺失'); end
names = string(raw.Properties.VariableNames(2:end)); disp(raw); fprintf('输入检查通过：n=%d，g=%d；0.1个百分点转整数。\n',n,g);

%% 2. 行内秩、秩和与均秩
% tiedrank输入一位受试者的一行，返回该行平均秩。
ranks = zeros(n,g); for person=1:n, ranks(person,:) = tiedrank(x(person,:)); end
% sum(...,1)沿受试者方向按声音列求秩和。
rankSums = sum(ranks,1); meanRanks = rankSums/n; disp(ranks); fprintf('秩和R='); disp(rankSums); fprintf('均秩='); disp(meanRanks);

%% 3. Friedman整体统计量：无并列推导、实际并列修正与原生函数
R0=n*(g+1)/2; M=sum((rankSums-R0).^2); ss0row=g*(g^2-1)/12; ss0total=n*ss0row; Q0=M/(ss0total/(g-1)); actualTotalSS=sum((ranks-(g+1)/2).^2,'all'); C=actualTotalSS/ss0total; Q=M/(actualTotalSS/(g-1)); P=1-chi2cdf(Q,g-1);
fprintf('R0=%.1f；M=%.4f；无并列行SS0=%.1f；总SS0=%.1f；Q0=%.7f\n',R0,M,ss0row,ss0total,Q0); fprintf('实际行内总SS=%.1f；C=%.7f；Q=%.7f；df=%d；P=%.10g\n',actualTotalSS,C,Q,g-1,P); [pNative,~]=friedman(x,1,'off'); fprintf('MATLAB原生friedman：Q=%.7f；P=%.10g\n',Q,pNative); fprintf('含义：整体检验尚未定位具体配对。\n');

%% 4. 平方和分解：SSbetween、SSE、df与MS
ssBetween=M/n; sse=actualTotalSS-ssBetween; dfError=(n-1)*(g-1); ms=sse/dfError; fprintf('SSbetween=M/n=%.7f；SSE=%.7f；df=%d；MS=%.8f\n',ssBetween,sse,dfError,ms);

%% 5. 六对教材q、跨度s与5%临界值（MATLAB按同表固定查表）
[~,ord] = sort(rankSums);
position=zeros(1,g);
position(ord)=1:g;
% nchoosek(1:g,2)每行是一对列号：[1 2]、[1 3]、[1 4]、[2 3]、[2 4]、[3 4]。
pairs=nchoosek(1:g,2);
numPairs=size(pairs,1);
q=zeros(numPairs,1);
span=zeros(numPairs,1);
critMap=[2.941018,3.564625,3.941878];
for a=1:numPairs
    i=pairs(a,1);
    j=pairs(a,2);
    span(a)=abs(position(i)-position(j))+1;
    q(a)=abs(rankSums(i)-rankSums(j))/sqrt(n*ms);
end
crit_values=critMap(span-1);
crit_values=crit_values(:);
span=span(:);
q=q(:);
pair_names=names(pairs(:,1))+"-"+names(pairs(:,2));
pair_names=pair_names(:);
disp(table(pair_names,span,q,crit_values,'VariableNames',{'pair','span','q','critical'})); fprintf('临界值s=2/3/4：2.941/3.565/3.942；教材MS≈0.693时q为舍入对照。\n');

%% 6. 单独展示A-D：差值、绝对差秩、正负秩和与极端符号数
ad=signedDetail(x,1,4); disp(table(raw.subject,ad.d/10,ad.wFull,'VariableNames',{'subject','D_minus_A','absDiffRank'})); fprintf('A-D：正秩和=%.1f；负秩和=%.1f；极端/总符号数=%d/%d；双侧原始P=%.6f\n',ad.pos,ad.neg,ad.extreme,ad.total,ad.p);

%% 7. 通用六对双侧符号枚举：零差、m与2^m
rawP=zeros(numPairs,1);
for a=1:numPairs
    i=pairs(a,1);
    j=pairs(a,2);
    z=signedDetail(x,i,j);
    rawP(a)=z.p;
end
pair_names=names(pairs(:,1))+"-"+names(pairs(:,2));
pair_names=pair_names(:);
disp(table(pair_names,rawP,'VariableNames',{'pair','rawP'})); fprintf('每对删除零差、对m个非零差编平均秩并枚举2^m个符号；P为极端比例。\n');

%% 8. Bonferroni调整与动态判定
multiplier=numPairs*ones(numPairs,1);
bonferroni=min(1,rawP.*multiplier);
passFlag=bonferroni<=.05;
disp(table(pair_names,rawP,multiplier,bonferroni,passFlag,'VariableNames',{'pair','rawP','multiplier','Bonferroni','pass'}));
fprintf('Bonferroni：每个原始P乘6并截断到1；动态判断通过的比较：'); disp(pair_names(passFlag));

%% 9. 数值统一乘10的不变性练习
scaled=x*10; scaledRanks=zeros(n,g); for person=1:n, scaledRanks(person,:)=tiedrank(scaled(person,:)); end; scaledP=zeros(6,1); for a=1:6, z=signedDetail(scaled,pairs(a,1),pairs(a,2)); scaledP(a)=z.p; end; scaledSums=sum(scaledRanks,1); scaledM=sum((scaledSums-R0).^2); scaledSS=sum((scaledRanks-(g+1)/2).^2,'all'); scaledQ=scaledM/(scaledSS/(g-1)); scaledMS=(scaledSS-scaledM/n)/dfError; scaledQvalues=zeros(6,1); for a=1:6, scaledQvalues(a)=abs(scaledSums(pairs(a,1))-scaledSums(pairs(a,2)))/sqrt(n*scaledMS); end; fprintf('统一乘10后行内秩不变：%d；Q不变：%d；MS不变：%d；q不变：%d；原始P不变：%d；Bonferroni不变：%d；不改写CSV。\n',isequal(ranks,scaledRanks),abs(Q-scaledQ)<1e-12,abs(ms-scaledMS)<1e-12,all(abs(q-scaledQvalues)<1e-12),all(abs(rawP-scaledP)<1e-12),all(abs(bonferroni-min(1,scaledP*6))<1e-12));

function out=signedDetail(values,i,j)
% 输入values二维数据、i/j列索引；返回d、wFull、pos、neg、extreme、total、p七项。
% d为j-i；wFull是去零差后绝对差的平均秩，后五项为符号和与枚举结果。
d=values(:,j)-values(:,i);
keep=d~=0;                    % 零差不提供方向信息，按符号秩检验规则删除。
wFull=nan(size(d));
if ~any(keep)
    % 全部是零差：没有可枚举的符号，约定双侧原始P=1。
    out=struct('d',d,'wFull',wFull,'pos',0,'neg',0,'extreme',1,'total',1,'p',1);
    return
end
dNonzero=d(keep);
w=tiedrank(abs(dNonzero));
wFull(keep)=w;
pos=sum(w(dNonzero>0));
neg=sum(w(dNonzero<0));
obs=abs(pos-neg);
m=numel(w);
total=2^m;
patterns=0:total-1;
signs=zeros(total,m);
for bit=1:m
    % bitget从每个0/1编码取出第bit位；0映为-1，1映为+1。
    signs(:,bit)=2*bitget(patterns,bit)-1;
end
signedSums=signs*w;
extreme=sum(abs(signedSums)>=obs);
% struct字段保存原始差值、完整秩、正/负秩和、极端计数、总数和P。
out=struct('d',d,'wFull',wFull,'pos',pos,'neg',neg,'extreme',extreme,'total',total,'p',extreme/total);
end
