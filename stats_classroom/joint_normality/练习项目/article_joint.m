% 联合正态分布练习（UTF-8）。把 Current Folder 设为项目目录，依次运行三节。
% 模拟来自固定随机种子，课堂数据来自第13课教材例题。
% 结果打印到命令窗口，第2节在 MATLAB 桌面中显示图。
% 表4的正态诊断通过同目录的两个 MATLAB 函数执行。
%% 1. 读共享的2,000行模拟输入
% 整文件运行用脚本所在目录。分节时也可以使用 Current Folder。
projectDirectory = fileparts(mfilename('fullpath'));
if isempty(projectDirectory)
    projectDirectory = pwd;
end
dataDirectory = fullfile(projectDirectory, '数据');
model = readtable(fullfile(dataDirectory, 'model.csv'));
disp(model(1:3, :));
% x、z来自相互独立的标准正态，sign是独立硬币给出的±1。
x = model.x;
z = model.z;
signValue = model.sign;

%% 2. 比较配对、线性组合与两数之和
rho = 0.8;
assert(abs(rho) < 1, 'rho须在−1与1之间。');
% 0.8² + 0.6² = 1。改rho时，Z的权重随之调整。
v = rho*x + sqrt(1 - rho^2)*z;
y = signValue.*x;
labels = {'独立 X、Z', '相关 X、V', '翻号 X、Y'};
ordinates = {z, v, y};
theoryR = [0, rho, 0];
theoryZero = [0, 0, 0.5];

fprintf('\n表1：n=%d，rho=%.2f。\n', numel(x), rho);
for j = 1:numel(labels)
    ordinate = ordinates{j};
    % corrcoef返回2×2相关矩阵，从第1行第2列取出两个变量间的Pearson r。
    correlation = corrcoef(x, ordinate);
    sampleR = correlation(1, 2);
    isZero = (x + ordinate) == 0;
    fprintf('%s | 理论r=%.4f | 样本r=%.12f | 和为0：%d行，占%.3f | 理论概率=%.1f\n', ...
        labels{j}, theoryR(j), sampleR, sum(isZero), mean(isZero), theoryZero(j));
end

fprintf('r 描述线性关系。和为0的行数可与翻号模型的理论概率0.5比较。\n');

%% 2b. 图2：同一批输入的三个线性组合（X、Z、X+Z）
% 直接从输入列按系数(a,b)计算，避免把图中的分布替换成手工数据。
combinationNames = {'X', 'Z', 'X+Z'};
combinationA = [1, 0, 1];
combinationB = [0, 1, 1];
combinationTheoryVariance = combinationA.^2 + combinationB.^2;
combinationValues = cell(1, 3);
fprintf('\n图2：三个线性组合的样本统计量。\n');
for j = 1:3
    combinationValues{j} = combinationA(j) .* x + combinationB(j) .* z;
    % var 的第二个参数0使用 n-1 作分母。
    fprintf('图2 | %s | a=%d b=%d | 样本均值=%.6f | 样本方差=%.6f | 理论方差=%.1f\n', ...
        combinationNames{j}, combinationA(j), combinationB(j), ...
        mean(combinationValues{j}), var(combinationValues{j}, 0), combinationTheoryVariance(j));
end

% 图3的混合分布：翻号模型中一半观测精确落在零点，另一半为2X。
mixedValues = x + y;
mixedZero = mixedValues == 0;
baseNormalCdf = @(q) 0.5 .* erfc(-q ./ sqrt(2));
% 连续分支权重为1/2，2X在[-8,8]等价于X在[-4,4]。
% 反号分支给出一半精确零点；正号连续分支在单点的概率为0。
theoryZeroProbability = 0.5;
mixedEdges = -8:1:8;
continuousProbabilities = (1 - theoryZeroProbability) .* ...
    diff(baseNormalCdf(mixedEdges ./ 2));
continuousInRangeProbability = sum(continuousProbabilities);
continuousOutsideProbability = (1 - theoryZeroProbability) - continuousInRangeProbability;
fprintf('图3 | 理论零点概率=%.3f | 模拟零点=%d/%d=%.3f | [-8,8]内连续概率=%.8f | 区间外连续概率=%.8f\n', ...
    theoryZeroProbability, sum(mixedZero), numel(mixedZero), mean(mixedZero), ...
    continuousInRangeProbability, continuousOutsideProbability);
fprintf('式（4） | 理论 Var(X+Z)=%.3f | 理论 Var(X+V)=%.3f\n', ...
    combinationTheoryVariance(3), 2 + 2 .* rho);

% 在桌面中画三组散点图。三图共用横轴X和同样的坐标范围。
drawScatter = usejava('desktop');
if drawScatter
    figure('Name', '三种配对');
    tiledlayout(1, 3);
    for j = 1:numel(labels)
        nexttile;
        scatter(x, ordinates{j}, 6, 'filled');
        axis equal;
        xlim([-4 4]);
        ylim([-4 4]);
        xlabel('X');
        ylabel('第二个变量');
        title(labels{j});
    end
    % 同目录函数直接使用刚才计算的组合和理论概率。
    plot_distributions(combinationValues, combinationNames, combinationTheoryVariance, ...
        mixedEdges, continuousProbabilities, theoryZeroProbability);
end

%% 3. 每人形成三个差值，核对课堂数据的配对方式
fileNames = {'hba1c.csv', 'sound.csv'};
for i = 1:numel(fileNames)
    fileName = fileNames{i};
    readings = readtable(fullfile(dataDirectory, fileName));
    fprintf('\n课堂数据：%s，字段及前三行原始读数。\n', fileName);
    disp(readings(1:3, :));
    timeNames = readings.Properties.VariableNames(2:5);
    % 花括号取表里的数值。后三列各减同一行的基线列。
    times = readings{:, 2:5};
    differences = times(:, 2:4) - times(:, 1);
    for j = 1:3
        fprintf(' %s-%s ', timeNames{j+1}, timeNames{1});
    end
    fprintf('\n');
    fprintf('%10.2f %10.2f %10.2f\n', differences.');
    % var 的第二个参数0指定用n-1作分母，第三个参数1指定逐列计算。
    fprintf('前三种配对差的样本方差（百分点²）： %.8f %.8f %.8f\n', var(differences, 0, 1));
    firstPairR = corrcoef(differences(:, 1), differences(:, 2));
    fprintf('前两列差值的样本相关 r=%.8f\n', firstPairR(1, 2));

    fprintf('表4逐列部分：W为统计量，P为检验的P值。\n');
    for j = 1:3
        % 每次传入一列，shapiro_wilk 返回该列的 W 和 P。
        [w, p] = shapiro_wilk(differences(:, j));
        fprintf('%s-%s | W=%.10f | P=%.10f\n', timeNames{j+1}, timeNames{1}, w, p);
    end
    % 联合函数接收同一人的三列。投影后使用同一单变量函数。
    [jointW, jointP] = joint_shapiro_wilk(differences);
    fprintf('表4三列联合 | W=%.10f | P=%.10f\n', jointW, jointP);
    if jointP < 0.05
        fprintf('按0.05，联合诊断给出偏离的证据。\n');
    else
        fprintf('按0.05，未检出显著偏离。小样本还要结合差值图和测量背景判断。\n');
    end
end
