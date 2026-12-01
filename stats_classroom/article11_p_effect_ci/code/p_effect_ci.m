%% 第11篇第三节：读取两个情境的差值与标准误（g/L）
data_file = fullfile('data','hemoglobin_examples.csv');
if ~isfile(data_file)
    data_file = fullfile('..','data','hemoglobin_examples.csv');
end
result = readtable(data_file);

%% 按原文正态近似计算双侧P，并比较95%置信区间
result.z = result.difference ./ result.se;
% erfc(|z|/√2) 给出标准正态分布的双侧尾概率。
result.p = erfc(abs(result.z) / sqrt(2));
result.lower = result.difference - 1.96 * result.se;
result.upper = result.difference + 1.96 * result.se;
result.width = result.upper - result.lower;
disp(result)
