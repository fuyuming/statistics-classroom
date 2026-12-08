function [W, P] = shapiro_wilk(values)
%SHAPIRO_WILK 纯基础 MATLAB 的 Shapiro–Wilk 正态性检验。
% 输入为一个完整的数值向量，支持 3 至 5000 个观测。样本为3时计算精确
% P 值，较大的样本用 AS R94 的近似。P 较小给出偏离正态的证据。
% 算法依据：Royston P. (1995), Applied Statistics 44:547–551,
% DOI:10.2307/2986146。实现仅使用基础 MATLAB 数学函数。

validateattributes(values, {'numeric'}, {'real','vector','finite'}, mfilename, 'values');
x = sort(double(values(:)));
n = numel(x);
if n < 3 || n > 5000
    error('jointNormality:ShapiroSize', 'Shapiro–Wilk要求3至5000个观测。');
end
if x(1) == x(end)
    error('jointNormality:ShapiroConstant', '所有观测相同，无法计算Shapiro–Wilk检验。');
end

% 先把数据压到有限范围，避免极端量级影响平方和；W对位置和尺度不变。
x = (x - x(1)) / (x(end) - x(1));
m = floor(n/2);
a = zeros(m, 1);
if n == 3
    a = 1/sqrt(2);
else
    q = ((1:m)' - 0.375) / (n + 0.25);
    normalQuantiles = -sqrt(2) * erfcinv(2*q);
    s2 = 2*sum(normalQuantiles.^2);
    s = sqrt(s2);
    r = 1/sqrt(n);
    a1 = polyval([-2.706056 4.434685 -2.07119 -0.147981 0.221157 0], r) ...
        - normalQuantiles(1)/s;
    if n > 5
        a2 = polyval([-3.582633 5.682633 -1.752461 -0.293762 0.042981 0], r) ...
            - normalQuantiles(2)/s;
        scale = sqrt((s2 - 2*normalQuantiles(1)^2 - 2*normalQuantiles(2)^2) / ...
            (1 - 2*a1^2 - 2*a2^2));
        a(1:2) = [a1; a2];
        firstFree = 3;
    else
        scale = sqrt((s2 - 2*normalQuantiles(1)^2) / (1 - 2*a1^2));
        a(1) = a1;
        firstFree = 2;
    end
    a(firstFree:end) = -normalQuantiles(firstFree:end)/scale;
end

w = [-a; zeros(mod(n,2),1); flipud(a)];
w = w - mean(w);
y = x - mean(x);
ww = sum(w.^2);
yy = sum(y.^2);
crossTerm = sum(w.*y);
oneMinusW = ((sqrt(ww*yy)-crossTerm)*(sqrt(ww*yy)+crossTerm))/(ww*yy);
oneMinusW = min(1, max(0, oneMinusW));
W = 1 - oneMinusW;

if n == 3
    P = min(1, max(0, (6/pi)*(asin(sqrt(W))-pi/3)));
    return
end
if oneMinusW == 0
    P = 1;
    return
end

% Royston 对 log(1-W) 的正态近似，分 n<=11 与 n>11 两段。
z = log(oneMinusW);
if n <= 11
    gamma = -2.273 + 0.459*n;
    if z >= gamma
        P = 1e-99;
        return
    end
    z = -log(gamma-z);
    mu = polyval([-6.714e-4 0.025054 -0.39978 0.544], n);
    sigma = exp(polyval([-0.0020322 0.062767 -0.77857 1.3822], n));
else
    ln = log(n);
    mu = polyval([0.0038915 -0.083751 -0.31082 -1.5861], ln);
    sigma = exp(polyval([0.0030302 -0.082676 -0.4803], ln));
end
P = min(1, max(0, 0.5*erfc((z-mu)/(sigma*sqrt(2)))));
end
