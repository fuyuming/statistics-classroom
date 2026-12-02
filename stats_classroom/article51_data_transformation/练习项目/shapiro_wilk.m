function [W, pValue] = shapiro_wilk(x)
%SHAPIRO_WILK Shapiro–Wilk正态性检验，纯MATLAB实现。
%   [W,pValue] = shapiro_wilk(x) 接受3至5000个有限实数观测。
%   行/列向量均可，允许并列值；常数向量、NaN和Inf会明确报错。
%   W越接近1，样本形态越与正态模型相符；P>.05并不证明总体正态。
%   n=3时用精确P值公式；其余用Royston AS R94近似，与R方法一致。
%   本函数只用MATLAB基本数学函数，不调用R、Python或外部程序。
%
%   算法：Royston (1995), Applied Statistics 44:547–551.
%   https://doi.org/10.2307/2986146
%   改编自R stats的swilk.c，保留其AS R94系数及分段P值近似：
%   https://github.com/wch/r-source/blob/trunk/src/library/stats/src/swilk.c
%   原代码Copyright (C) 2000–2016 The R Core Team；
%   AS181/R94算法Copyright (C) Royal Statistical Society 1982, 1995。
%   本MATLAB改编于2026-12-02：向量化权重与相关计算、输入检查、
%   erfcinv/erfc替代正态分位数/尾概率，加入缩放以减少溢出风险。
%   SPDX-License-Identifier: GPL-2.0-or-later
%   本函数按GNU GPL第2版或任何后续版本分发，不提供任何担保。
%   完整许可见同目录LICENSE-shapiro-wilk.txt。

validateattributes(x, {'numeric'}, {'real','vector','finite'}, mfilename, 'x');
x = sort(double(x(:)));
n = numel(x);
if n < 3 || n > 5000
    error('article51:ShapiroSize', 'Shapiro–Wilk要求3至5000个观测。');
end
if x(1) == x(end)
    error('article51:ShapiroConstant', '所有观测相同，无法计算Shapiro–Wilk检验。');
end

% W是相关系数的平方；正比例缩放及平移不会改变它。
% 先缩放再平移，避免极大/极小数值的平方造成溢出或下溢。
x = x / max(abs(x));
x = (x - x(1)) / (x(end) - x(1));
halfN = floor(n/2);
if n == 3
    a = 0.70710678;
else
    q = ((1:halfN)' - 0.375) / (n + 0.25);
    a = -sqrt(2) * erfcinv(2*q);  % 标准正态分布的下尾分位数
    sumSquares = 2 * sum(a.^2);
    rootSumSquares = sqrt(sumSquares);
    r = 1 / sqrt(n);
    % polyval系数按降幂排列；端点权重用AS R94多项式修正。
    first = polyval([-2.706056,4.434685,-2.07119,-0.147981,0.221157,0],r) ...
        - a(1)/rootSumSquares;
    if n > 5
        second = polyval([-3.582633,5.682633,-1.752461,-0.293762,0.042981,0],r) ...
            - a(2)/rootSumSquares;
        factor = sqrt((sumSquares - 2*a(1)^2 - 2*a(2)^2) ...
            / (1 - 2*first^2 - 2*second^2));
        a(2) = second;
        startIndex = 3;
    else
        factor = sqrt((sumSquares - 2*a(1)^2)/(1 - 2*first^2));
        startIndex = 2;
    end
    a(1) = first;
    a(startIndex:end) = -a(startIndex:end)/factor;
end

% 排序值与对称权重的相关；奇数样本中间权重为0。
weights = [-a; zeros(mod(n,2),1); flipud(a)];
weights = weights - mean(weights);
centered = x - mean(x);
ssWeights = sum(weights.^2);
ssData = sum(centered.^2);
crossProduct = sum(weights.*centered);
rootProduct = sqrt(ssWeights*ssData);
% 直接算1-W，减少W接近1时的相减误差。
oneMinusW = (rootProduct-crossProduct)*(rootProduct+crossProduct) ...
    / (ssWeights*ssData);
oneMinusW = min(1, max(0, oneMinusW));
W = 1 - oneMinusW;

if n == 3
    pValue = min(1, max(0, (6/pi)*(asin(sqrt(W))-pi/3)));
    return
end
if oneMinusW == 0
    pValue = 1;
    return
end

y = log(oneMinusW);
if n <= 11
    gamma = -2.273 + 0.459*n;
    if y >= gamma
        pValue = 1e-99;
        return
    end
    y = -log(gamma-y);
    location = polyval([-6.714e-4,0.025054,-0.39978,0.544],n);
    spread = exp(polyval([-0.0020322,0.062767,-0.77857,1.3822],n));
else
    logN = log(n);
    location = polyval([0.0038915,-0.083751,-0.31082,-1.5861],logN);
    spread = exp(polyval([0.0030302,-0.082676,-0.4803],logN));
end
% erfc给出稳定的标准正态上尾概率，避免用1-cdf丢失小P值。
pValue = 0.5 * erfc((y-location)/(spread*sqrt(2)));
pValue = min(1, max(0, pValue));
end
