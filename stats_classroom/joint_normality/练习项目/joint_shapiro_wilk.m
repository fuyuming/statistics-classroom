function [W, P] = joint_shapiro_wilk(differences)
%JOINT_SHAPIRO_WILK 课程采用的多元（联合）Shapiro–Wilk 诊断。
% differences 为 n×p 矩阵，每行是同一对象的 p 个对比；本课用 p=3。
% 先中心化并作 thin QR。最大 Mahalanobis 行对应的 Q 行决定投影，
% 再对该 n 点投影向量调用本目录的单变量 shapiro_wilk。

validateattributes(differences, {'numeric'}, {'real','2d','finite','nonempty'}, ...
    mfilename, 'differences');
X = double(differences);
[n, p] = size(X);
if n < 3 || n > 5000
    error('jointNormality:JointSize', '样本量必须在3至5000之间。');
end
if p < 2 || p >= n
    error('jointNormality:JointDimension', '联合诊断至少需要两列，列数须小于行数。');
end

X = X - mean(X, 1);
[Q, R] = qr(X, 0);  % 经济型 QR，Q 的各列正交且长度为1
if rank(R) < p
    error('jointNormality:JointRank', '对比矩阵列不满秩，无法进行联合诊断。');
end
[~, selected] = max(sum(Q.^2, 2));
projection = Q * Q(selected, :)';
[W, P] = shapiro_wilk(projection);
end
