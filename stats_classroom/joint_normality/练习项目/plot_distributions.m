function plot_distributions(values, names, theoryVariance, mixedEdges, continuousProbabilities, theoryZeroProbability)
%PLOT_DISTRIBUTIONS 由第2节调用，使用主脚本已计算的组合和理论概率。
% 图2的三幅子图共用相同范围。图3的蓝柱与橙色0点都用概率轴。
blue = [0.10 0.46 0.65];
orange = [0.65 0.31 0.15];

figure('Name', '图2：线性组合与理论密度');
tiledlayout(3, 1);
histEdges = linspace(-4, 4, 33);
gridX = linspace(-4, 4, 501);
width = histEdges(2) - histEdges(1);
centers = histEdges(1:end-1) + width / 2;
for j = 1:numel(values)
    nexttile;
    counts = histcounts(values{j}, histEdges);
    % 分母使用全部样本数，显示范围外的样本仍保留在分母中。
    bar(centers, counts ./ (numel(values{j}) .* width), 1, ...
        'FaceColor', [0.72 0.84 0.90], 'EdgeColor', 'white');
    hold on;
    sigma = sqrt(theoryVariance(j));
    density = exp(-0.5 .* (gridX ./ sigma).^2) ./ (sigma .* sqrt(2 .* pi));
    plot(gridX, density, 'Color', blue, 'LineWidth', 1.5);
    hold off;
    xlim([-4 4]);
    ylim([0 0.52]);
    ylabel('密度');
    title(sprintf('%s    N(0, %.0f)', names{j}, theoryVariance(j)));
end
xlabel('取值');

figure('Name', '图3：翻号后两数之和');
mixedCenters = mixedEdges(1:end-1) + diff(mixedEdges) / 2;
zeroPercent = 100 * theoryZeroProbability;
bar(mixedCenters, 100 * continuousProbabilities, 0.8, 'FaceColor', blue, ...
    'EdgeColor', 'none');
hold on;
plot([0 0], [0 zeroPercent], 'Color', orange, 'LineWidth', 1.8);
plot(0, zeroPercent, 'o', 'MarkerFaceColor', orange, ...
    'MarkerEdgeColor', orange, 'MarkerSize', 6);
text(0.4, zeroPercent + 2, sprintf('恰好等于0：%.0f%%', zeroPercent), 'Color', orange);
hold off;
xlim([-8 8]);
ylim([0 60]);
xlabel('X+Y');
ylabel('理论概率（%）');
end
