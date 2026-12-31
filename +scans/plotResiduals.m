function fig = plotResiduals(result)
%PLOTRESIDUALS Compare rotation residuals after global alignment.
%   Each histogram uses the same 20 bins. The title reports the mean
%   squared residual over all fragments.

fig = figure('Color','w', 'Name','Rotation residuals');
count = height(result.summary);
layout = tiledlayout(fig, count, 1, 'TileSpacing','compact', 'Padding','compact');
limit = max(max(result.residuals, [], 'all'), eps);
edges = linspace(0, limit, 21);
axesList = gobjects(count, 1);
for k = 1:count
    ax = nexttile(layout);
    axesList(k) = ax;
    histogram(ax, result.residuals(:,k), edges);
    xlim(ax, [0 limit]);
    grid(ax, 'on');
    ylabel(ax, 'Fragments');
    title(ax, sprintf('%s     MSE = %.3e', ...
        result.summary.Algorithm(k), result.summary.MSE(k)));
end
% A given fragment count should have the same bar height in every panel.
linkaxes(axesList, 'y');
xlabel(layout, 'Rotation residual (Frobenius norm)');
end
