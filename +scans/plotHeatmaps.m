function fig = plotHeatmaps(result)
%PLOTHEATMAPS Color each Lucy reconstruction by vertex position error.
%   fig = scans.plotHeatmaps(r) draws one panel per method in r.summary.

count = height(result.summary);
fig = figure('Color','w', 'Name','Reconstruction error', ...
    'Position',[100 100 420*count 570]);
layout = tiledlayout(fig, 1, count, 'TileSpacing','compact', 'Padding','compact');
axesList = gobjects(count, 1);
maxError = 0;
for k = 1:count
    method = result.summary.Algorithm(k);
    [vertices, errors] = scans.reconstruct(result, method);
    maxError = max(maxError, max(cellfun(@max, errors)));

    ax = nexttile(layout);
    axesList(k) = ax;
    hold(ax, 'on');
    for i = 1:numel(vertices)
        patch(ax, 'Vertices',vertices{i}, 'Faces',result.fragments{i}.F, ...
            'FaceVertexCData',errors{i}, 'FaceColor','interp', 'EdgeColor','none');
    end
    axis(ax, 'equal', 'tight', 'off');
    view(ax, 120, 30);
    title(ax, method);
end
% Use the largest error across all methods to set a common color scale.
for k = 1:count
    clim(axesList(k), [0 max(maxError, eps)]);
end
colormap(fig, parula);
bar = colorbar(axesList(end));
bar.Layout.Tile = 'east';
bar.Label.String = 'Vertex position error';
end
