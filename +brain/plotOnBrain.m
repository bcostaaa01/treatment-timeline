function h = plotOnBrain(ax, xyz, values, cLim)
%PLOTONBRAIN Draw one value per region on a top view of the brain.
%   Each dot is a region at its x (left-right) and y (back-front) position,
%   coloured by its value. Regions are drawn bottom to top so that the upper
%   surface is not hidden by regions underneath.

[~, order] = sort(xyz(:, 3));
h = scatter(ax, xyz(order, 1), xyz(order, 2), 28, values(order), 'filled');
axis(ax, 'equal');
pad = 8;
xlim(ax, [min(xyz(:, 1)) - pad, max(xyz(:, 1)) + pad]);
ylim(ax, [min(xyz(:, 2)) - pad, max(xyz(:, 2)) + pad]);
xlabel(ax, 'X, left to right (mm)');
ylabel(ax, 'Y, back to front (mm)');
colormap(ax, parula);
if nargin >= 4 && ~isempty(cLim)
    clim(ax, cLim);
end
colorbar(ax);
box(ax, 'on');
end
