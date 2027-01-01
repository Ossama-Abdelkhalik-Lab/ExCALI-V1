% Contour figure for ExCALI v1 and v1.1 (docs/METHOD.md). Schematic: heights are not to scale, and the
% solver's regular rectangles are narrower and overlap.
% Regular rectangles: 2 Gauss-Legendre nodes on the top edge + 1 per side (N = 4).
% End rectangles near z = 0 and 4*pi^2: 8 + 2 (N = 10), shown in the zoom.
% Only the upper half of each contour is evaluated (conjugate symmetry), so the
% highlighted contours are drawn as right side -> top -> left side.

clear; close all;

zmax  = 4*pi^2;
h     = 1;                              % rectangle height (schematic)
nReg  = 16;                             % regular rectangles drawn (161 in the solver)
zs    = 15;                             % example root, regular rectangle
zsEnd = 1.4;                            % example root, end rectangle (zoom)

fillC = [0.91 0.93 0.97];               % rectangle fill
edgeC = [0.10 0.20 0.45];               % thin dark-blue outline
redC  = [0.78 0.12 0.23];               % highlighted contour
inkC  = [0.15 0.15 0.15];

gl2 = [-1 1]/sqrt(3);                                                   % 2-point Gauss-Legendre
gl8 = [-0.9602898565 -0.7966664774 -0.5255324099 -0.1834346425 ...
        0.1834346425  0.5255324099  0.7966664774  0.9602898565];        % 8-point Gauss-Legendre

% rectangle edges: shrinking end rectangles (2^j) and equal regular rectangles in between
eEnd  = [0 2.^(-4:1)];                                      % 0, 1/16, ..., 1, 2
eReg  = linspace(2, zmax - 2, nReg + 1);
edges = unique([eEnd, eReg, zmax - fliplr(eEnd)]);

fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [100 100 1100 520]);

% ---------------------------------------------------------------- main axes
ax = axes(fig, 'Position', [0.05 0.08 0.92 0.52]); hold(ax, 'on'); axis(ax, 'off');
xlim(ax, [-2.5, zmax + 4]); ylim(ax, [-1.1, 2.4]);

drawRects(ax, edges, h, fillC, edgeC);
iz = find(edges <= zs, 1, 'last');
drawContour(ax, edges(iz), edges(iz+1), h, gl2, redC);
drawAxes(ax, [-1.5, zmax + 3], [-0.9, 2.2], inkC);

plot(ax, zs, 0, 'x', 'Color', inkC, 'MarkerSize', 11, 'LineWidth', 2.2);
text(ax, zs, -0.35, '$z^*$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'center');
text(ax, (edges(iz)+edges(iz+1))/2, h + 0.45, 'Contour $\mathcal{R}$ ($N = 4$)', 'Interpreter', 'latex', ...
     'FontSize', 16, 'Color', redC, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
for t = [2*pi^2, zmax]
    plot(ax, [t t], [-0.08 0.08], 'Color', inkC, 'LineWidth', 1.2);
end
text(ax, 2*pi^2, -0.35, '$2\pi^2$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'center');
text(ax, zmax,   -0.35, '$4\pi^2$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'center');
text(ax, -0.9,   -0.35, '$0$',      'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'center');
text(ax, zmax + 3.3, 0, '$\mathrm{Re}(z)$', 'Interpreter', 'latex', 'FontSize', 16);
text(ax, 0, 2.45, '$\mathrm{Im}(z)$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'center');

% zoom box near z = 0
plot(ax, [-0.15 2.15 2.15 -0.15 -0.15], [-0.12 -0.12 h+0.12 h+0.12 -0.12], '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1);

% ---------------------------------------------------------------- zoom near z = 0
ax2 = axes(fig, 'Position', [0.10 0.64 0.36 0.32]); hold(ax2, 'on'); axis(ax2, 'off');
xlim(ax2, [-0.3, 2.75]); ylim(ax2, [-0.55, 1.75]);
drawRects(ax2, [eEnd, 2.6], h, fillC, edgeC);          % last one: start of a regular rectangle
drawContour(ax2, 1, 2, h, gl8, redC);
plot(ax2, [-0.1 2.6], [0 0], 'Color', inkC, 'LineWidth', 1.2);
plot(ax2, zsEnd, 0, 'x', 'Color', inkC, 'MarkerSize', 10, 'LineWidth', 2);
text(ax2, zsEnd, -0.28, '$z^*$', 'Interpreter', 'latex', 'FontSize', 14, 'HorizontalAlignment', 'center');
for t = [0 1 2]
    plot(ax2, [t t], [-0.06 0.06], 'Color', inkC, 'LineWidth', 1);
    text(ax2, t, -0.28, sprintf('$%d$', t), 'Interpreter', 'latex', 'FontSize', 13, 'HorizontalAlignment', 'center');
end
text(ax2, 1.5, h + 0.35, 'End rectangle ($N = 10$)', 'Interpreter', 'latex', ...
     'FontSize', 15, 'Color', redC, 'HorizontalAlignment', 'center');
plot(ax2, [-0.25 2.7 2.7 -0.25 -0.25], [-0.5 -0.5 1.72 1.72 -0.5], '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1);
text(ax2, 2.65, 1.6, 'near $z = 0$', 'Interpreter', 'latex', 'FontSize', 12, ...
     'HorizontalAlignment', 'right', 'Color', [0.35 0.35 0.35]);

here = fileparts(mfilename('fullpath'));
exportgraphics(fig, fullfile(here, 'contour_rectangles.png'), 'Resolution', 200);
exportgraphics(fig, fullfile(here, 'contour_rectangles.pdf'), 'ContentType', 'vector');

% ---------------------------------------------------------------- helpers
function drawRects(ax, edges, h, fillC, edgeC)
    for k = 1:numel(edges) - 1
        a = edges(k); b = edges(k+1);
        patch(ax, [a b b a], [0 0 h h], fillC, 'EdgeColor', edgeC, 'LineWidth', 0.6);
    end
end

function drawContour(ax, a, b, h, xTop, redC)
    patch(ax, [a b b a], [0 0 h h], [0.98 0.88 0.90], 'EdgeColor', 'none');
    plot(ax, [b b a a], [0 h h 0], '-', 'Color', redC, 'LineWidth', 2.2);    % upper path: right, top, left
    c = (a + b)/2; w = (b - a)/2;
    plot(ax, c + w*xTop, h*ones(size(xTop)), 'o', 'MarkerSize', 6, ...      % Gauss-Legendre nodes, top edge
         'MarkerFaceColor', redC, 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
    plot(ax, [a b], [h h]/2, 'o', 'MarkerSize', 6, ...                       % 1 node per side (midpoint)
         'MarkerFaceColor', redC, 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
end

function drawAxes(ax, xr, yr, inkC)
    plot(ax, xr, [0 0], 'Color', inkC, 'LineWidth', 1.5);
    plot(ax, [0 0], yr, 'Color', inkC, 'LineWidth', 1.5);
    dx = diff(xlim(ax)) * 0.008; dy = diff(ylim(ax)) * 0.025;
    patch(ax, xr(2) + [0 -2*dx -2*dx], [0 dy -dy]/1.5, inkC, 'EdgeColor', 'none');
    patch(ax, [0 dx -dx]*0.9, yr(2) + [0 -2*dy -2*dy]/1.2, inkC, 'EdgeColor', 'none');
end
