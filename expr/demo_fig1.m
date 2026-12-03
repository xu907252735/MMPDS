function demo_fig1()
%DEMO_FIG1  Figure 1: scaling at 25% missingness.
%
%   (a) iteration time versus sample size on SVHN_a, c = 10
%   (b) PDS-E/MMPDS and PDS-E_par/MMPDS speed-up on the sample axis
%   (c) iteration time versus feature dimension on ORL_a, c = 40
%   (d) the two speed-up ratios on the dimension axis
%
%   The curves are stored in result/fig1.mat.  Panels (a) and (c) hold the
%   natural logarithm of the wall-clock time per iteration; the axis names
%   and the panel titles are taken from the stored figure.

here = fileparts(mfilename('fullpath'));
S  = load(fullfile(here,'result','fig1.mat')); F1 = S.F1;

LegendNames  = {'PDS-E', 'PDS-E_{par}', 'MMPDS'};
speedNames   = {'PDS-E/MMPDS', 'PDS-E_{par}/MMPDS'};
colors       = {'r', 'b', 'g'};
linestyles   = {'-', '--', '-.'};
markers      = {'o', 's', '^'};
speedColors  = [0.45 0.20 0.80; 1.00 0.00 1.00];
speedStyles  = {'--', '-.'};
speedMarkers = {'o', 's'};

% canvas of the paper figure (scalability_1x4.fig / block_1x4.fig);
% delete the Position argument to fall back on the MATLAB default size
fig = figure('Color', 'w', 'Position', [423 230 1074 647]);

axisLimits = [11.0, 13.5,  0.8,  8.8;
              11.0, 13.5,  13.5, 23.2;
               6.8,  9.4, -2.6,  5.5;
               6.8,  9.4,  5.5, 18.0];
xTicks = {11:1:13, 7:1:9};
yTicks = {-2:2:6, 0:5:20};
legLoc = {'southeast','southeast','northwest','southeast'};

for g = 1:2
    for q = 1:2
        panelIndex = (g - 1) * 2 + q;
        P = F1(panelIndex);

        parts  = strsplit(P.xlabel, ' | ');
        xName  = parts{1};
        titleT = parts{2};

        ax = subplot(3, 4, panelIndex, 'Parent', fig);
        hold(ax, 'on');

        if q == 1
            for m = 1:numel(P.x)
                plot(ax, P.x{m}, P.y{m}, ...
                    'LineWidth', 1.3, 'Color', colors{m}, ...
                    'LineStyle', linestyles{m}, ...
                    'Marker', markers{m}, 'MarkerSize', 3, ...
                    'MarkerFaceColor', 'w', ...
                    'DisplayName', LegendNames{m});
            end
            ylabel(ax, 'ln(wall-clock time(s))', 'FontSize', 9);
        else
            for k = 1:numel(P.x)
                plot(ax, P.x{k}, P.y{k}, ...
                    'LineWidth', 1.3, 'Color', speedColors(k,:), ...
                    'LineStyle', speedStyles{k}, ...
                    'Marker', speedMarkers{k}, 'MarkerSize', 3, ...
                    'MarkerFaceColor', 'w', ...
                    'DisplayName', speedNames{k});
            end
            ylabel(ax, 'Speedup', 'FontSize', 9);
        end

        xlim(ax, axisLimits(panelIndex, 1:2));
        ylim(ax, axisLimits(panelIndex, 3:4));
        xticks(ax, xTicks{g});
        yticks(ax, yTicks{q});
        xlabel(ax, {xName, titleT}, ...
            'FontSize', 9, 'Interpreter', 'latex');
        lg = legend(ax, 'Location', legLoc{panelIndex}, ...
            'Interpreter', 'tex', 'FontSize', 8);
        lg.ItemTokenSize = [14 8];
        set(ax, 'FontSize', 9);
        grid(ax, 'off');
        box(ax, 'on');
        hold(ax, 'off');
    end
end

outd = fullfile(here, 'figs');
if ~isfolder(outd), mkdir(outd); end
set(fig, 'PaperUnits', 'inches', ...
    'PaperSize', [11.2 6.74], 'PaperPosition', [0 0 11.2 6.74]);
print(fig, fullfile(outd, 'fig1.png'), '-dpng', '-r300');
savefig(fig, fullfile(outd, 'fig1.fig'));
try
    print(fig, fullfile(outd, 'fig1.pdf'), '-dpdf', '-vector');
catch ME
    warning('fig1.pdf was not written: %s', ME.message);
end
fprintf('Figure 1 saved to %s\n', outd);
end
