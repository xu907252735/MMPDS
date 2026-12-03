function demo_fig2()
%DEMO_FIG2  Figure 2: iteration time and estimated working-array storage
%   at 25% missingness on Covtype (a, b) and SVHN_a (c, d).
%
%   Storage is estimated as 5 r k x 8 bytes for five double-precision arrays
%   of size r-by-k, where r and k count the samples and clusters in the
%   distance block; it is expressed in decimal GB before taking the natural
%   logarithm.  The curves, the legend entries and the panel titles are taken
%   from result/fig2.mat.

here = fileparts(mfilename('fullpath'));
S  = load(fullfile(here,'result','fig2.mat')); F2 = S.F2;

colors     = {'r', 'm', 'g', 'b'};
linestyles = {'-', '--', '-.', ':'};
markers    = {'o', 's', '^', 'd'};

% canvas of the paper figure (scalability_1x4.fig / block_1x4.fig);
% delete the Position argument to fall back on the MATLAB default size
fig = figure('Color', 'w', 'Position', [423 230 1074 647]);

axisLimits = [6.1, 8.7,  -0.9,  4.3;
              6.1, 8.7, -1.3,  5.3;
              6.1, 8.7,  4.8,  8.8;
              6.1, 8.7, -1.3,  5.4];
legLoc = {'southeast','southeast','southeast','southeast'};

for g = 1:2
    for q = 1:2
        panelIndex = (g - 1) * 2 + q;
        P = F2(panelIndex);

        parts  = strsplit(P.xlabel, ' | ');
        xName  = parts{1};
        titleT = parts{2};

        ax = subplot(3, 4, panelIndex, 'Parent', fig);
        hold(ax, 'on');

        if q == 1
            ylab = 'ln(wall-clock time(s))';
        else
            ylab = 'ln(storage(GB))';
        end

        % 128 GB reference line in the storage panels, kept out of the legend
        if q == 2
            plot(ax, [6.2 8.6], log([128 128]), 'k--', 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            text(ax, 6.25, log(128)-0.42, '128 GB', 'FontSize', 7);
        end

        for m = 1:numel(P.x)
            plot(ax, P.x{m}, P.y{m}, ...
                'LineWidth', 1.3, 'Color', colors{m}, ...
                'LineStyle', linestyles{m}, ...
                'Marker', markers{m}, 'MarkerSize', 3, ...
                'MarkerFaceColor', 'w', ...
                'DisplayName', P.name{m});
        end
        ylabel(ax, ylab, 'FontSize', 9);

        xlim(ax, axisLimits(panelIndex, 1:2));
        ylim(ax, axisLimits(panelIndex, 3:4));
        xticks(ax, 6.5:0.5:8.5);
        if q == 1
            yticks(ax, floor(axisLimits(panelIndex,3)):1:ceil(axisLimits(panelIndex,4)));
        else
            yticks(ax, -1:1:5);
        end
        xlabel(ax, {xName, titleT}, ...
            'FontSize', 9, 'Interpreter', 'latex');
        % one shared legend, in the first panel only
        if panelIndex == 1
            lg = legend(ax, 'Location', legLoc{panelIndex}, ...
                'Interpreter', 'latex', 'FontSize', 7);
            lg.ItemTokenSize = [14 8];
        end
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
print(fig, fullfile(outd, 'fig2.png'), '-dpng', '-r300');
savefig(fig, fullfile(outd, 'fig2.fig'));
try
    print(fig, fullfile(outd, 'fig2.pdf'), '-dpdf', '-vector');
catch ME
    warning('fig2.pdf was not written: %s', ME.message);
end
fprintf('Figure 2 saved to %s\n', outd);
end
