% Figure S15: does the May inversion-base height go along with the change in
% Southern California's May cloud area?
% Correlates three inversion metrics (mean ZBASE, median ZBASE, percent of
% soundings above 800 m) with the land area inside the 25% cloud contour,
% year by year.
%
% Needs two files in output/, so run these first:
%   socal_inversion_metrics.m -> socal_may_inversion_metrics.mat
%   Sat_Analysis_paper.m      -> socal_may_cloud_area.mat

clear; clc;

%% Paths
% Everything is relative to the repo folder, so nothing needs editing.
% Inputs come from data/ and external/; anything this script makes goes in output/.
this_dir  = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end   % empty if you run one section at a time
repo_root = fileparts(this_dir);
data_dir  = fullfile(repo_root, 'data');
ext_dir   = fullfile(repo_root, 'external');
out_dir   = fullfile(repo_root, 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

inv_file  = fullfile(out_dir, 'socal_may_inversion_metrics.mat');
area_file = fullfile(out_dir, 'socal_may_cloud_area.mat');

fprintf('Loading %s and %s...\n', inv_file, area_file);
INV  = load(inv_file);
AREA = load(area_file);

% Line the two up on the years they share, in case either has gaps
[years_common, ia, ib] = intersect(INV.years, AREA.years);
years_common = years_common(:);   % force column, avoids row/column broadcast bugs below
ia = ia(:); ib = ib(:);
if numel(years_common) < numel(INV.years) || numel(years_common) < numel(AREA.years)
    fprintf('NOTE: year ranges did not fully match; using %d common years (%d-%d).\n', ...
        numel(years_common), years_common(1), years_common(end));
end

mean_zbase   = INV.may_mean_zbase(ia)';
median_zbase = INV.may_median_zbase(ia)';
frac_high    = INV.may_frac_high(ia)';
area_km2     = AREA.area_series(ib)';

metrics = {mean_zbase, median_zbase, frac_high};
metric_names = {'Mean May ZBASE (m)', 'Median May ZBASE (m)', 'Fraction ZBASE > 800m (%)'};
metric_short = {'mean_zbase', 'median_zbase', 'frac_high800'};

%% Correlations
fprintf('\n=== Correlation: May inversion-base metrics vs. 25%% contour land area (SoCal) ===\n');
fprintf('N years = %d (%d-%d)\n\n', numel(years_common), years_common(1), years_common(end));

results = struct();
for k = 1:numel(metrics)
    x = metrics{k};
    valid = ~isnan(x) & ~isnan(area_km2);
    n_valid = sum(valid);

    if n_valid < 3
        fprintf('%s: insufficient valid years (N=%d) for correlation.\n', metric_names{k}, n_valid);
        continue;
    end

    [r_p, p_p] = corr(x(valid), area_km2(valid), 'Type', 'Pearson');
    [r_s, p_s] = corr(x(valid), area_km2(valid), 'Type', 'Spearman');

    fprintf('%-28s  Pearson r=%6.3f (p=%.4g)   Spearman r=%6.3f (p=%.4g)   N=%d\n', ...
        metric_names{k}, r_p, p_p, r_s, p_s, n_valid);

    results.(metric_short{k}).pearson_r  = r_p;
    results.(metric_short{k}).pearson_p  = p_p;
    results.(metric_short{k}).spearman_r = r_s;
    results.(metric_short{k}).spearman_p = p_s;
    results.(metric_short{k}).n          = n_valid;
end

%% Decade-average comparison
decade1_idx = find(years_common >= 1996 & years_common <= 2005);
decade2_idx = find(years_common >= 2006 & years_common <= 2015);
decade3_idx = find(years_common >= 2016 & years_common <= 2025);
decade_idx_list = {decade1_idx, decade2_idx, decade3_idx};
decade_labels = {'1996-2005', '2006-2015', '2016-2025'};

% Okabe-Ito colors, matching the decade contour colors used in Figure 4
OI_blue   = [0.000 0.447 0.698];
OI_vermil = [0.835 0.369 0.000];
OI_green  = [0.000 0.620 0.451];
decade_colors = {OI_blue, OI_vermil, OI_green};

% Per-year decade assignment (1/2/3), for scatter coloring
decade_of_year = nan(size(years_common));
for d = 1:3
    decade_of_year(decade_idx_list{d}) = d;
end

fprintf('\n=== Decadal averages ===\n');
fprintf('%-12s %14s %16s %18s %14s\n', 'Decade', 'MeanZBASE(m)', 'MedianZBASE(m)', 'Frac>800m(%)', 'Area(km^2)');
for d = 1:3
    idx = decade_idx_list{d};
    fprintf('%-12s %14.1f %16.1f %18.1f %14.0f\n', decade_labels{d}, ...
        mean(mean_zbase(idx), 'omitnan'), mean(median_zbase(idx), 'omitnan'), ...
        mean(frac_high(idx), 'omitnan'), mean(area_km2(idx), 'omitnan'));
end

%% Scatter plots
fig = figure('Position', [80, 80, 1500, 460]);
for k = 1:numel(metrics)
    ax = subplot(1, 3, k);
    x = metrics{k};
    valid = ~isnan(x) & ~isnan(area_km2);

    hold(ax, 'on');
    ch_leg = gobjects(1,3);
    for d = 1:3
        pts = valid & (decade_of_year == d);
        ch_leg(d) = scatter(ax, x(pts), area_km2(pts), 45, decade_colors{d}, 'filled', ...
            'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.4, 'DisplayName', decade_labels{d});
    end

    if sum(valid) >= 2
        pf = polyfit(x(valid), area_km2(valid), 1);
        xf = linspace(min(x(valid)), max(x(valid)), 50);
        plot(ax, xf, polyval(pf, xf), 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end

    if k == 1
        legend(ax, ch_leg, decade_labels, 'Location', 'best', 'FontSize', 11);
    end

    xlabel(ax, metric_names{k}, 'FontSize', 10);
    if k == 1
        ylabel(ax, 'Land area within 25% contour (km^2)', 'FontSize', 10);
    end
    fn = metric_short{k};
    if isfield(results, fn)
        title(ax, sprintf('r=%.2f (p=%.3g)', results.(fn).pearson_r, results.(fn).pearson_p), ...
            'FontSize', 10, 'FontWeight', 'bold');
    end
    grid(ax, 'on');
    set(ax, 'FontSize', 9);
end
sgtitle(fig, 'Southern California, May: Inversion-Base Height vs. 25% Cloud-Contour Land Area (1996-2025)', ...
    'FontSize', 12, 'FontWeight', 'bold');

saveas(fig, fullfile(out_dir, 'socal_inversion_vs_cloud_area_scatter.png'));
fprintf('\nSaved socal_inversion_vs_cloud_area_scatter.png\n');
fprintf('Done.\n');