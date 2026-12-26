%% Figure S12: sensitivity of population estimates to the FLCC frequency threshold
% Population inside the 1996-2025 climatological GOES daytime FLCC contour,
% for each summer month, as the contour threshold varies from 5% to 60%.
%   (a) Northern California   (b) Southern California
% Regions, masks, and the population method are the same as in
% Sat_Analysis_paper.m (Figure 4), so the 25% values match Figure 4.
%
% Inputs : data/california_yearly_composites_daytime.mat
%          external/landscan-usa-2021-day/landscan-usa-2021-conus-day.tif
% Output : output/FigS12_threshold_sensitivity.png
% Needs the Mapping Toolbox (readgeoraster).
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

cache_file    = fullfile(data_dir, 'california_yearly_composites_daytime.mat');
landscan_file = fullfile(ext_dir, 'landscan-usa-2021-day', 'landscan-usa-2021-conus-day.tif');
out_png       = fullfile(out_dir, 'FigS12_threshold_sensitivity.png');

%% Settings
thresholds        = 0.05:0.025:0.60;   % cloud-frequency thresholds (fraction)
default_threshold = 0.25;              % threshold used in the paper

summer_month_names  = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
summer_month_colors = {[0.835 0.369 0.000], [0.902 0.624 0.000], ...   % Okabe-Ito, as in Figure 4
                       [0.000 0.447 0.698], [0.000 0.620 0.451], [0.800 0.475 0.655]};

% Regions (same as Figure 4)
regs(1).tag            = 'Northern California';
regs(1).lon_lim        = [-124.5, -120.5];
regs(1).lat_lim        = [36, 39];
regs(1).apply_lon_mask = false;
regs(1).lon_mask_val   = NaN;
regs(1).excl_fn        = [];

regs(2).tag            = 'Southern California';
regs(2).lon_lim        = [-121, -116.5];
regs(2).lat_lim        = [32, 35];
regs(2).apply_lon_mask = true;
regs(2).lon_mask_val   = -116.5;
regs(2).excl_fn        = @(LAT_P, LON_P) (LAT_P > 34.5) & (LON_P > -116.3);

%% Load data
fprintf('Loading %s...\n', cache_file);
load(cache_file, 'yearly_monthly_composite', 'lon_subset_trend', 'lat_subset_trend');
[LON_CLC, LAT_CLC] = meshgrid(lon_subset_trend, lat_subset_trend);

fprintf('Loading LandScan...\n');
[pop_raw, pop_R] = readgeoraster(landscan_file);
[pop_rows, pop_cols] = size(pop_raw);
pop_lats_full = linspace(pop_R.LatitudeLimits(2),  pop_R.LatitudeLimits(1),  pop_rows);
pop_lons_full = linspace(pop_R.LongitudeLimits(1), pop_R.LongitudeLimits(2), pop_cols);

%% Population vs. threshold
% pop{r}(m, k) = people (millions) in region r, month m, above thresholds(k)
pop       = cell(1, 2);
total_pop = zeros(1, 2);
for r = 1:2
    reg = regs(r);

    % LandScan subset and land mask for this region
    lat_idx = find(pop_lats_full >= reg.lat_lim(1) & pop_lats_full <= reg.lat_lim(2));
    lon_idx = find(pop_lons_full >= reg.lon_lim(1) & pop_lons_full <= reg.lon_lim(2));
    pop_sub = double(pop_raw(lat_idx, lon_idx));
    pop_sub(pop_sub < 0 | isnan(pop_sub)) = 0;
    [LON_P, LAT_P] = meshgrid(pop_lons_full(lon_idx), pop_lats_full(lat_idx));
    if isempty(reg.excl_fn)
        excl = false(size(LAT_P));
    else
        excl = reg.excl_fn(LAT_P, LON_P);
    end
    land_mask    = (pop_sub > 0) & ~excl;
    total_pop(r) = sum(pop_sub(land_mask));

    pop{r} = zeros(5, numel(thresholds));
    for m = 1:5
        Zm = mean(yearly_monthly_composite(:,:,m,:), 4, 'omitnan');   % 1996-2025 climatology
        if reg.apply_lon_mask
            Zm(lon_subset_trend > reg.lon_mask_val, :) = NaN;
        end
        cloud_grid = interp2(LON_CLC, LAT_CLC, Zm', LON_P, LAT_P, 'linear');
        ok = land_mask & ~isnan(cloud_grid);
        cg = cloud_grid(ok);
        pv = pop_sub(ok);
        for k = 1:numel(thresholds)
            pop{r}(m, k) = sum(pv(cg > thresholds(k))) / 1e6;
        end
    end

    k25 = find(abs(thresholds - default_threshold) < 1e-9);
    fprintf('\n%s (total %.2f M):\n', reg.tag, total_pop(r)/1e6);
    for m = 1:5
        fprintf('  %s at %.0f%%: %.2f M (%.1f%%)\n', summer_month_names{m}, ...
            default_threshold*100, pop{r}(m, k25), 100*pop{r}(m, k25)*1e6/total_pop(r));
    end
end
clear pop_raw

%% Figure
fig = figure('Position', [60, 80, 1500, 700], 'Color', 'w');
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
title(tl, 'Threshold Sensitivity: Population within Low-Cloud Contour (1996–2025 Mean)', ...
    'FontSize', 14, 'FontWeight', 'bold');
letters = {'a', 'b'};
x_pct   = thresholds * 100;

for r = 1:2
    ax = nexttile(tl, r);
    yyaxis(ax, 'left');
    hold(ax, 'on');
    h = gobjects(1, 5);
    for m = 1:5
        h(m) = plot(ax, x_pct, pop{r}(m, :), '-o', 'Color', summer_month_colors{m}, ...
            'MarkerFaceColor', summer_month_colors{m}, 'MarkerSize', 5, 'LineWidth', 2);
    end
    ylabel(ax, 'Population within contour (millions)', 'FontSize', 11);
    yl = [0, ceil(max(pop{r}(:)) * 1.15)];
    ylim(ax, yl);
    xline(ax, default_threshold*100, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.5);
    text(ax, default_threshold*100 + 0.6, yl(2)*0.83, sprintf('Default\n(%.0f%%)', default_threshold*100), ...
        'FontSize', 9, 'Color', [0.3 0.3 0.3], 'VerticalAlignment', 'top');

    % Right axis: the same values as a percentage of the region's population
    yyaxis(ax, 'right');
    ylim(ax, yl * 1e6 / total_pop(r) * 100);
    ylabel(ax, 'Population within contour (%)', 'FontSize', 11);

    ax.YAxis(1).Color = 'k';
    ax.YAxis(2).Color = [0.4 0.4 0.4];
    xlim(ax, [x_pct(1), x_pct(end)]);
    xlabel(ax, 'Cloud cover threshold (%)', 'FontSize', 11);
    grid(ax, 'on');  box(ax, 'on');
    set(ax, 'FontSize', 10);
    title(ax, sprintf('%s\nPopulation vs. Cloud Cover Threshold by Summer Month', regs(r).tag), ...
        'FontSize', 12);
    legend(ax, h, summer_month_names, 'Location', 'northeast', 'FontSize', 10);
    text(ax, -0.12, 1.06, letters{r}, 'Units', 'normalized', 'FontSize', 16, ...
        'FontWeight', 'bold');
end

exportgraphics(fig, out_png, 'Resolution', 300);
fprintf('\nSaved %s\n', out_png);