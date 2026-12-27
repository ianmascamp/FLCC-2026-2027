% Figure 4: GOES daytime low clouds and population, 1996-2025.
% (a) Northern California: 1996-2025 average 25% contour for each month
% (b) Southern California: same
% (c) Southern California, May: 25% contour for each decade
% (d) Southern California, May: land area inside the 25% contour each year
%
% Also saves output/socal_may_cloud_area.mat, which socal_inversion_corr.m needs.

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

cache_file       = fullfile(data_dir, 'california_yearly_composites_daytime.mat');
county_shapefile = fullfile(ext_dir, 'cb_2024_us_county_500k', 'cb_2024_us_county_500k.shp');
coast_shapefile  = fullfile(ext_dir, 'gshhg-shp', 'GSHHS_shp', 'h', 'GSHHS_h_L1.shp');
landscan_file    = fullfile(ext_dir, 'landscan-usa-2021-day', 'landscan-usa-2021-conus-day.tif');

contour_threshold = 0.25;

year_start  = 1996;
year_end    = 2025;
years       = year_start:year_end;
decade1_idx = find(years >= 1996 & years <= 2005);
decade2_idx = find(years >= 2006 & years <= 2015);
decade3_idx = find(years >= 2016 & years <= 2025);
decade_labels   = {'1996-2005', '2006-2015', '2016-2025'};
decade_idx_list = {decade1_idx, decade2_idx, decade3_idx};

% Okabe-Ito colorblind-safe palette
OI_blue   = [0.000 0.447 0.698];
OI_vermil = [0.835 0.369 0.000];
OI_green  = [0.000 0.620 0.451];
decade_colors = {OI_blue, OI_vermil, OI_green};

OI_orange = [230/255 159/255 0.000];
OI_purple = [0.800 0.475 0.655];

summer_month_names  = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
summer_month_colors = {OI_vermil, OI_orange, OI_blue, OI_green, OI_purple};

%% Load cache
fprintf('Loading cached daytime composites from %s...\n', cache_file);
load(cache_file);
fprintf('Loaded.\n');
if ~exist('LON_TREND', 'var')
    [LON_TREND, LAT_TREND] = meshgrid(lon_subset_trend, lat_subset_trend);
end
[LON_CLC, LAT_CLC] = meshgrid(lon_subset_trend, lat_subset_trend);

%% Load shapefiles
fprintf('Loading county shapefile...\n');
counties_cb = shaperead(county_shapefile);

%% Load LandScan
fprintf('Loading LandScan population data...\n');
[pop_data_full, pop_R] = readgeoraster(landscan_file);
pop_data_full = double(pop_data_full);
pop_data_full(pop_data_full < 0)    = 0;
pop_data_full(isnan(pop_data_full)) = 0;
[pop_rows, pop_cols] = size(pop_data_full);
pop_lats_full = linspace(pop_R.LatitudeLimits(2),  pop_R.LatitudeLimits(1),  pop_rows);
pop_lons_full = linspace(pop_R.LongitudeLimits(1), pop_R.LongitudeLimits(2), pop_cols);
fprintf('LandScan loaded.\n');

%% Population colormap
pop_cmap_anchors = [0.98 0.98 0.96; 0.99 0.85 0.60; ...
                    0.98 0.55 0.20; 0.80 0.15 0.05; 0.45 0.02 0.02];
pop_cmap = zeros(256,3);
for c = 1:3
    pop_cmap(:,c) = interp1(linspace(0,1,5), pop_cmap_anchors(:,c), linspace(0,1,256));
end

%% Region definitions
regA.tag            = 'Northern California';
regA.lon_lim        = [-124.5, -120.5];
regA.lat_lim        = [36, 39];
regA.month_idx      = find(strcmp(summer_month_names, 'Jul'));
regA.apply_lon_mask = false;
regA.lon_mask_val   = NaN;
regA.legend_loc     = 'southwest';
regA.county_fs      = 6.5;
regA.is_socal       = false;
regA.annot_corner   = 'upper_right';

regB.tag            = 'Southern California';
regB.lon_lim        = [-121, -116.5];
regB.lat_lim        = [32, 35];
regB.month_idx      = find(strcmp(summer_month_names, 'May'));
regB.apply_lon_mask = true;
regB.lon_mask_val   = -116.5;
regB.legend_loc     = 'northeast';
regB.county_fs      = 6.5;
regB.is_socal       = true;
regB.annot_corner   = 'upper_right';
regB.excl_fn        = @(LAT_P, LON_P) (LAT_P > 34.5) & (LON_P > -116.3);

%% Figure 4
fig = figure('Position', [80, 80, 1400, 1050]);
panel_pos = { [0.055 0.555 0.40 0.40], [0.555 0.555 0.40 0.40], ...
              [0.055 0.070 0.40 0.40], [0.555 0.070 0.40 0.40] };

%% Panel (a): Northern California, all summer months, climatology
reg = regA;
fprintf('\n--- Panel (a): %s, all summer months climatology ---\n', reg.tag);
mon_fields_a = cell(1,5);
for m = 1:5
    Zm = mean(yearly_monthly_composite(:,:,m,:), 4, 'omitnan');
    if reg.apply_lon_mask
        Zm(lon_subset_trend > reg.lon_mask_val, :) = NaN;
    end
    mon_fields_a{m} = Zm;
end
pop_vals_a = zeros(1,5);
for m = 1:5
    [pop_vals_a(m), total_pop_a, ~, pop_sub_a, LON_Pa, LAT_Pa] = compute_population_in_contour( ...
        mon_fields_a{m}, reg, LON_CLC, LAT_CLC, pop_data_full, pop_lats_full, ...
        pop_lons_full, contour_threshold);
    fprintf('  %s population within %.0f%% contour: %.2f M  (%.1f%% of %.2f M total)\n', ...
        summer_month_names{m}, contour_threshold*100, pop_vals_a(m), ...
        100*pop_vals_a(m)*1e6/total_pop_a, total_pop_a/1e6);
end

ax_a = subplot(2,2,1); set(ax_a, 'Position', panel_pos{1});
draw_climatology_panel(ax_a, reg, mon_fields_a, summer_month_names, summer_month_colors, ...
    LON_Pa, LAT_Pa, pop_sub_a, pop_cmap, LON_TREND, LAT_TREND, counties_cb, ...
    coast_shapefile, contour_threshold, pop_vals_a, 'a');

%% Panel (b): Southern California, all summer months, climatology
reg = regB;
fprintf('\n--- Panel (b): %s, all summer months climatology ---\n', reg.tag);
mon_fields_b = cell(1,5);
for m = 1:5
    Zm = mean(yearly_monthly_composite(:,:,m,:), 4, 'omitnan');
    if reg.apply_lon_mask
        Zm(lon_subset_trend > reg.lon_mask_val, :) = NaN;
    end
    mon_fields_b{m} = Zm;
end
pop_vals_b = zeros(1,5);
for m = 1:5
    [pop_vals_b(m), total_pop_b, ~, pop_sub_b, LON_Pb, LAT_Pb] = compute_population_in_contour( ...
        mon_fields_b{m}, reg, LON_CLC, LAT_CLC, pop_data_full, pop_lats_full, ...
        pop_lons_full, contour_threshold);
    fprintf('  %s population within %.0f%% contour: %.2f M  (%.1f%% of %.2f M total)\n', ...
        summer_month_names{m}, contour_threshold*100, pop_vals_b(m), ...
        100*pop_vals_b(m)*1e6/total_pop_b, total_pop_b/1e6);
end

ax_b = subplot(2,2,2); set(ax_b, 'Position', panel_pos{2});
draw_climatology_panel(ax_b, reg, mon_fields_b, summer_month_names, summer_month_colors, ...
    LON_Pb, LAT_Pb, pop_sub_b, pop_cmap, LON_TREND, LAT_TREND, counties_cb, ...
    coast_shapefile, contour_threshold, pop_vals_b, 'b');

%% Panel (c): Southern California, May, decadal contours
fprintf('\n--- Panel (c): %s, %s decadal contours ---\n', reg.tag, summer_month_names{reg.month_idx});
d1 = mean(yearly_monthly_composite(:,:,reg.month_idx,decade1_idx), 4, 'omitnan');
d2 = mean(yearly_monthly_composite(:,:,reg.month_idx,decade2_idx), 4, 'omitnan');
d3 = mean(yearly_monthly_composite(:,:,reg.month_idx,decade3_idx), 4, 'omitnan');
dec_fields = {d1, d2, d3};
for d = 1:3
    Zd = dec_fields{d};
    if reg.apply_lon_mask
        Zd(lon_subset_trend > reg.lon_mask_val, :) = NaN;
    end
    dec_fields{d} = Zd;
end

decade_pop_vals = zeros(1,3);
decade_pop_pct  = zeros(1,3);
for d = 1:3
    [decade_pop_vals(d), total_pop_c, ~, ~, ~, ~] = compute_population_in_contour( ...
        dec_fields{d}, reg, LON_CLC, LAT_CLC, pop_data_full, pop_lats_full, ...
        pop_lons_full, contour_threshold);
    decade_pop_pct(d) = 100*decade_pop_vals(d)*1e6/total_pop_c;
    fprintf('  %s population within %.0f%% contour: %.2f M  (%.1f%% of %.2f M total)\n', ...
        decade_labels{d}, contour_threshold*100, decade_pop_vals(d), decade_pop_pct(d), total_pop_c/1e6);
end

ax_c = subplot(2,2,3); set(ax_c, 'Position', panel_pos{3});
draw_decadal_panel(ax_c, reg, dec_fields, decade_labels, decade_colors, ...
    pop_sub_b, LON_Pb, LAT_Pb, pop_cmap, LON_TREND, LAT_TREND, counties_cb, ...
    coast_shapefile, contour_threshold, 'c');

%% Panel (d): Southern California, May, land-area trend
fprintf('\n--- Panel (d): %s, %s land-area trend ---\n', reg.tag, summer_month_names{reg.month_idx});
[trend_land_mask, pixel_area_km2] = build_trend_land_mask(reg, lon_subset_trend, ...
    lat_subset_trend, pop_data_full, pop_lats_full, pop_lons_full);

area_series = nan(1, numel(years));
for y = 1:numel(years)
    Zy = yearly_monthly_composite(:,:,reg.month_idx,y);
    if reg.apply_lon_mask
        Zy(lon_subset_trend > reg.lon_mask_val, :) = NaN;
    end
    inside_y = (Zy > contour_threshold) & trend_land_mask & ~isnan(Zy);
    area_series(y) = sum(pixel_area_km2(inside_y), 'omitnan');
end

decade_area_avg = zeros(1,3);
for d = 1:3
    decade_area_avg(d) = mean(area_series(decade_idx_list{d}), 'omitnan');
    fprintf('  %s land area: %.0f km^2\n', decade_labels{d}, decade_area_avg(d));
end
fprintf('  Annual land area series (km^2):\n');
for y = 1:numel(years)
    fprintf('    %d: %.0f\n', years(y), area_series(y));
end

save(fullfile(out_dir, 'socal_may_cloud_area.mat'), 'years', 'area_series', 'decade_area_avg', 'decade_labels');
fprintf('Saved socal_may_cloud_area.mat\n');

ax_d = subplot(2,2,4); set(ax_d, 'Position', panel_pos{4});
hold(ax_d, 'on');
for d = 1:3
    yrs_d = years(decade_idx_list{d});
    plot(ax_d, [yrs_d(1), yrs_d(end)], [decade_area_avg(d), decade_area_avg(d)], '--', ...
        'Color', decade_colors{d}, 'LineWidth', 2.2, 'HandleVisibility', 'off');
end
plot(ax_d, years, area_series, '-o', 'Color', [0.2 0.2 0.2], ...
    'MarkerSize', 5, 'LineWidth', 1.6, 'MarkerFaceColor', [0.2 0.2 0.2]);

xlim(ax_d, [year_start, year_end]);
set(ax_d, 'FontSize', 13, 'Box', 'on', 'Layer', 'top');   % ticks first, then the labels
xlabel(ax_d, 'Year', 'FontSize', 15);
ylabel(ax_d, sprintf('Land area > %.0f%% (km^2)', contour_threshold*100), 'FontSize', 15);
grid(ax_d, 'on'); ax_d.YGrid = 'on'; ax_d.XGrid = 'off';
add_panel_label(ax_d, 'd');

saveas(fig, fullfile(out_dir, 'california_figure4_merged.png'));
fprintf('\nSaved california_figure4_merged.png\n');
fprintf('Done.\n');


%% Helper functions

function [pop_val, total_pop, land_mask, pop_sub, LON_P, LAT_P] = ...
    compute_population_in_contour(Z, reg, LON_CLC, LAT_CLC, pop_data_full, ...
        pop_lats_full, pop_lons_full, contour_threshold)
    % People (millions) inside the contour, plus the region's total population.
    lat_idx = find(pop_lats_full >= reg.lat_lim(1) & pop_lats_full <= reg.lat_lim(2));
    lon_idx = find(pop_lons_full >= reg.lon_lim(1) & pop_lons_full <= reg.lon_lim(2));
    pop_sub = pop_data_full(lat_idx, lon_idx);
    [LON_P, LAT_P] = meshgrid(pop_lons_full(lon_idx), pop_lats_full(lat_idx));

    if isfield(reg, 'excl_fn') && ~isempty(reg.excl_fn)
        excl = reg.excl_fn(LAT_P, LON_P);
    else
        excl = false(size(LAT_P));
    end
    land_mask = (pop_sub > 0) & ~excl;
    total_pop = sum(pop_sub(land_mask), 'omitnan');

    cloud_grid = interp2(LON_CLC, LAT_CLC, Z', LON_P, LAT_P, 'linear');
    inside     = (cloud_grid > contour_threshold) & land_mask & ~isnan(cloud_grid);
    pop_val    = sum(pop_sub(inside), 'omitnan') / 1e6;
end


function draw_climatology_panel(ax, reg, mon_fields, month_names, month_colors, ...
        LON_P, LAT_P, pop_sub, pop_cmap, LON_TREND, LAT_TREND, counties_cb, ...
        coast_shapefile, contour_threshold, pop_vals, panel_letter)
    % mon_fields: 1x5 cell of climatological cloud-fraction fields (May..Sep).
    % pop_vals: 1x5 population-in-contour (millions), annotated per month.
    set(ax, 'Color', [0.75 0.88 1.0]); hold(ax, 'on');
    pcolor(ax, LON_P, LAT_P, log10(pop_sub + 1)); shading(ax, 'flat');
    colormap(ax, pop_cmap); caxis(ax, [0, 4]);
    cb = colorbar(ax, 'Location', 'eastoutside');
    cb.Ticks = [0,1,2,3,4]; cb.TickLabels = {'0','10','100','1 k','10 k'}; cb.FontSize = 12;
    cb.Label.String = 'Population per cell'; cb.Label.FontSize = 14;

    buf  = 0.5;
    bbox = [reg.lon_lim(1)-buf, reg.lat_lim(1)-buf; reg.lon_lim(2)+buf, reg.lat_lim(2)+buf];
    coast_reg = shaperead(coast_shapefile, 'BoundingBox', bbox);

    plot_counties(ax, counties_cb, reg);
    for k = 1:length(coast_reg)
        plot(ax, coast_reg(k).X, coast_reg(k).Y, '-', 'Color', [0.4 0.4 0.4], ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
    end

    ch_leg = gobjects(1,5);
    for m = 1:5
        [~, ch_leg(m)] = contour(ax, LON_TREND, LAT_TREND, mon_fields{m}'*100, ...
            [contour_threshold*100, contour_threshold*100], '-', 'LineWidth', 2.2, ...
            'LineColor', month_colors{m});
        ch_leg(m).DisplayName      = month_names{m};
        ch_leg(m).HandleVisibility = 'on';
    end
    xlim(ax, reg.lon_lim); ylim(ax, reg.lat_lim);
    mean_lat = mean(reg.lat_lim) * pi / 180;
    daspect(ax, [1, cos(mean_lat), 1]); box(ax, 'on');
    % Set the tick size first, since changing the axes FontSize resizes the labels too
    set(ax, 'FontSize', 13);
    xlabel(ax, 'Longitude', 'FontSize', 15); ylabel(ax, 'Latitude', 'FontSize', 15);

    % Month legend in the bottom left of both (a) and (b)
    legend(ax, ch_leg, month_names, 'Location', 'southwest', 'FontSize', 12);

    % Per-month population annotation block
    annot_lines = cell(1,5);
    for m = 1:5
        annot_lines{m} = sprintf('%s: %.2f M', month_names{m}, pop_vals(m));
    end
    annotation_str = strjoin(annot_lines, newline);

    annot_margin = 3;   % padding inside the white box, in points
    switch reg.annot_corner
        case 'upper_right'
            ax_x = reg.lon_lim(2); ax_y = reg.lat_lim(2);   % right in the corner
            h_align = 'right'; v_align = 'top';
        case 'upper_left'
            ax_x = reg.lon_lim(1)+0.12; ax_y = reg.lat_lim(2)-0.12;
            h_align = 'left'; v_align = 'top';
        case 'lower_right'
            ax_x = reg.lon_lim(2)-0.12; ax_y = reg.lat_lim(1)+0.12;
            h_align = 'right'; v_align = 'bottom';
        otherwise % 'lower_left'
            ax_x = reg.lon_lim(1)+0.12; ax_y = reg.lat_lim(1)+0.45;   % raised to clear the (b) panel label
            h_align = 'left'; v_align = 'bottom';
    end
    ht = text(ax, ax_x, ax_y, annotation_str, ...
        'FontSize', 11, 'FontWeight', 'normal', 'Color', [0.15 0.15 0.15], ...
        'BackgroundColor', [1 1 1 0.75], 'Margin', annot_margin, ...
        'HorizontalAlignment', h_align, 'VerticalAlignment', v_align);
    if strcmp(reg.annot_corner, 'upper_right')
        % The white box sticks out past the text by the margin, so pull it
        % back in by that much so its edges sit on the corner
        ht.Units = 'points';
        ht.Position(1:2) = ht.Position(1:2) - annot_margin;
        ht.Units = 'data';
    end

    add_panel_label(ax, panel_letter);
end


function draw_decadal_panel(ax, reg, dec_fields, decade_labels, decade_colors, ...
        pop_sub, LON_P, LAT_P, pop_cmap, LON_TREND, LAT_TREND, counties_cb, ...
        coast_shapefile, contour_threshold, panel_letter)
    set(ax, 'Color', [0.75 0.88 1.0]); hold(ax, 'on');
    pcolor(ax, LON_P, LAT_P, log10(pop_sub + 1)); shading(ax, 'flat');
    colormap(ax, pop_cmap); caxis(ax, [0, 4]);
    cb = colorbar(ax, 'Location', 'eastoutside');
    cb.Ticks = [0,1,2,3,4]; cb.TickLabels = {'0','10','100','1 k','10 k'}; cb.FontSize = 12;
    cb.Label.String = 'Population per cell'; cb.Label.FontSize = 14;

    buf  = 0.5;
    bbox = [reg.lon_lim(1)-buf, reg.lat_lim(1)-buf; reg.lon_lim(2)+buf, reg.lat_lim(2)+buf];
    coast_reg = shaperead(coast_shapefile, 'BoundingBox', bbox);

    plot_counties(ax, counties_cb, reg);
    for k = 1:length(coast_reg)
        plot(ax, coast_reg(k).X, coast_reg(k).Y, '-', 'Color', [0.4 0.4 0.4], ...
            'LineWidth', 0.8, 'HandleVisibility', 'off');
    end

    ch_leg = gobjects(3,1);
    for d = 1:3
        [~, ch_leg(d)] = contour(ax, LON_TREND, LAT_TREND, dec_fields{d}'*100, ...
            [contour_threshold*100, contour_threshold*100], '-', 'LineWidth', 2.2, ...
            'LineColor', decade_colors{d});
        ch_leg(d).DisplayName = decade_labels{d}; ch_leg(d).HandleVisibility = 'on';
    end
    xlim(ax, reg.lon_lim); ylim(ax, reg.lat_lim);
    mean_lat = mean(reg.lat_lim) * pi / 180;
    daspect(ax, [1, cos(mean_lat), 1]); box(ax, 'on');
    % Set the tick size first, since changing the axes FontSize resizes the labels too
    set(ax, 'FontSize', 13);
    xlabel(ax, 'Longitude', 'FontSize', 15); ylabel(ax, 'Latitude', 'FontSize', 15);

    lg = legend(ax, ch_leg, decade_labels, 'Location', reg.legend_loc, 'FontSize', 12);
    if strcmp(reg.legend_loc, 'northeast')
        snap_to_upper_right(ax, lg);
    end

    add_panel_label(ax, panel_letter);
end


function snap_to_upper_right(ax, lg)
    % MATLAB's 'northeast' leaves a small gap, so move the legend until its
    % top-right corner sits on the top-right corner of the map. tightPosition
    % gives the box the map is actually drawn in (smaller than ax.Position
    % because of daspect).
    drawnow;
    pb = tightPosition(ax);          % figure-normalized, same as the legend
    lg.Units = 'normalized';
    lp = lg.Position;
    lg.Position = [pb(1)+pb(3)-lp(3), pb(2)+pb(4)-lp(4), lp(3), lp(4)];
end


function add_panel_label(ax, letter)
    % Panel letter, e.g. (a), just above the top-left corner of the axes
    text(ax, 0, 1.01, sprintf('(%s)', letter), 'Units', 'normalized', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', [0 0 0], ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
        'Clipping', 'off', 'HandleVisibility', 'off');
end


function plot_counties(ax, counties_cb, reg)
    for i = 1:length(counties_cb)
        if strcmp(counties_cb(i).STATEFP, '06')
            cx = counties_cb(i).X; cy = counties_cb(i).Y;
            vp = ~isnan(cx) & ~isnan(cy);
            if isempty(cx(vp)), continue; end
            in_view = any(cx(vp) >= reg.lon_lim(1) & cx(vp) <= reg.lon_lim(2) & ...
                          cy(vp) >= reg.lat_lim(1) & cy(vp) <= reg.lat_lim(2));
            if in_view
                plot(ax, cx, cy, 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5, ...
                    'HandleVisibility', 'off');
            end
        end
    end
    if isfield(reg, 'is_socal') && reg.is_socal
        plot(ax, [-116.1, -114.719], [32.618, 32.718], 'Color', [0.55 0.55 0.55], ...
            'LineWidth', 0.5, 'HandleVisibility', 'off');
    end
end


function [trend_land_mask, pixel_area_km2] = build_trend_land_mask(reg, ...
        lon_subset_trend, lat_subset_trend, pop_data_full, pop_lats_full, pop_lons_full)
    % Land mask and cell areas on the GOES grid, for panel (d).
    % A GOES cell counts as land if at least half of the LandScan pixels under
    % it are land. Cell areas come from the actual grid spacing (printed below
    % as a check), with the longitude spacing shrunk by cos(latitude).

    lat_idx = find(pop_lats_full >= reg.lat_lim(1)-1 & pop_lats_full <= reg.lat_lim(2)+1);
    lon_idx = find(pop_lons_full >= reg.lon_lim(1)-1 & pop_lons_full <= reg.lon_lim(2)+1);
    land_fine = double(pop_data_full(lat_idx, lon_idx) > 0);
    [LON_fine, LAT_fine] = meshgrid(pop_lons_full(lon_idx), pop_lats_full(lat_idx));

    [LON_TR, LAT_TR] = meshgrid(lon_subset_trend, lat_subset_trend);
    land_frac = interp2(LON_fine, LAT_fine, land_fine, LON_TR, LAT_TR, 'linear');
    trend_land_mask = (land_frac >= 0.5)';   % transpose to (lon,lat) to match Z orientation
    trend_land_mask(isnan(trend_land_mask)) = false;

    if isfield(reg, 'excl_fn') && ~isempty(reg.excl_fn)
        excl_TR = reg.excl_fn(LAT_TR, LON_TR)';
        trend_land_mask = trend_land_mask & ~excl_TR;
    end
    if reg.apply_lon_mask
        trend_land_mask(lon_subset_trend > reg.lon_mask_val, :) = false;
    end

    % Pixel area in km^2 (changes with latitude)
    dlon_deg = abs(mean(diff(lon_subset_trend)));
    dlat_deg = abs(mean(diff(lat_subset_trend)));
    km_per_deg_lat = 111.32;
    lat_row = lat_subset_trend(:)';                          % 1 x nlat
    km_per_deg_lon = 111.32 * cosd(lat_row);                  % 1 x nlat
    area_per_lat = (dlat_deg*km_per_deg_lat) .* (dlon_deg*km_per_deg_lon);  % 1 x nlat
    pixel_area_km2 = repmat(area_per_lat, numel(lon_subset_trend), 1);     % nlon x nlat

    fprintf('  Trend-grid spacing: %.4f deg lon x %.4f deg lat\n', dlon_deg, dlat_deg);
    fprintf('  Pixel area at mid-latitude (%.1fN): %.2f km^2\n', mean(reg.lat_lim), ...
        interp1(lat_row, area_per_lat, mean(reg.lat_lim)));
end