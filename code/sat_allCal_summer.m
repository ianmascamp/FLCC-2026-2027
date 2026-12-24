%% STANDALONE: All-California GOES daytime low-cloud contours
%% (a) 1996-2025 climatological contour (contour_threshold) for each summer month, May-Sep
%% (b) Decadal contours (1996-2005, 2006-2015, 2016-2025) for decadal_month
%%
%% Optional coastal mask: cloud cells farther than coast_mask_km from the
%% Pacific coastline are set to NaN before contouring.
%%
%% Needs the Mapping Toolbox (shaperead, maptrimp, polysplit).
%% Not yet run in MATLAB.
clear; clc;

%% ========== CONFIGURATION ==========
%% ── Repository paths (relative; works on any computer) ──────────────────
% Scripts live in code/; data in data/; downloaded third-party files in
% external/; everything this script writes goes to output/.
this_dir  = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end   % e.g. when running a section
repo_root = fileparts(this_dir);
data_dir  = fullfile(repo_root, 'data');
ext_dir   = fullfile(repo_root, 'external');
out_dir   = fullfile(repo_root, 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

cache_file       = fullfile(data_dir, 'california_yearly_composites_daytime.mat');
county_shapefile = fullfile(ext_dir, 'cb_2024_us_county_500k', 'cb_2024_us_county_500k.shp');
coast_shapefile  = fullfile(ext_dir, 'gshhg-shp', 'GSHHS_shp', 'h', 'GSHHS_h_L1.shp');

contour_threshold = 0.25;       % 25%

decadal_month = 'May';          % 'May','Jun','Jul','Aug','Sep', or 'May-Sep' (summer mean)

% Coastal distance mask
use_coast_mask  = true;
coast_mask_km   = 80;
coast_mask_side = 'land';       % 'land' = mask only inland cells beyond coast_mask_km
                                % 'both' = also mask offshore cells beyond coast_mask_km
show_mask_line  = true;         % dotted line where the mask cuts off on land
pacific_max_lon = -115.5;       % coastline points east of this are ignored (keeps out the Gulf of California)

% Map extent (clipped to the GOES grid if the grid is smaller)
ca_lon_lim = [-124.6, -114.0];
ca_lat_lim = [32.3, 42.1];

year_start = 1996;
year_end   = 2025;

out_png   = fullfile(out_dir, 'california_all_contours.png');
save_png  = true;

%% ========== FIXED SETTINGS ==========
years = year_start:year_end;
summer_month_names = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
decade_ranges   = [1996 2005; 2006 2015; 2016 2025];
decade_labels   = {'1996–2005', '2006–2015', '2016–2025'};

% Okabe-Ito colorblind-safe palette
OI_blue   = [0.000 0.447 0.698];
OI_sky    = [0.337 0.706 0.914];
OI_green  = [0.000 0.620 0.451];
OI_orange = [0.902 0.624 0.000];
OI_vermil = [0.835 0.369 0.000];
month_colors  = {OI_blue, OI_sky, OI_green, OI_orange, OI_vermil};
decade_colors = {OI_blue, OI_vermil, OI_green};
land_color    = [0.94 0.94 0.92];

%% ========== LOAD GOES CACHE ==========
fprintf('Loading %s...\n', cache_file);
load(cache_file, 'yearly_monthly_composite', 'lon_subset_trend', 'lat_subset_trend');
lon_vec = lon_subset_trend(:);
lat_vec = lat_subset_trend(:);
% yearly_monthly_composite is [nlon x nlat x 5 months (May-Sep) x nyears]
if size(yearly_monthly_composite, 4) ~= numel(years)
    error('Cache has %d years but year_start:year_end gives %d.', ...
        size(yearly_monthly_composite, 4), numel(years));
end
fprintf('GOES grid: lon %.2f to %.2f, lat %.2f to %.2f\n', ...
    min(lon_vec), max(lon_vec), min(lat_vec), max(lat_vec));

lon_lim = [max(ca_lon_lim(1), min(lon_vec)), min(ca_lon_lim(2), max(lon_vec))];
lat_lim = [max(ca_lat_lim(1), min(lat_vec)), min(ca_lat_lim(2), max(lat_vec))];
if ~isequal(lon_lim, ca_lon_lim) || ~isequal(lat_lim, ca_lat_lim)
    fprintf('NOTE: GOES grid does not cover all of California; map clipped to lon [%.2f %.2f], lat [%.2f %.2f]\n', ...
        lon_lim, lat_lim);
end

[LON_TREND, LAT_TREND] = meshgrid(lon_vec, lat_vec);

%% ========== LOAD SHAPEFILES ==========
fprintf('Loading shapefiles...\n');
counties_cb = shaperead(county_shapefile);
coast_S = shaperead(coast_shapefile, 'BoundingBox', ...
    [lon_lim(1)-2, lat_lim(1)-2; lon_lim(2)+2, lat_lim(2)+2]);

%% ========== COASTAL MASK ==========
if use_coast_mask
    [keep, dist_km, is_land] = build_coast_mask(lon_vec, lat_vec, coast_S, ...
        lat_lim, coast_mask_km, coast_mask_side, pacific_max_lon);
else
    keep    = true(numel(lon_vec), numel(lat_vec));
    dist_km = [];  is_land = [];
end

%% ========== FIELDS ==========
% (a) climatology for each month
clim_m = mean(yearly_monthly_composite, 4, 'omitnan');     % nlon x nlat x 5
for m = 1:5
    Zm = clim_m(:,:,m);  Zm(~keep) = NaN;  clim_m(:,:,m) = Zm;
end

% (b) decadal fields
dec_fields = cell(1,3);
for d = 1:3
    yidx = years >= decade_ranges(d,1) & years <= decade_ranges(d,2);
    dec_fields{d} = month_field(yearly_monthly_composite, yidx, decadal_month, summer_month_names);
    dec_fields{d}(~keep) = NaN;
end

%% ========== FIGURE ==========
fig = figure('Position', [80, 80, 1150, 820], 'Color', 'w');
tl  = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---------- (a) monthly climatological contours ----------
ax_a = nexttile(tl, 1);
draw_land(ax_a, coast_S, lon_lim, lat_lim, land_color);
draw_outlines(ax_a, coast_S, counties_cb, lon_lim, lat_lim);
h_a = gobjects(0);
for m = 1:5
    [~, h] = contour(ax_a, LON_TREND, LAT_TREND, clim_m(:,:,m)'*100, ...
        [contour_threshold contour_threshold]*100, 'LineWidth', 2.0, 'LineColor', month_colors{m});
    h.DisplayName = summer_month_names{m};
    h_a(end+1) = h; %#ok<SAGROW>
end
h_a = add_mask_line(ax_a, h_a, use_coast_mask && show_mask_line, LON_TREND, LAT_TREND, ...
    dist_km, is_land, coast_mask_km, coast_mask_side);
finish_map(ax_a, lon_lim, lat_lim, 'a');
legend(ax_a, h_a, 'Location', 'southwest', 'FontSize', 9);

% ---------- (b) decadal contours ----------
ax_b = nexttile(tl, 2);
draw_land(ax_b, coast_S, lon_lim, lat_lim, land_color);
draw_outlines(ax_b, coast_S, counties_cb, lon_lim, lat_lim);
h_b = gobjects(0);
for d = 1:3
    [~, h] = contour(ax_b, LON_TREND, LAT_TREND, dec_fields{d}'*100, ...
        [contour_threshold contour_threshold]*100, 'LineWidth', 2.0, 'LineColor', decade_colors{d});
    h.DisplayName = decade_labels{d};
    h_b(end+1) = h; %#ok<SAGROW>
end
h_b = add_mask_line(ax_b, h_b, use_coast_mask && show_mask_line, LON_TREND, LAT_TREND, ...
    dist_km, is_land, coast_mask_km, coast_mask_side);
finish_map(ax_b, lon_lim, lat_lim, 'b');
legend(ax_b, h_b, 'Location', 'southwest', 'FontSize', 9);
text(ax_b, 0.97, 0.97, decadal_month, 'Units', 'normalized', 'FontSize', 11, ...
    'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'BackgroundColor', [1 1 1 0.8], 'Margin', 2);

if save_png
    exportgraphics(fig, out_png, 'Resolution', 300);
    fprintf('Saved %s\n', out_png);
end
fprintf('Done.\n');


%% =========================================================================
%% HELPER FUNCTIONS
%% =========================================================================

function Z = month_field(Y, yidx, month_name, summer_month_names)
    % Mean over the chosen years for one month, or over May-Sep.
    if strcmpi(month_name, 'May-Sep')
        Z = mean(mean(Y(:,:,:,yidx), 4, 'omitnan'), 3, 'omitnan');
    else
        m = find(strcmpi(summer_month_names, month_name));
        if isempty(m), error('Unknown month "%s".', month_name); end
        Z = mean(Y(:,:,m,yidx), 4, 'omitnan');
    end
end


function [keep, dist_km, is_land] = build_coast_mask(lon_vec, lat_vec, coast_S, ...
        lat_lim, max_km, side, pacific_max_lon)
    % Distance (km) from every GOES cell to the nearest point on the mainland
    % Pacific coastline (GSHHS L1, so SF Bay shorelines count as coast).
    % Output arrays are [nlon x nlat], same orientation as the cloud fields.
    [LON, LAT] = ndgrid(lon_vec, lat_vec);

    % Mainland = the coastline feature with the most vertices (North America)
    nv = arrayfun(@(s) numel(s.X), coast_S);
    [~, imain] = max(nv);
    cx = coast_S(imain).X(:);  cy = coast_S(imain).Y(:);
    ok = ~isnan(cx) & ~isnan(cy);
    cx = cx(ok);  cy = cy(ok);

    % Land/ocean: inside the mainland polygon (offshore islands count as ocean)
    lat_b = [min(lat_vec)-0.5, max(lat_vec)+0.5];
    lon_b = [min(lon_vec)-0.5, max(lon_vec)+0.5];
    [lt, ln] = maptrimp(coast_S(imain).Y, coast_S(imain).X, lat_b, lon_b);
    is_land = false(size(LON));
    if ~isempty(lt)
        [ltc, lnc] = polysplit(lt, ln);
        for p = 1:numel(ltc)
            is_land = is_land | inpolygon(LON, LAT, lnc{p}, ltc{p});
        end
    end

    % Pacific coastline points only, thinned to ~1 km spacing
    sel = cx < pacific_max_lon & cy >= lat_lim(1)-1.5 & cy <= lat_lim(2)+1.5;
    pts = unique(round([cx(sel), cy(sel)] * 100) / 100, 'rows');
    if isempty(pts), error('No coastline points found for the distance mask.'); end
    px = pts(:,1)';  py = pts(:,2)';

    % Nearest-point distance, in chunks to limit memory
    n = numel(LON);  d = inf(n, 1);  chunk = 1000;
    for i = 1:chunk:n
        idx = i:min(i+chunk-1, n);
        la = LAT(idx);  la = la(:);     % column, so la - py expands to [chunk x ncoast]
        lo = LON(idx);  lo = lo(:);
        dy = (la - py) * 111.32;
        dx = (lo - px) * 111.32 .* cosd((la + py) / 2);
        d(idx) = sqrt(min(dx.^2 + dy.^2, [], 2));
    end
    dist_km = reshape(d, size(LON));

    switch lower(side)
        case 'land', keep = ~is_land | dist_km <= max_km;
        case 'both', keep = dist_km <= max_km;
        otherwise,   error('coast_mask_side must be ''land'' or ''both''.');
    end
    fprintf('Coastal mask: %d coastline points; %.1f%% of land cells and %.1f%% of all cells kept (<= %g km, side = %s)\n', ...
        size(pts,1), 100*mean(keep(is_land)), 100*mean(keep(:)), max_km, side);
end


function h_list = add_mask_line(ax, h_list, do_it, LON_TREND, LAT_TREND, dist_km, ...
        is_land, max_km, side)
    if ~do_it, return; end
    D = dist_km;
    if strcmpi(side, 'land'), D(~is_land) = NaN; end
    [~, h] = contour(ax, LON_TREND, LAT_TREND, D', [max_km max_km], ...
        'LineStyle', ':', 'LineWidth', 1.2, 'LineColor', [0.35 0.35 0.35]);
    h.DisplayName = sprintf('%g km from coast', max_km);
    h_list(end+1) = h;
end


function draw_land(ax, coast_S, lon_lim, lat_lim, land_color)
    set(ax, 'Color', [0.80 0.90 1.00]);  hold(ax, 'on');
    lat_b = lat_lim + [-0.5 0.5];  lon_b = lon_lim + [-0.5 0.5];
    for k = 1:numel(coast_S)
        [lt, ln] = maptrimp(coast_S(k).Y, coast_S(k).X, lat_b, lon_b);
        if isempty(lt), continue; end
        [ltc, lnc] = polysplit(lt, ln);
        for p = 1:numel(ltc)
            patch(ax, lnc{p}, ltc{p}, land_color, 'EdgeColor', 'none', ...
                'HandleVisibility', 'off');
        end
    end
end


function draw_outlines(ax, coast_S, counties_cb, lon_lim, lat_lim)
    for i = 1:numel(counties_cb)
        if ~strcmp(counties_cb(i).STATEFP, '06'), continue; end
        cx = counties_cb(i).X;  cy = counties_cb(i).Y;
        vp = ~isnan(cx) & ~isnan(cy);
        if any(cx(vp) >= lon_lim(1) & cx(vp) <= lon_lim(2) & ...
               cy(vp) >= lat_lim(1) & cy(vp) <= lat_lim(2))
            plot(ax, cx, cy, 'Color', [0.62 0.62 0.62], 'LineWidth', 0.4, ...
                'HandleVisibility', 'off');
        end
    end
    for k = 1:numel(coast_S)
        plot(ax, coast_S(k).X, coast_S(k).Y, '-', 'Color', [0.4 0.4 0.4], ...
            'LineWidth', 0.7, 'HandleVisibility', 'off');
    end
end


function finish_map(ax, lon_lim, lat_lim, panel_letter)
    xlim(ax, lon_lim);  ylim(ax, lat_lim);
    daspect(ax, [1, cosd(mean(lat_lim)), 1]);
    box(ax, 'on');  set(ax, 'FontSize', 9, 'Layer', 'top');
    xlabel(ax, 'Longitude', 'FontSize', 10);
    ylabel(ax, 'Latitude',  'FontSize', 10);
    text(ax, -0.10, 1.03, panel_letter, 'Units', 'normalized', ...
        'FontSize', 14, 'FontWeight', 'bold');
end