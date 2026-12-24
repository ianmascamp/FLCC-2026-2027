%% STANDALONE: All-California decadal GOES daytime low-cloud contours
%% Six panels: (a) summer (May-Sep mean), (b)-(f) May, Jun, Jul, Aug, Sep.
%% Each panel shows the contour_threshold contour for 1996-2005, 2006-2015
%% and 2016-2025, with the population inside each decade's contour printed
%% in the upper right, over a LandScan population map.
%%
%% Cloud cells farther than coast_mask_km from the Pacific coast are set to
%% NaN before contouring and population counts (the mask is not drawn).
%%
%% Needs the Mapping Toolbox (shaperead, maptrimp, polysplit, readgeoraster).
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
landscan_file    = fullfile(ext_dir, 'landscan-usa-2021-day', 'landscan-usa-2021-conus-day.tif');

contour_threshold = 0.25;       % 25%

% Coastal distance mask (applied, not drawn)
use_coast_mask  = true;
coast_mask_km   = 80;
coast_mask_side = 'land';
pacific_max_lon = -115.5;

% Map
pop_display_block = 8;          % LandScan cells averaged per side for the background (drawing only)
ca_lon_lim = [-124.6, -114.0];  % map extent
ca_lat_lim = [32.3, 42.1];

year_start = 1996;
year_end   = 2025;

out_png  = fullfile(out_dir, 'california_decadal_contours.png');
save_png = true;

%% ========== FIXED SETTINGS ==========
years = year_start:year_end;
summer_month_names = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
panel_months  = {'May-Sep', 'May', 'Jun', 'Jul', 'Aug', 'Sep'};
panel_titles  = {'Summer (May–Sep)', 'May', 'June', 'July', 'August', 'September'};
panel_letters = {'a', 'b', 'c', 'd', 'e', 'f'};
decade_ranges = [1996 2005; 2006 2015; 2016 2025];
decade_labels = {'1996–2005', '2006–2015', '2016–2025'};
decade_colors = {[0.000 0.447 0.698], [0.835 0.369 0.000], [0.000 0.620 0.451]};  % Okabe-Ito
pop_cmap_anchors = [0.98 0.98 0.96; 0.99 0.85 0.60; ...
                    0.98 0.55 0.20; 0.80 0.15 0.05; 0.45 0.02 0.02];
pop_cmap = zeros(256, 3);
for c = 1:3
    pop_cmap(:,c) = interp1(linspace(0,1,5), pop_cmap_anchors(:,c), linspace(0,1,256));
end
land_color = pop_cmap(1,:);     % unpopulated land matches the lowest population color

%% ========== LOAD GOES CACHE ==========
fprintf('Loading %s...\n', cache_file);
load(cache_file, 'yearly_monthly_composite', 'lon_subset_trend', 'lat_subset_trend');
lon_vec = lon_subset_trend(:);
lat_vec = lat_subset_trend(:);
if size(yearly_monthly_composite, 4) ~= numel(years)
    error('Cache has %d years but year_start:year_end gives %d.', ...
        size(yearly_monthly_composite, 4), numel(years));
end
lon_lim = [max(ca_lon_lim(1), min(lon_vec)), min(ca_lon_lim(2), max(lon_vec))];
lat_lim = [max(ca_lat_lim(1), min(lat_vec)), min(ca_lat_lim(2), max(lat_vec))];

%% ========== LOAD SHAPEFILES AND LANDSCAN ==========
fprintf('Loading shapefiles...\n');
counties_cb = shaperead(county_shapefile);
coast_S = shaperead(coast_shapefile, 'BoundingBox', ...
    [ca_lon_lim(1)-2, ca_lat_lim(1)-2; ca_lon_lim(2)+2, ca_lat_lim(2)+2]);
fprintf('Loading LandScan...\n');
[pop_sub, pop_lons, pop_lats] = load_landscan_subset(landscan_file, ca_lon_lim, ca_lat_lim);
[Pd, lon_d, lat_d] = coarsen_pop(pop_sub, pop_lons, pop_lats, pop_display_block);

%% ========== COASTAL MASK ==========
if use_coast_mask
    keep = build_coast_mask(lon_vec, lat_vec, coast_S, lat_lim, coast_mask_km, ...
        coast_mask_side, pacific_max_lon);
else
    keep = true(numel(lon_vec), numel(lat_vec));
end

%% ========== DECADAL FIELDS (6 panels x 3 decades) ==========
fields = cell(6, 3);
for p = 1:6
    for d = 1:3
        yidx = years >= decade_ranges(d,1) & years <= decade_ranges(d,2);
        Z = month_field(yearly_monthly_composite, yidx, panel_months{p}, summer_month_names);
        Z(~keep) = NaN;
        fields{p,d} = Z;
    end
end
fprintf('Population inside each decadal contour (18 fields)...\n');
pop_flat = pop_in_contours(fields(:)', lon_vec, lat_vec, pop_sub, pop_lons, pop_lats, contour_threshold);
pop_vals = reshape(pop_flat, 6, 3);
for p = 1:6
    fprintf('  %-17s %s: %.2f M   %s: %.2f M   %s: %.2f M\n', panel_titles{p}, ...
        decade_labels{1}, pop_vals(p,1), decade_labels{2}, pop_vals(p,2), ...
        decade_labels{3}, pop_vals(p,3));
end

%% ========== FIGURE ==========
[LON_TREND, LAT_TREND] = meshgrid(lon_vec, lat_vec);
fig = figure('Position', [40, 40, 1500, 1150], 'Color', 'w');
tl  = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:6
    ax = nexttile(tl, p);
    draw_base(ax, coast_S, counties_cb, ca_lon_lim, ca_lat_lim, land_color, Pd, lon_d, lat_d, pop_cmap);
    for d = 1:3
        contour(ax, LON_TREND, LAT_TREND, fields{p,d}'*100, [contour_threshold contour_threshold]*100, ...
            'LineWidth', 1.8, 'LineColor', decade_colors{d});
    end
    finish_map(ax, ca_lon_lim, ca_lat_lim);
    title(ax, sprintf('%s   %s', panel_letters{p}, panel_titles{p}), ...
        'FontSize', 12, 'FontWeight', 'bold');
    ax.TitleHorizontalAlignment = 'left';
    key_text(ax, decade_labels, pop_vals(p,:), decade_colors, ...
        sprintf('Population inside %.0f%% contour', contour_threshold*100), 8.5);
    if p == 6
        cb = colorbar(ax);
        cb.Layout.Tile = 'east';      % one colorbar for all six maps
        cb.Ticks = 0:4;  cb.TickLabels = {'0','10','100','1 k','10 k'};
        cb.Label.String = 'Population per cell';  cb.FontSize = 9;
    end
end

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


function [pop_sub, pop_lons, pop_lats] = load_landscan_subset(landscan_file, lon_lim, lat_lim)
    % Reads LandScan and keeps only the map box, in its stored number type to
    % save memory. Rows are flipped so latitude increases down the array.
    [pop_raw, pop_R] = readgeoraster(landscan_file);
    [pr, pc] = size(pop_raw);
    lats = linspace(pop_R.LatitudeLimits(2),  pop_R.LatitudeLimits(1),  pr);
    lons = linspace(pop_R.LongitudeLimits(1), pop_R.LongitudeLimits(2), pc);
    ilat = find(lats >= lat_lim(1) & lats <= lat_lim(2));
    ilon = find(lons >= lon_lim(1) & lons <= lon_lim(2));
    pop_sub = flipud(pop_raw(ilat, ilon));
    clear pop_raw
    pop_lats = flip(lats(ilat));
    pop_lons = lons(ilon);
end


function popM = pop_in_contours(fields, lon_vec, lat_vec, pop_sub, pop_lons, pop_lats, thr)
    % People (millions) in LandScan cells where each cloud field > thr.
    % Same idea as the Figure 4 scripts (cloud field interpolated linearly
    % onto the LandScan grid), done in blocks of rows to limit memory.
    [lon_s, io] = sort(lon_vec(:));
    [lat_s, ia] = sort(lat_vec(:));
    nf = numel(fields);
    F  = cell(1, nf);
    for f = 1:nf
        Z = double(fields{f}(io, ia));
        F{f} = griddedInterpolant({lon_s, lat_s}, Z, 'linear', 'none');
    end
    popM = zeros(1, nf);
    nr   = size(pop_sub, 1);
    blk  = 400;
    for r0 = 1:blk:nr
        rows = r0:min(r0+blk-1, nr);
        Pb = double(pop_sub(rows, :))';           % nlon x nrows
        Pb(Pb < 0 | isnan(Pb)) = 0;
        for f = 1:nf
            cg = F{f}({pop_lons(:), pop_lats(rows)'});   % nlon x nrows
            popM(f) = popM(f) + sum(Pb(cg > thr));       % NaN > thr is false
        end
    end
    popM = popM / 1e6;
end


function [keep, dist_km, is_land] = build_coast_mask(lon_vec, lat_vec, coast_S, ...
        lat_lim, max_km, side, pacific_max_lon)
    % Distance (km) from every GOES cell to the nearest point on the mainland
    % Pacific coastline (GSHHS L1, so SF Bay shorelines count as coast).
    % Output arrays are [nlon x nlat], same orientation as the cloud fields.
    [LON, LAT] = ndgrid(lon_vec, lat_vec);

    nv = arrayfun(@(s) numel(s.X), coast_S);
    [~, imain] = max(nv);
    cx = coast_S(imain).X(:);  cy = coast_S(imain).Y(:);
    ok = ~isnan(cx) & ~isnan(cy);
    cx = cx(ok);  cy = cy(ok);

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

    sel = cx < pacific_max_lon & cy >= lat_lim(1)-1.5 & cy <= lat_lim(2)+1.5;
    pts = unique(round([cx(sel), cy(sel)] * 100) / 100, 'rows');
    if isempty(pts), error('No coastline points found for the distance mask.'); end
    px = pts(:,1)';  py = pts(:,2)';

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


function [Pd, lon_d, lat_d] = coarsen_pop(pop_sub, pop_lons, pop_lats, f)
    % Block mean of LandScan over f x f cells, for drawing only. Units stay
    % "people per LandScan cell", so the colorbar matches the regional maps.
    [nr, nc] = size(pop_sub);
    nrd = floor(nr/f);  ncd = floor(nc/f);
    Pd = zeros(nrd, ncd);
    for i = 1:nrd
        rows  = (i-1)*f + (1:f);
        chunk = double(pop_sub(rows, 1:ncd*f));
        chunk(chunk < 0 | isnan(chunk)) = 0;
        Pd(i,:) = reshape(sum(sum(reshape(chunk, f, f, ncd), 1), 2), 1, ncd) / f^2;
    end
    lon_d = mean(reshape(pop_lons(1:ncd*f), f, ncd), 1);
    lat_d = mean(reshape(pop_lats(1:nrd*f), f, nrd), 1);
end


function draw_base(ax, coast_S, counties_cb, lon_lim, lat_lim, land_color, ...
        Pd, lon_d, lat_d, pop_cmap)
    % Ocean, land fill, population shading, CA county lines and coastline.
    set(ax, 'Color', [0.80 0.90 1.00]);  hold(ax, 'on');
    lat_b = lat_lim + [-0.5 0.5];  lon_b = lon_lim + [-0.5 0.5];
    for k = 1:numel(coast_S)
        [lt, ln] = maptrimp(coast_S(k).Y, coast_S(k).X, lat_b, lon_b);
        if isempty(lt), continue; end
        [ltc, lnc] = polysplit(lt, ln);
        for p = 1:numel(ltc)
            patch(ax, lnc{p}, ltc{p}, land_color, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
    end
    im = imagesc(ax, lon_d, lat_d, log10(Pd + 1));
    set(im, 'AlphaData', double(Pd > 0), 'HandleVisibility', 'off');
    set(ax, 'YDir', 'normal');
    colormap(ax, pop_cmap);  caxis(ax, [0 4]);
    for i = 1:numel(counties_cb)
        if ~strcmp(counties_cb(i).STATEFP, '06'), continue; end
        plot(ax, counties_cb(i).X, counties_cb(i).Y, 'Color', [0.55 0.55 0.55], ...
            'LineWidth', 0.4, 'HandleVisibility', 'off');
    end
    for k = 1:numel(coast_S)
        plot(ax, coast_S(k).X, coast_S(k).Y, '-', 'Color', [0.4 0.4 0.4], ...
            'LineWidth', 0.6, 'HandleVisibility', 'off');
    end
end


function finish_map(ax, lon_lim, lat_lim)
    xlim(ax, lon_lim);  ylim(ax, lat_lim);
    daspect(ax, [1, cosd(mean(lat_lim)), 1]);
    box(ax, 'on');  set(ax, 'FontSize', 9, 'Layer', 'top');
    xlabel(ax, 'Longitude', 'FontSize', 10);
    ylabel(ax, 'Latitude',  'FontSize', 10);
end


function key_text(ax, labels, values, colors, header, fs)
    % Coloured key that doubles as the population readout, upper right.
    lines = cell(1, numel(labels) + 1);
    lines{1} = ['\color{black}' header];
    for i = 1:numel(labels)
        lines{i+1} = sprintf('\\color[rgb]{%.3f %.3f %.3f}\\bf%s: %.2f M', ...
            colors{i}, labels{i}, values(i));
    end
    text(ax, 0.97, 0.97, lines, 'Units', 'normalized', 'FontSize', fs, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'BackgroundColor', [1 1 1 0.85], 'Margin', 3, 'Interpreter', 'tex');
end