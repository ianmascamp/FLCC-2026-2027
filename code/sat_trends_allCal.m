%% STANDALONE: 30-year GOES daytime cloud cover trend maps, California
%% Six panels: Summer (May-Sep mean), May, Jun, Jul, Aug, Sep.
%%   Color          = linear (OLS) trend, cloud fraction per decade, where p < p_color
%%   White          = |trend| < 0.025 per decade, or not significant
%%   Black contours = p < p_contour (drawn whatever the size of the trend)
%%
%% Input: california_yearly_composites_daytime.mat, containing
%%   yearly_monthly_composite  [nlon x nlat x 5 months (May-Sep) x nyears]
%%   lon_subset_trend, lat_subset_trend
%%
%% Needs the Mapping Toolbox (shaperead). No Statistics Toolbox needed.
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

year_start = 1996;
year_end   = 2025;

p_color    = 0.05;      % color only where p is below this
p_contour  = 0.01;      % black contour level
min_years  = 24;        % fewest valid years needed to fit a trend
min_months = 3;         % fewest valid months needed for a summer mean

lon_lim = [-125, -114];
lat_lim = [32, 42];

out_png   = fullfile(out_dir, 'california_cloud_trend_maps_daytime.png');
out_stats = fullfile(out_dir, 'california_cloud_trend_maps_daytime.mat');

%% ========== FIXED SETTINGS ==========
years        = year_start:year_end;
panel_titles = {'Summer', 'May', 'June', 'July', 'August', 'September'};

% Discrete colors, 0.025 per decade per step, from -0.1 (dark red) to 0.1 (blue)
trend_cmap = [ 94  14  32; 163  42  49; 199 103  83; 255 255 255; ...
              255 255 255; 157 196 219;  88 145 191;  53 101 167] / 255;
trend_lim   = 0.1;
trend_ticks = -0.1:0.025:0.1;

%% ========== LOAD GOES CACHE ==========
fprintf('Loading %s...\n', cache_file);
load(cache_file, 'yearly_monthly_composite', 'lon_subset_trend', 'lat_subset_trend');
Y   = double(yearly_monthly_composite);
clear yearly_monthly_composite
lon = double(lon_subset_trend(:));
lat = double(lat_subset_trend(:));

if size(Y,1) ~= numel(lon) || size(Y,2) ~= numel(lat) || size(Y,3) ~= 5 || size(Y,4) ~= numel(years)
    error('Expected [%d x %d x 5 x %d] (lon x lat x month x year) but the cache is [%s].', ...
        numel(lon), numel(lat), numel(years), num2str(size(Y)));
end
if max(Y(:)) > 1.5
    fprintf('Values look like percent; converting to fraction.\n');
    Y = Y / 100;
end
fprintf('GOES grid: %d x %d, lon %.2f to %.2f, lat %.2f to %.2f\n', ...
    numel(lon), numel(lat), min(lon), max(lon), min(lat), max(lat));
if max(abs(diff(lon) - mean(diff(lon)))) > 0.1*abs(mean(diff(lon))) || ...
   max(abs(diff(lat) - mean(diff(lat)))) > 0.1*abs(mean(diff(lat)))
    warning('Grid spacing is uneven; the colored cells may be slightly misplaced.');
end

%% ========== TRENDS ==========
nlon = numel(lon);  nlat = numel(lat);  nyr = numel(years);
trend_dec = nan(nlon, nlat, 6);      % fraction per decade
pval      = nan(nlon, nlat, 6);

for k = 1:6
    if k == 1                        % May-Sep mean for each year
        ok = ~isnan(Y);
        Y0 = Y;  Y0(~ok) = 0;
        nm = sum(ok, 3);
        F  = sum(Y0, 3) ./ nm;
        F(nm < min_months) = NaN;
        fprintf('Summer: %.2f%% of cell-years have 1-4 valid months\n', ...
            100 * sum(nm(:) > 0 & nm(:) < 5) / numel(nm));
        clear ok Y0 nm
    else
        F = Y(:,:,k-1,:);
    end
    F = reshape(F, nlon*nlat, nyr);
    [b, p] = ols_trend(F, years, min_years);
    trend_dec(:,:,k) = reshape(b*10, nlon, nlat);
    pval(:,:,k)      = reshape(p,    nlon, nlat);

    good = ~isnan(p);
    fprintf('%-10s p<%.2g: %5.1f%% of cells (up %.1f%%, down %.1f%%) | p<%.2g: %.1f%% | trend range %.3f to %.3f\n', ...
        panel_titles{k}, p_color, 100*mean(p(good) < p_color), ...
        100*mean(p(good) < p_color & b(good) > 0), 100*mean(p(good) < p_color & b(good) < 0), ...
        p_contour, 100*mean(p(good) < p_contour), min(b(good))*10, max(b(good))*10);
end
save(out_stats, 'trend_dec', 'pval', 'lon', 'lat', 'years', 'panel_titles');

%% ========== COUNTY LINES ==========
fprintf('Loading county shapefile...\n');
counties = shaperead(county_shapefile);
counties = counties(strcmp({counties.STATEFP}, '06'));
cx = [];  cy = [];
for i = 1:numel(counties)
    cx = [cx, counties(i).X(:)', NaN]; %#ok<AGROW>
    cy = [cy, counties(i).Y(:)', NaN]; %#ok<AGROW>
end

%% ========== FIGURE ==========
[LON, LAT] = meshgrid(lon, lat);
fig = figure('Position', [50, 50, 1430, 900], 'Color', 'w');

ax0 = axes('Position', [0, 0.92, 1, 0.07], 'Visible', 'off');
text(0.5, 0.5, ...
    sprintf('%d-Year Cloud Cover Trends - DAYTIME (6-18 hours, %d-%d, p<%.2g, black contours p<%.2g)', ...
    nyr, year_start, year_end, p_color, p_contour), 'Parent', ax0, 'Units', 'normalized', ...
    'HorizontalAlignment', 'center', 'FontSize', 15, 'FontWeight', 'bold');

left = [0.075, 0.385, 0.695];  bottom = [0.555, 0.085];
w = 0.19;  h = 0.33;

for k = 1:6
    col = mod(k-1, 3) + 1;  row = ceil(k/3);
    ax = axes('Position', [left(col), bottom(row), w, h]);
    hold(ax, 'on');

    T = trend_dec(:,:,k);  P = pval(:,:,k);
    T(isnan(T) | isnan(P) | P >= p_color) = 0;      % 0 falls in a white bin
    imagesc(ax, lon, lat, T');
    set(ax, 'YDir', 'normal');
    colormap(ax, trend_cmap);
    caxis(ax, [-trend_lim, trend_lim]);

    plot(ax, cx, cy, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.4);

    P(isnan(P)) = 1;
    if any(P(:) < p_contour)
        contour(ax, LON, LAT, P', [p_contour p_contour], 'LineColor', 'k', 'LineWidth', 0.8);
    end

    xlim(ax, lon_lim);  ylim(ax, lat_lim);
    set(ax, 'XTick', -125:5:-115, 'YTick', 32:2:42, 'FontSize', 11, ...
        'Box', 'on', 'Layer', 'top');
    xlabel(ax, 'Longitude', 'FontSize', 12);
    ylabel(ax, 'Latitude',  'FontSize', 12);
    title(ax, panel_titles{k}, 'FontSize', 13, 'FontWeight', 'bold');
    if k == 1 || k == 4
        text(-124.9, 33, 'Pacific Ocean', 'Parent', ax, 'FontSize', 10, ...
            'FontWeight', 'bold', 'Color', [0.35 0.35 0.35]);
    end

    cb = colorbar(ax);
    set(cb, 'YTick', trend_ticks);
    ylabel(cb, 'Trend (fraction/decade)', 'FontSize', 10);
    set(ax, 'Position', [left(col), bottom(row), w, h]);
    set(cb, 'Position', [left(col)+w+0.008, bottom(row), 0.016, h]);
end

print(fig, out_png, '-dpng', '-r300');
fprintf('Saved %s and %s\n', out_png, out_stats);


%% =========================================================================
%% HELPER FUNCTIONS
%% =========================================================================

function [b, p] = ols_trend(F, years, min_years)
    % Least-squares slope per year and two-sided p-value for each row of F
    % [ncell x nyears], skipping NaN years. Same p-value as corr(years, F).
    X  = repmat(years(:)' - mean(years), size(F,1), 1);
    ok = ~isnan(F);
    n  = sum(ok, 2);
    X(~ok) = 0;  F(~ok) = 0;
    xm = sum(X, 2) ./ n;
    ym = sum(F, 2) ./ n;
    dx = (X - repmat(xm, 1, size(F,2))) .* ok;
    dy = (F - repmat(ym, 1, size(F,2))) .* ok;
    sxx = sum(dx.^2, 2);  syy = sum(dy.^2, 2);  sxy = sum(dx.*dy, 2);
    b  = sxy ./ sxx;
    r2 = min(sxy.^2 ./ (sxx .* syy), 1);
    df = n - 2;
    p  = nan(size(b));
    use = n >= min_years & syy > 1e-12;
    p(use) = betainc(1 - r2(use), df(use)/2, 0.5);   % two-sided t-test
    b(n < min_years) = NaN;
end