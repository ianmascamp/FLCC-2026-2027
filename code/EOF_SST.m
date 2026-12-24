%% ========================================================================
%  SST-Cloudiness CCA Analysis  — Streamlined
%  ========================================================================
%
%  OUTPUT FIGURES (always exactly 3):
%    1. CCA Mode 1 standardized time series  (CC1-SST, CC1-Cloud, PDO)
%    2. Correlation map: CC1-SST vs Summer SST  (red = positive, blue = negative)
%    3. Airport bar chart: correlations with CC1-Cloud
%
%  TOGGLES  (only things you need to change):
%    config.year_end            — 2012  or  2024
%    config.use_california_only — true (10 CA airports)  or  false (all airports)
%    config.height_class        — 1000  or  2000  (m)
%
%% ========================================================================

clear; close all; clc;

%% ── CONFIGURATION ────────────────────────────────────────────────────────

% *** MAIN TOGGLES ***
config.year_end            = 2024;    % 2012 or 2024
config.use_california_only = false;   % true = CA only, false = all airports
config.height_class        = 1000;    % 1000 or 2000 (metres)

% Fixed settings
config.year_start    = 1950;
config.summer_months = 5:9;          % May–September
config.nan_threshold = 0.2;
config.n_sst_pcs     = 4;            % SST PCs fed into CCA
config.n_cca_modes   = 2;
config.invert_cc  = [true, true];   % flip sign per mode: [CC1, CC2]  — set true/false independently
config.n_cloud_pcs_max = 3;          % cloud PCA truncation (cumvar ≥ 80%, capped here)

config.ca_airports = {'KACV','KOAK','KSFO','KMRY','KVBG','KNTD', ...
                      'KLAX','KLGB','KSAN','KNZY'};

%% ── FILE PATHS ───────────────────────────────────────────────────────────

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

paths.sst_mean   = fullfile(ext_dir, 'icoads', 'sst.mean.nc');
paths.sst_clim   = fullfile(ext_dir, 'icoads', 'sst.ltm.nc');
paths.rachel_sst = fullfile(data_dir, 'rachelSST.nc');
paths.pdo        = fullfile(data_dir, 'pdoSummerMeans.mat');

% Cloud file selected automatically from height_class toggle
switch config.height_class
    case 1000
        paths.cloud_file = fullfile(data_dir, 'finalclc1000.mat');
        cloud_var_name   = 'T_out_filled_1000';   % fallback: T_out_1000
    case 2000
        paths.cloud_file = fullfile(data_dir, 'finalclc2000.mat');
        cloud_var_name   = 'T_out_filled_2000';   % fallback: T_out_2000
    otherwise
        error('config.height_class must be 1000 or 2000 (got %d)', config.height_class);
end

%% ── PRINT CONFIG ─────────────────────────────────────────────────────────

fprintf('=== CONFIGURATION ===\n');
fprintf('  Period       : %d-%d\n', config.year_start, config.year_end);
fprintf('  Height class : %d m\n',  config.height_class);
if config.use_california_only
    fprintf('  Airports     : California only (%d)\n', numel(config.ca_airports));
else
    fprintf('  Airports     : All\n');
end
fprintf('=====================\n\n');

%% ========================================================================
%  1. LOAD & PROCESS SST (NOAA grid → Rachel mask)
%% ========================================================================

fprintf('Loading SST data ...\n');

lon  = ncread(paths.sst_mean, 'lon');
lat  = ncread(paths.sst_mean, 'lat');
time = ncread(paths.sst_mean, 'time');
nx   = numel(lon);  ny = numel(lat);

% Convert time axis
time_units  = ncreadatt(paths.sst_mean, 'time', 'units');
base_date   = datetime(regexprep(time_units,'days since ',''), ...
                       'InputFormat','yyyy-MM-dd HH:mm:ss.SSSSSS');
time_dt     = base_date + days(time);

time_mask   = time_dt >= datetime(config.year_start,1,1) & ...
              time_dt <= datetime(config.year_end,12,31);
time_dt     = time_dt(time_mask);
nt          = sum(time_mask);

sst      = ncread(paths.sst_mean, 'sst', [1,1,find(time_mask,1,'first')], [nx,ny,nt]);
sst_clim = ncread(paths.sst_clim, 'sst', [1,1,1], [nx,ny,12]);
sst(sst < -1e10)      = NaN;
sst_clim(sst_clim < -1e10) = NaN;

% --- Sanity check on missing values ---
fprintf('  SST range : %.2f to %.2f\n', min(sst(:)), max(sst(:)));
fprintf('  Clim range: %.2f to %.2f\n', min(sst_clim(:)), max(sst_clim(:)));
fprintf('  SST NaN fraction: %.1f%%\n', 100*mean(isnan(sst(:))));
try
    fprintf('  missing_value attr: %g\n', ncreadatt(paths.sst_mean,'sst','missing_value'));
catch
    fprintf('  no missing_value attribute\n');
end

% Monthly anomalies
fprintf('Calculating SST anomalies ...\n');
mo       = month(time_dt);
sst_anom = NaN(nx, ny, nt);
for t = 1:nt
    sst_anom(:,:,t) = sst(:,:,t) - sst_clim(:,:,mo(t));
end

% Summer annual means
summer_mask     = ismember(mo, config.summer_months);
sst_anom_summer = sst_anom(:,:,summer_mask);
yr_summer       = year(time_dt(summer_mask));
unique_years    = unique(yr_summer);
nyears          = numel(unique_years);

sst_summer = NaN(nx, ny, nyears);
for i = 1:nyears
    sst_summer(:,:,i) = mean(sst_anom_summer(:,:,yr_summer==unique_years(i)), 3, 'omitnan');
end

%% ── Apply Rachel SST mask ────────────────────────────────────────────────

fprintf('Applying Rachel SST mask ...\n');

rachel_lon  = ncread(paths.rachel_sst, 'lon');
rachel_lat  = ncread(paths.rachel_sst, 'lat');
rachel_sst0 = ncread(paths.rachel_sst, 'SST_anom');
rachel_mask = ~isnan(rachel_sst0(:,:,1));

[~, lon_idx_m] = ismembertol(rachel_lon, lon, 1e-3);
[~, lat_idx_m] = ismembertol(rachel_lat, lat, 1e-3);
valid_lon_m    = lon_idx_m > 0;
valid_lat_m    = lat_idx_m > 0;
lon_idx_m      = lon_idx_m(valid_lon_m);
lat_idx_m      = lat_idx_m(valid_lat_m);
rachel_mask    = rachel_mask(valid_lon_m, valid_lat_m);

mask_full = false(nx, ny);
for i = 1:numel(lon_idx_m)
    for j = 1:numel(lat_idx_m)
        if rachel_mask(i,j)
            mask_full(lon_idx_m(i), lat_idx_m(j)) = true;
        end
    end
end

valid_gc  = find(mask_full);
num_valid = numel(valid_gc);

sst_masked = NaN(nyears, num_valid);
for k = 1:num_valid
    [ix,iy]         = ind2sub([nx ny], valid_gc(k));
    sst_masked(:,k) = squeeze(sst_summer(ix,iy,:));
end

% NaN fill
nan_frac  = sum(isnan(sst_masked),1) / nyears;
valid_idx = nan_frac <= config.nan_threshold;
data_filled = sst_masked;
for k = find(valid_idx)
    col = data_filled(:,k);
    nans = isnan(col);
    if any(nans), col(nans) = mean(col(~nans),'omitnan'); end
    data_filled(:,k) = col;
end
X_sst = data_filled(:, valid_idx);
fprintf('  Valid SST gridcells: %d\n', sum(valid_idx));

%% ========================================================================
%  2. SST PCA
%% ========================================================================

fprintf('Running SST PCA ...\n');

[coeff_sst, score_sst, ~, ~, explained_sst] = pca(X_sst);

% PDO sign convention: flip EOF1 so positive = warm PDO-like
coeff_sst(:,1) = -coeff_sst(:,1);
score_sst(:,1) = -score_sst(:,1);

%% ========================================================================
%  3. LOAD PDO
%% ========================================================================

load(paths.pdo);   % loads pdoSummerMeans
pdo_years = (config.year_start : config.year_end)';

%% ========================================================================
%  4. LOAD CLOUD DATA
%% ========================================================================

fprintf('Loading cloud data ...\n');

if ~exist(paths.cloud_file,'file')
    error('Cloud file not found: %s', paths.cloud_file);
end
load(paths.cloud_file);   % expects: desired_order, year_range, T_out_filled_2000 or T_out_2000

% Use variable name determined by height_class toggle
fallback_name = strrep(cloud_var_name, 'filled_', '');   % e.g. T_out_1000
if exist(cloud_var_name, 'var')
    cloud_table_full = eval(cloud_var_name);
elseif exist(fallback_name, 'var')
    cloud_table_full = eval(fallback_name);
    fprintf('  Warning: filled variable not found, using %s\n', fallback_name);
else
    error('Cannot find %s or %s in cloud file.', cloud_var_name, fallback_name);
end

% Select airports
if config.use_california_only
    airport_labels = config.ca_airports;
    [~, ap_idx]    = ismember(airport_labels, desired_order);
    ap_idx         = ap_idx(ap_idx > 0);
    airport_labels = airport_labels(ap_idx > 0);   % keep only found
else
    airport_labels = desired_order;
    ap_idx         = 1:numel(desired_order);
end

cloud_table = cloud_table_full(:, ap_idx);
fprintf('  Using %d airports\n', numel(ap_idx));

%% ========================================================================
%  5. CCA
%% ========================================================================

fprintf('Running CCA (%d–%d) ...\n', config.year_start, config.year_end);

% Align SST PCs and cloud data to common years within the chosen period
[common_yrs, ia_sst, ia_clc] = intersect(unique_years, year_range);

X_pcs    = score_sst(ia_sst, 1:config.n_sst_pcs);
Y_cloud  = table2array(cloud_table(ia_clc, :));

nan_rows = any(isnan(X_pcs),2) | any(isnan(Y_cloud),2);
X_clean  = X_pcs(~nan_rows, :);
Y_clean  = Y_cloud(~nan_rows, :);
yrs_clean = common_yrs(~nan_rows);

fprintf('  Sample size: %d years, %d airports, %d SST PCs\n', ...
        numel(yrs_clean), size(Y_clean,2), config.n_sst_pcs);

% Reduce cloud side with PCA (cumvar ≥ 80%, capped at n_cloud_pcs_max)
[coeffY, scoreY, ~, ~, explainedY] = pca(Y_clean);
cumvarY  = cumsum(explainedY);
nY       = min(find(cumvarY >= 80, 1), config.n_cloud_pcs_max);
Y_cca    = scoreY(:, 1:nY);
fprintf('  Cloud PCs used: %d (%.1f%% variance)\n', nY, cumvarY(nY));

% Standardise
Xc = zscore(X_clean);
Yc = zscore(Y_cca);

% CCA
[A, B, r_cca, U, V] = canoncorr(Xc, Yc);

fprintf('  Canonical correlations: ');
fprintf('%.3f ', r_cca(1:min(config.n_cca_modes, numel(r_cca))));
fprintf('\n');

% Permutation test
nPerms = 1000;
r_perm = NaN(nPerms, numel(r_cca));
for p = 1:nPerms
    idx = randperm(size(Xc,1));
    [~,~,rp] = canoncorr(Xc(idx,:), Yc);
    r_perm(p, 1:numel(rp)) = rp;
end
fprintf('  Permutation p-values:\n');
for k = 1:min(config.n_cca_modes, numel(r_cca))
    pv = mean(r_perm(:,k) >= r_cca(k));
    fprintf('    Mode %d: r = %.3f, p = %.4f\n', k, r_cca(k), pv);
end

% PDO matched to clean years
pdo_matched = pdoSummerMeans(ismember(pdo_years, yrs_clean));

%% ========================================================================
%  6. BUILD PLOTTING HELPERS
%% ========================================================================

% Coastlines (MATLAB built-in)
load coastlines
coastlon_w = mod(coastlon, 360);
jump_idx   = find(abs(diff(coastlon_w)) > 100);
seg_bounds = [0; jump_idx(:); numel(coastlon_w)];

% Grid for maps
lon_min = min(rachel_lon);   lon_max = max(rachel_lon);
lat_min = min(rachel_lat);   lat_max = max(rachel_lat);
lon_plot_idx = find(lon >= lon_min & lon <= lon_max);
lat_plot_idx = find(lat >= lat_min & lat <= lat_max);
[LonGrid, LatGrid] = meshgrid(lon, lat);

% RdBu colormap (10-class, no white)
RdBu10 = [0.403 0.000 0.122;
           0.698 0.094 0.169;
           0.839 0.376 0.302;
           0.957 0.647 0.510;
           0.992 0.859 0.780;
           0.820 0.898 0.941;
           0.573 0.772 0.871;
           0.263 0.576 0.765;
           0.129 0.400 0.674;
           0.020 0.188 0.380];
cmap_rdbu = interp1(linspace(0,1,10), RdBu10, linspace(0,1,10));

% Helper: draw coastlines onto current axes
    function draw_coastlines(seg_bounds, coastlon_w, coastlat)
        for si = 1:numel(seg_bounds)-1
            rng = (seg_bounds(si)+1):seg_bounds(si+1);
            plot(coastlon_w(rng), coastlat(rng), 'k', 'LineWidth', 1.5);
        end
    end

% Helper: set map axes limits/aspect
    function set_map_axes(lon, lat, lon_plot_idx, lat_plot_idx)
        xlim([min(lon(lon_plot_idx)) max(lon(lon_plot_idx))]);
        ylim([min(lat(lat_plot_idx)) max(lat(lat_plot_idx))]);
        set(gca, 'YDir', 'normal');
        daspect([1 cosd(mean(lat(lat_plot_idx))) 1]);
        grid on;
    end

% Title suffix strings (used in all figure titles)
if config.use_california_only
    ap_label = 'CA airports';
else
    ap_label = 'all airports';
end
period_label = sprintf('%d-%d', config.year_start, config.year_end);
height_label = sprintf('%dm', config.height_class);

%% ========================================================================
%  FIGURE 1 — CCA Mode 1 Time Series
%% ========================================================================

col_sst   = [0.10 0.43 0.76];
col_cloud = [0.55 0.55 0.55];

for mode = 1   % CC1 only

    U_n = (U(:,mode) - mean(U(:,mode))) / std(U(:,mode));
    V_n = (V(:,mode) - mean(V(:,mode))) / std(V(:,mode));

    if config.invert_cc(mode)
        U_n = -U_n;
        V_n = -V_n;
    end

    figure('Name', sprintf('Fig %d: CCA Mode %d Time Series', 1, mode), ...
           'Position', [50 50+mode*420 1300 400]);

    yyaxis left
    hold on
    h1 = plot(yrs_clean, U_n, '-',  'Color', col_sst,   'LineWidth', 1.5);
         plot(yrs_clean, U_n, 'o',  'Color', col_sst,   'MarkerFaceColor', col_sst, 'HandleVisibility','off');
    h2 = plot(yrs_clean, V_n, '-',  'Color', col_cloud, 'LineWidth', 1.5);
         plot(yrs_clean, V_n, 'o',  'Color', col_cloud, 'MarkerFaceColor', col_cloud, 'HandleVisibility','off');
    yline(0, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    ylabel(sprintf('CC%d (std)', mode));
    ylim([-3 3]);
    hold off

           yyaxis right
    if mode == 1
        h3 = plot(yrs_clean, -pdo_matched, '-k', 'LineWidth', 1.5);   % PDO drawn inverted
        ylim([-3 3]);
        yt = -3:1:3;
        yticks(yt);
        yticklabels(string(-yt));    % tick labels still show true PDO values
    else
        h3 = plot(yrs_clean, pdo_matched, '-k', 'LineWidth', 1.5);
        ylim([-3 3]);
    end
    ylabel('PDO');

    % Print diagnostics
    fprintf('\n=== CCA Mode %d ===\n', mode);
    [rc, pc] = corr(U_n, V_n);
    fprintf('  CC%d SST vs CC%d Cloud: r = %.3f, p = %.4f\n', mode, mode, rc, pc);
    [rp, pp] = corr(U_n, pdo_matched);
    fprintf('  PDO vs CC%d SST:        r = %.3f, p = %.4f\n', mode, rp, pp);
    [rq, pq] = corr(V_n, pdo_matched);
    fprintf('  PDO vs CC%d Cloud:      r = %.3f, p = %.4f\n', mode, rq, pq);
end

%% ========================================================================
%  FIGURE 2 — CCA Correlation Map (CC1 vs Summer SST)
%% ========================================================================

% Build index into data_filled for the clean years
sst_yr_mask = ismember(unique_years, yrs_clean);

for mode = 1   % CC1 only

    U_n = (U(:,mode) - mean(U(:,mode))) / std(U(:,mode));
    if config.invert_cc(mode), U_n = -U_n; end

    corr_map = NaN(nx, ny);
    pval_map = NaN(nx, ny);

    for k = 1:numel(valid_gc)
        [ix,iy] = ind2sub([nx ny], valid_gc(k));
        ts = data_filled(sst_yr_mask, k);
        if sum(~isnan(ts)) > 10
            [rv, pv] = corr(U_n, ts, 'Rows','complete');
            corr_map(ix,iy) = rv;
            pval_map(ix,iy) = pv;
        end
    end

    figure('Name', sprintf('Fig %d: CC%d-SST Correlation Map', 2, mode), ...
           'Position', [600 50+mode*420 1200 560]);
    hold on;

    pcolor(LonGrid, LatGrid, corr_map');
    shading flat;
    colormap(flipud(cmap_rdbu));   % red = positive, blue = negative
    caxis([-1 1]);
    cb = colorbar;
    cb.Ticks      = linspace(-1,1,11);
    cb.TickLabels = {'-1.0','-0.8','-0.6','-0.4','-0.2','0.0','0.2','0.4','0.6','0.8','1.0'};
    ylabel(cb, 'Correlation (r)');

    contour(LonGrid, LatGrid, corr_map', [-0.75 0.75], 'k', 'LineWidth', 2.5);
    contour(LonGrid, LatGrid, corr_map', [-0.50 0.50], 'k', 'LineWidth', 1.0);

    % Stippling (p < 0.05)
    dlon_ = abs(lon(2)-lon(1));  dlat_ = abs(lat(2)-lat(1));
    [si, sj] = find(pval_map < 0.05);
    scatter(lon(si)+dlon_/2, lat(sj)+dlat_/2, 4, 'k', 'filled', ...
            'MarkerFaceAlpha', 0.4, 'HandleVisibility','off');

    draw_coastlines(seg_bounds, coastlon_w, coastlat);

    h1c = plot(NaN,NaN,'k','LineWidth',2.5);
    h2c = plot(NaN,NaN,'k','LineWidth',1.0);
    h3c = scatter(NaN,NaN,4,'k','filled');
    legend([h1c h2c h3c], {'|r| = 0.75','|r| = 0.50','p < 0.05'}, ...
           'Location','southwest','FontSize',9);

    title(sprintf('CC%d_{SST} vs Summer SST  |  %s, %s, %s', mode, period_label, ap_label, height_label));
    xlabel('Longitude');  ylabel('Latitude');
    set_map_axes(lon, lat, lon_plot_idx, lat_plot_idx);
    hold off;
end

%% ========================================================================
%  FIGURE 3 — Airport Bar Chart
%% ========================================================================

n_ap = numel(ap_idx);

for mode = 1   % CC1 only

    V_n = (V(:,mode) - mean(V(:,mode))) / std(V(:,mode));
    if config.invert_cc(mode), V_n = -V_n; end

    r_ap = NaN(n_ap, 1);
    p_ap = NaN(n_ap, 1);

    for i = 1:n_ap
        ts  = Y_clean(:, i);
        ok  = ~isnan(ts) & ~isnan(V_n);
        if sum(ok) > 10
            [R, P]  = corr(ts(ok), V_n(ok));
            r_ap(i) = R;
            p_ap(i) = P;
        end
    end

    % Color by significance
    bcolor = zeros(n_ap, 3);
    for i = 1:n_ap
        if isnan(p_ap(i)),       bcolor(i,:) = [0.80 0.80 0.80];   % insufficient data
        elseif p_ap(i) < 0.01,  bcolor(i,:) = [1.00 0.00 0.00];   % red
        elseif p_ap(i) < 0.05,  bcolor(i,:) = [1.00 0.50 0.00];   % orange
        elseif p_ap(i) < 0.10,  bcolor(i,:) = [1.00 1.00 0.00];   % yellow
        else,                    bcolor(i,:) = [0.60 0.60 0.60];   % grey
        end
    end

    figure('Name', sprintf('Fig %d: CC%d Airport Correlations', 3, mode), ...
           'Position', [1250 50+mode*420 500 max(350, n_ap*18)]);
    b = barh(r_ap, 'FaceColor','flat');
    b.CData = bcolor;
    set(gca, 'YTick',1:n_ap, 'YTickLabel',airport_labels, 'YDir','reverse');
    xlabel(sprintf('Correlation with CC%d Cloud', mode));
    ylabel('Airport');
    xlim([-1 1]);
    title(sprintf('Airport Correlations — CC%d Cloud  |  %s, %s, %s', ...
          mode, period_label, ap_label, height_label));
    grid on;

    hold on;
    hL1 = plot(NaN,NaN,'s','MarkerFaceColor',[1 0 0],     'MarkerEdgeColor','none','MarkerSize',10);
    hL2 = plot(NaN,NaN,'s','MarkerFaceColor',[1 0.5 0],   'MarkerEdgeColor','none','MarkerSize',10);
    hL3 = plot(NaN,NaN,'s','MarkerFaceColor',[1 1 0],     'MarkerEdgeColor','none','MarkerSize',10);
    hL4 = plot(NaN,NaN,'s','MarkerFaceColor',[0.6 0.6 0.6],'MarkerEdgeColor','none','MarkerSize',10);
    legend([hL1 hL2 hL3 hL4], {'p < 0.01','p < 0.05','p < 0.10','n.s.'}, ...
           'Location','best');
    hold off;
end

%% ========================================================================

fprintf('\n=== DONE ===\n');
fprintf('Period       : %s\n', period_label);
fprintf('Height class : %s\n', height_label);
fprintf('Airports     : %s (%d)\n', ap_label, n_ap);
fprintf('Figures generated: 3\n');

%% ── COMPARE NOAA ICOADS vs RACHEL SST ───────────────────────────────────
fprintf('\n=== NOAA vs Rachel SST comparison ===\n');

% --- Rachel metadata ---
r_lon  = ncread(paths.rachel_sst, 'lon');
r_lat  = ncread(paths.rachel_sst, 'lat');
r_sst  = ncread(paths.rachel_sst, 'SST_anom');
r_time = ncread(paths.rachel_sst, 'time');
r_units = ncreadatt(paths.rachel_sst, 'time', 'units');
fprintf('  Rachel grid : %d lon x %d lat, spacing %.2f x %.2f deg\n', ...
        numel(r_lon), numel(r_lat), abs(diff(r_lon(1:2))), abs(diff(r_lat(1:2))));
fprintf('  Rachel time : %d steps, units "%s"\n', numel(r_time), r_units);
fprintf('  Rachel range: %.2f to %.2f, NaN %.1f%%\n', ...
        min(r_sst(:)), max(r_sst(:)), 100*mean(isnan(r_sst(:))));
try, fprintf('  Rachel title: %s\n', ncreadatt(paths.rachel_sst,'/','title')); end

% --- Rachel time -> years/months ---
tok    = regexp(r_units, 'since\s+(\d{4}-\d{1,2}-\d{1,2})', 'tokens', 'once');
r_base = datetime(tok{1}, 'InputFormat', 'yyyy-M-d');
if contains(r_units, 'days'),       r_dt = r_base + days(r_time);
elseif contains(r_units, 'months'), r_dt = r_base + calmonths(round(r_time));
elseif contains(r_units, 'hours'),  r_dt = r_base + hours(r_time);
else, error('Unrecognized Rachel time units: %s', r_units);
end
fprintf('  Rachel span : %s to %s\n', datestr(min(r_dt)), datestr(max(r_dt)));

% --- Rachel summer means (May-Sep) ---
r_mo = month(r_dt);  r_yr = year(r_dt);
if numel(unique(r_mo)) == 1
    warning('Rachel file looks annual, not monthly; using as-is.');
    r_summer = r_sst;  r_years = r_yr;
else
    sm = ismember(r_mo, config.summer_months);
    r_years  = unique(r_yr(sm));
    r_summer = NaN(numel(r_lon), numel(r_lat), numel(r_years));
    for i = 1:numel(r_years)
        r_summer(:,:,i) = mean(r_sst(:,:,sm & r_yr == r_years(i)), 3, 'omitnan');
    end
end

% --- Match grids and years ---
[okx, ix_n] = ismembertol(r_lon, lon, 1e-3);
[oky, iy_n] = ismembertol(r_lat, lat, 1e-3);
fprintf('  Grid overlap: %d/%d lon, %d/%d lat matched\n', ...
        sum(okx), numel(r_lon), sum(oky), numel(r_lat));
[yrs_c, iy_N, iy_R] = intersect(unique_years, r_years);
fprintf('  Common years: %d-%d (%d)\n', min(yrs_c), max(yrs_c), numel(yrs_c));

% --- Per-gridcell comparison ---
rx = find(okx);  ry = find(oky);
r_map = NaN(numel(rx), numel(ry));  bias_map = r_map;
allN = [];  allR = [];
for a = 1:numel(rx)
    for b = 1:numel(ry)
        tsN = squeeze(sst_summer(ix_n(rx(a)), iy_n(ry(b)), iy_N));
        tsR = squeeze(r_summer(rx(a), ry(b), iy_R));
        ok  = ~isnan(tsN) & ~isnan(tsR);
        if sum(ok) > 10
            r_map(a,b)    = corr(tsN(ok), tsR(ok));
            bias_map(a,b) = mean(tsN(ok) - tsR(ok));
            allN = [allN; tsN(ok)];  allR = [allR; tsR(ok)];
        end
    end
end

fprintf('  Cells compared       : %d\n', sum(~isnan(r_map(:))));
fprintf('  Per-cell r  median   : %.3f  (min %.3f)\n', median(r_map(:),'omitnan'), min(r_map(:)));
fprintf('  Pooled r             : %.3f\n', corr(allN, allR));
fprintf('  Mean bias (NOAA-Rach): %.3f degC\n', mean(bias_map(:),'omitnan'));
fprintf('  RMS difference       : %.3f degC\n', sqrt(mean((allN-allR).^2)));