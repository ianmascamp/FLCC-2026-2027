%% STANDALONE: Annual May inversion-base height metrics (nighttime, MIRAMAR/SoCal)
%% For each May of 1996-2025, computes from the nighttime (12 UTC / ~04:00 PST)
%% MIRAMAR soundings:
%%   - mean ZBASE_masl
%%   - median ZBASE_masl
%%   - fraction of soundings with ZBASE_masl > 800 m
%% Uses the same read/clean conventions as the ZBASE-vs-cloud script:
%% 140 m sentinel -> NaN, 4000 m QC cap, nighttime = Hour==12.
%% Outputs: output/socal_may_inversion_metrics.mat (read by socal_inversion_corr.m)
%%          output/FigS15_zbase_distributions.png (Figure S15)
clear; clc;

%% ── Repository paths (relative; works on any computer) ──────────────────
% Scripts live in code/; data in data/; downloaded third-party files in
% external/; everything this script writes goes to output/.
this_dir  = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end   % e.g. when running a section
repo_root = fileparts(this_dir);
data_dir  = fullfile(repo_root, 'data');
out_dir   = fullfile(repo_root, 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% ========== CONFIGURATION ==========
inv_filepath = fullfile(data_dir, 'miramar_inversion.csv');   % was merged_MIRAMAR_hybrid.csv
out_file     = fullfile(out_dir, 'socal_may_inversion_metrics.mat');
year_start = 1996;
year_end   = 2025;
years      = year_start:year_end;
n_years    = numel(years);
high_base_threshold_m = 800;

%% ========== STEP 1: READ + CLEAN NIGHTTIME INVERSION DATA ==========
fprintf('=== Reading Nighttime Inversion Data (MIRAMAR) ===\n');
T = readtable(inv_filepath);
T.Date = T.timeUTC;
T.timeUTC = [];
if ~isdatetime(T.Date)
    T.Date = datetime(T.Date, 'InputFormat', 'MM/dd/yy HH:mm:ss', 'PivotYear', 1950);
end
T.Year  = year(T.Date);
T.Month = month(T.Date);
T.Hour  = hour(T.Date);
% Nighttime soundings only (12 UTC / ~04:00 PST)
T = T(T.Hour == 12, :);
fprintf('Rows after nighttime (12 UTC) filter: %d\n', height(T));
% May only
T = T(T.Month == 5, :);
fprintf('Rows after May filter: %d\n', height(T));
% Year range (matches satellite CLC record)
n_before_year = height(T);
T = T(T.Year >= year_start & T.Year <= year_end, :);
fprintf('Applied year filter (%d-%d): %d -> %d rows\n', year_start, year_end, n_before_year, height(T));
% Sentinel cleanup: values under 140 -> NaN
n_low = sum(T.ZBASE_masl < 140);
T.ZBASE_masl(T.ZBASE_masl < 140) = NaN;
fprintf('Replaced %d values below 140 m with NaN\n', n_low);
% Cap at 4000 m (let NaNs through)
valid = (T.ZBASE_masl <= 4000) | isnan(T.ZBASE_masl);
T = T(valid, :);
fprintf('Rows after 4000 m cap: %d\n', height(T));

%% ========== STEP 2: ANNUAL MAY METRICS ==========
may_mean_zbase   = nan(1, n_years);
may_median_zbase = nan(1, n_years);
may_frac_high    = nan(1, n_years);   % percent, 0-100
may_n_soundings  = zeros(1, n_years); % total May nighttime soundings that year
may_n_valid      = zeros(1, n_years); % of those, non-NaN ZBASE (i.e. usable)
fprintf('\n=== Annual May inversion-base metrics (nighttime, MIRAMAR) ===\n');
fprintf('%-6s %10s %10s %12s %12s %12s\n', 'Year', 'N_snds', 'N_valid', 'Mean (m)', 'Median (m)', 'Frac>800m (%)');
for i = 1:n_years
    yr = years(i);
    rows = T(T.Year == yr, :);
    zb = rows.ZBASE_masl;
    may_n_soundings(i) = height(rows);
    valid_zb = zb(~isnan(zb));
    may_n_valid(i) = numel(valid_zb);
    if ~isempty(valid_zb)
        may_mean_zbase(i)   = mean(valid_zb);
        may_median_zbase(i) = median(valid_zb);
        may_frac_high(i)    = 100 * sum(valid_zb > high_base_threshold_m) / numel(valid_zb);
    end
    fprintf('%-6d %10d %10d %12.1f %12.1f %12.1f\n', yr, may_n_soundings(i), may_n_valid(i), ...
        may_mean_zbase(i), may_median_zbase(i), may_frac_high(i));
end
n_missing_years = sum(may_n_valid == 0);
if n_missing_years > 0
    fprintf('\nWARNING: %d year(s) have zero valid May nighttime soundings (NaN in output).\n', n_missing_years);
end

%% ========== SAVE FOR CORRELATION WITH CLOUD-CONTOUR AREA ==========
save(out_file, 'years', 'may_mean_zbase', 'may_median_zbase', ...
    'may_frac_high', 'may_n_soundings', 'may_n_valid', 'high_base_threshold_m');
fprintf('\nSaved %s\n', out_file);

%% ========== FIGURE S15: DECADAL DISTRIBUTIONS OF MAY ZBASE ==========
% Histograms of every valid May 12 UTC sounding in each decade, with the
% decade's median (dashed black) and mean (solid red).
decade_ranges = [1996 2005; 2006 2015; 2016 2025];
decade_labels = {'1996–2005', '2006–2015', '2016–2025'};
decade_colors = {[0.36 0.55 0.83], [0.36 0.69 0.43], [0.84 0.47 0.29]};
bin_edges     = 0:100:4000;     % 100 m bins

fig = figure('Position', [80, 80, 1400, 480], 'Color', 'w');
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'loose', 'Padding', 'compact');
fprintf('\n=== Decadal May ZBASE distributions ===\n');
for d = 1:3
    in_dec = T.Year >= decade_ranges(d,1) & T.Year <= decade_ranges(d,2);
    zb = T.ZBASE_masl(in_dec);
    zb = zb(~isnan(zb));
    fprintf('%s: N = %d, median = %.0f m, mean = %.0f m\n', ...
        decade_labels{d}, numel(zb), median(zb), mean(zb));

    ax = nexttile(tl, d);
    hold(ax, 'on');
    histogram(ax, zb, bin_edges, 'FaceColor', decade_colors{d}, ...
        'EdgeColor', 'w', 'FaceAlpha', 1);
    h_med  = xline(ax, median(zb), '--k', 'LineWidth', 2.5);
    h_mean = xline(ax, mean(zb),   '-',   'Color', [0.90 0.10 0.10], 'LineWidth', 2.5);
    hold(ax, 'off');

    xlim(ax, [-100 4100]);
    xticks(ax, 0:1000:4000);
    xlabel(ax, 'ZBASE (m asl)', 'FontSize', 12);
    ylabel(ax, 'Count', 'FontSize', 12);
    title(ax, decade_labels{d}, 'FontSize', 13);
    legend(ax, [h_med h_mean], {'Median', 'Mean'}, 'Location', 'northeast', 'FontSize', 11);
    grid(ax, 'on');  box(ax, 'on');
    set(ax, 'FontSize', 11);
end
exportgraphics(fig, fullfile(out_dir, 'FigS15_zbase_distributions.png'), 'Resolution', 300);
fprintf('Saved FigS15_zbase_distributions.png\n');
fprintf('Done.\n');