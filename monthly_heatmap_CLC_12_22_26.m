%% Analysis for Three Height Classes (New CSV Version)
% Height classes: <400m, 400-1000m, 1000-2000m
% Source: CLC_monthly_all_products

clear; clc;

csv_path  = '/Users/iancampbell/Library/Mobile Documents/com~apple~CloudDocs/CLC/CLC_monthly_all_products_1950_2026_04_043026.csv';

summer_months = 5:9;

airport_codes = {'KACV', 'KOAK', 'KSFO', 'KMRY', ...
                 'KVBG', 'KNTD', 'KLAX', 'KLGB', 'KSAN', 'KNZY'};

n_airports = length(airport_codes);
year_range  = 1950:2025;
nYears      = length(year_range);

% ========== LOAD CSV ==========

fprintf('Loading CSV...\n');
T = readtable(csv_path);
T.airport = upper(strtrim(T.airport));

% ========== TIME PERIOD DEFINITIONS ==========
% MATLAB renames columns starting with a digit: '7PST_400' becomes 'x7PST_400'

time_periods(1).label = '7 AM (PST)';
time_periods(1).cols  = {'x7PST_400', 'x7PST_1000', 'x7PST_2000'};
time_periods(1).airport_col_overrides = struct('airport', {}, 'cols', {});

time_periods(2).label = 'Daytime';
time_periods(2).cols  = {'day_400', 'day_1000', 'day_2000'};
time_periods(2).airport_col_overrides = struct('airport', {}, 'cols', {});

time_periods(3).label = 'Nighttime';
time_periods(3).cols  = {'night_400', 'night_1000', 'night_2000'};
% KMRY nighttime columns are NA — use 19PST instead
time_periods(3).airport_col_overrides = struct( ...
    'airport', 'KMRY', ...
    'cols',    {{'x19PST_400', 'x19PST_1000', 'x19PST_2000'}});

time_periods(4).label = '7 PM (PST)';
time_periods(4).cols  = {'x19PST_400', 'x19PST_1000', 'x19PST_2000'};
time_periods(4).airport_col_overrides = struct('airport', {}, 'cols', {});

n_periods = length(time_periods);

% ========== RUNNING WINDOW SETTINGS ==========

win_len     = 30;
start_years = 1950:(2025 - win_len + 1);
n_windows   = length(start_years);
time_scale  = 30;

% Window labels shared across all plots
window_labels = arrayfun(@(i) sprintf('%d\x2013%d', start_years(i), start_years(i)+win_len-1), ...
    1:n_windows, 'UniformOutput', false);

% ========== DISCRETE BIN DEFINITIONS (shared across all heatmaps) ==========
% No white band — values between bins render as white background (insignificant dots)

neg_edges = [-3.3 -2.9 -2.5 -2.1 -1.7 -1.3];
pos_edges = [ 1.3  1.7  2.1  2.5];
n_neg_bins = length(neg_edges) - 1;   % 5
n_pos_bins = length(pos_edges) - 1;   % 3
n_bins     = n_neg_bins + n_pos_bins; % 8

colormap_discrete = zeros(n_bins, 3);
% Negative bins: red shades (most negative = darkest red)
for i = 1:n_neg_bins
    intensity = 0.2 + 0.8 * ((n_neg_bins - i + 1) / n_neg_bins);
    colormap_discrete(n_neg_bins - i + 1, :) = [1, 1-intensity, 1-intensity];
end
% Positive bins: blue shades
for i = 1:n_pos_bins
    intensity = 0.2 + 0.8 * (i / n_neg_bins);
    colormap_discrete(n_neg_bins + i, :) = [1-intensity, 1-intensity, 1];
end

% ========================================================
% HELPER FUNCTION: build_height_classes
% ========================================================
function hc = build_height_classes(T, col_names, airport_codes, ...
                                    year_range, nYears, n_airports, summer_months, ...
                                    airport_col_overrides)
    if nargin < 8
        airport_col_overrides = struct('airport', {}, 'cols', {});
    end

    raw = cell(3,1);
    for h_idx = 1:3
        summer_index = NaN(nYears, n_airports);

        for a = 1:n_airports
            ap = airport_codes{a};

            use_cols = col_names;
            for ov = 1:length(airport_col_overrides)
                if strcmpi(airport_col_overrides(ov).airport, ap)
                    use_cols = airport_col_overrides(ov).cols;
                    break;
                end
            end
            col = use_cols{h_idx};

            ap_rows     = strcmp(T.airport, ap);
            summer_rows = ap_rows & ismember(T.month, summer_months);

            for y = 1:nYears
                yr        = year_range(y);
                year_rows = summer_rows & (T.year == yr);
                vals      = T{year_rows, col};
                valid_vals = vals(~isnan(vals));
                if length(valid_vals) >= 3
                    summer_index(y, a) = mean(valid_vals, 'omitnan');
                end
            end
        end
        raw{h_idx} = summer_index;
    end

    hc    = cell(3,1);
    hc{1} = raw{1};
    hc{2} = raw{2} - raw{1};
    hc{3} = raw{3} - raw{2};
end

% ========================================================
% HELPER FUNCTION: compute_norm_trends
% ========================================================
function [norm_mat, insig_mat] = compute_norm_trends(height_class_data, ...
        n_airports, n_windows, start_years, win_len, year_range, time_scale)

    norm_mat  = NaN(n_airports * 3, n_windows);
    insig_mat = NaN(n_airports * 3, n_windows);

    for h_class = 1:3
        clc_data = height_class_data{h_class};
        for j = 1:n_airports
            row_idx = (j-1)*3 + (4 - h_class);

            for w = 1:n_windows
                yr_start = start_years(w);
                yr_end   = yr_start + win_len - 1;
                yr_idx   = find(year_range >= yr_start & year_range <= yr_end);
                ts       = clc_data(yr_idx, j);
                x        = year_range(yr_idx)';
                n_valid  = sum(~isnan(ts));

                if n_valid >= 24
                    valid_mask = ~isnan(ts);
                    x_valid    = x(valid_mask);
                    ts_valid   = ts(valid_mask);

                    [~, pval] = corr(x_valid(:), ts_valid(:));
                    p_fit     = polyfit(x_valid, ts_valid, 1);
                    sd_ts     = std(ts_valid);

                    if sd_ts > 0
                        nt = (p_fit(1) / sd_ts) * time_scale;
                        if pval < 0.05
                            norm_mat(row_idx, w)  = nt;
                        else
                            insig_mat(row_idx, w) = nt;
                        end
                    end
                end
            end
        end
    end
end

% ========================================================
% HELPER FUNCTION: compute_norm_trends_detrended
% ========================================================
function [norm_mat, insig_mat] = compute_norm_trends_detrended(height_class_data, ...
        n_airports, n_windows, start_years, win_len, year_range, time_scale)

    norm_mat  = NaN(n_airports * 3, n_windows);
    insig_mat = NaN(n_airports * 3, n_windows);

    for h_class = 1:3
        clc_data = height_class_data{h_class};
        for j = 1:n_airports
            row_idx = (j-1)*3 + (4 - h_class);

            for w = 1:n_windows
                yr_start = start_years(w);
                yr_end   = yr_start + win_len - 1;
                yr_idx   = find(year_range >= yr_start & year_range <= yr_end);
                ts       = clc_data(yr_idx, j);
                x        = year_range(yr_idx)';
                n_valid  = sum(~isnan(ts));

                if n_valid >= 24
                    valid_mask = ~isnan(ts);
                    x_valid    = x(valid_mask);
                    ts_valid   = ts(valid_mask);

                    [~, pval] = corr(x_valid(:), ts_valid(:));
                    p_fit     = polyfit(x_valid, ts_valid, 1);
                    slope     = p_fit(1);

                    trend_line = polyval(p_fit, x_valid);
                    residuals  = ts_valid - trend_line;
                    sd_resid   = std(residuals);

                    if sd_resid > 0
                        nt = (slope / sd_resid) * time_scale;
                        if pval < 0.05
                            norm_mat(row_idx, w)  = nt;
                        else
                            insig_mat(row_idx, w) = nt;
                        end
                    end
                end
            end
        end
    end
end

% ========== BUILD HEIGHT-CLASS DATA FOR ALL TIME PERIODS ==========

all_period_hc = cell(n_periods, 1);

for p = 1:n_periods
    fprintf('\nBuilding height classes for: %s\n', time_periods(p).label);
    all_period_hc{p} = build_height_classes(T, time_periods(p).cols, airport_codes, ...
        year_range, nYears, n_airports, summer_months, time_periods(p).airport_col_overrides);
end

% Convenience references to 7PST data (used for Plots 1–4)
height_class_data_7pst = all_period_hc{1};
clc_under400   = height_class_data_7pst{1};
clc_400to1000  = height_class_data_7pst{2};
clc_1000to2000 = height_class_data_7pst{3};

save('height_class_analysis.mat', 'all_period_hc', 'airport_codes', 'year_range', ...
     'clc_under400', 'clc_400to1000', 'clc_1000to2000');

% ========== PLOT 1: TRENDS PER WINDOW (7PST) ==========

trend_counts = zeros(n_windows, 6);
for h_class = 1:3
    clc_data = height_class_data_7pst{h_class};
    for w = 1:n_windows
        yr_start  = start_years(w);
        yr_idx    = find(year_range >= yr_start & year_range <= yr_start + win_len - 1);
        inc_count = 0; dec_count = 0;
        for j = 1:n_airports
            ts = clc_data(yr_idx, j);
            x  = year_range(yr_idx)';
            if sum(~isnan(ts)) >= 24
                [r, pval] = corr(x(:), ts(:), 'Rows', 'complete');
                if pval < 0.10
                    if r > 0; inc_count = inc_count + 1;
                    else;      dec_count = dec_count + 1;
                    end
                end
            end
        end
        trend_counts(w, (h_class-1)*2 + 1) = inc_count;
        trend_counts(w, (h_class-1)*2 + 2) = dec_count;
    end
end

figure('Position', [100 100 1400 600]);
bar_data = [trend_counts(:,1), -trend_counts(:,2), ...
            trend_counts(:,3), -trend_counts(:,4), ...
            trend_counts(:,5), -trend_counts(:,6)];
b = bar(bar_data, 'grouped');
clrs = {[0 0 1],[0 0 1],[1 1 0],[1 1 0],[1 0 0],[1 0 0]};
for i = 1:6; b(i).FaceColor = clrs{i}; b(i).EdgeColor = 'k'; b(i).LineWidth = 0.5; end
xlim([0.5 n_windows+0.5]); xticks(1:n_windows);
xlm = window_labels;
for i = 1:length(xlm); if mod(i,2)==0; xlm{i}=''; end; end
set(gca,'XTickLabel',xlm); xtickangle(90);
xlabel('30-Year Window'); ylabel('Number of Significant Trends');
title('Significant Trends per 30-Year Window by Height Class – 7AM PST (California)');
grid on; set(gca,'FontSize',11);
legend([b(1),b(3),b(5)],{'<400m','400-1000m','1000-2000m'},'Location','northwest','FontSize',9);

% ========== PLOT 2: TRENDS PER AIRPORT (7PST) ==========

airport_trend_counts = zeros(n_airports, 6);
for h_class = 1:3
    clc_data = height_class_data_7pst{h_class};
    for j = 1:n_airports
        inc_count = 0; dec_count = 0;
        for w = 1:n_windows
            yr_start = start_years(w);
            yr_idx   = find(year_range >= yr_start & year_range < yr_start + win_len);
            ts = clc_data(yr_idx, j); x = year_range(yr_idx)';
            if sum(~isnan(ts)) >= 20
                [r, pval] = corr(x(:), ts(:), 'Rows', 'complete');
                if pval < 0.10
                    if r > 0; inc_count = inc_count + 1;
                    else;      dec_count = dec_count + 1;
                    end
                end
            end
        end
        airport_trend_counts(j, (h_class-1)*2 + 1) = inc_count;
        airport_trend_counts(j, (h_class-1)*2 + 2) = dec_count;
    end
end

figure('Position', [100 100 1400 700]);
bar_ap = [airport_trend_counts(:,1), -airport_trend_counts(:,2), ...
          airport_trend_counts(:,3), -airport_trend_counts(:,4), ...
          airport_trend_counts(:,5), -airport_trend_counts(:,6)];
b_ap = bar(bar_ap, 'grouped');
for i = 1:6; b_ap(i).FaceColor = clrs{i}; end
xlim([0.5 n_airports+0.5]); xticks(1:n_airports); xticklabels(airport_codes); xtickangle(90);
xlabel('Airport'); ylabel('Number of Significant 30-Year Trends');
title('Significant Trend Counts per Airport by Height Class – 7AM PST (1950–2025)');
grid on; set(gca,'FontSize',11);
legend({'<400m Inc','<400m Dec','400-1000m Inc','400-1000m Dec','1000-2000m Inc','1000-2000m Dec'},...
    'Location','northwest','FontSize',9);

% ========== PLOT 3 DATA: RELATIVE SLOPES (7PST) ==========
% (drawn at the end of the script, next to its full-record panel)

slope_matrix = NaN(n_airports * 3, n_windows);
for h_class = 1:3
    clc_data = height_class_data_7pst{h_class};
    for j = 1:n_airports
        row_idx = (j-1)*3 + h_class;
        for w = 1:n_windows
            yr_start = start_years(w);
            yr_idx   = find(year_range >= yr_start & year_range <= yr_start + win_len - 1);
            ts = clc_data(yr_idx, j); x = year_range(yr_idx)';
            if sum(~isnan(ts)) >= 24
                vm = ~isnan(ts);
                [~, pval] = corr(x(vm), ts(vm));
                if pval < 0.05
                    p  = polyfit(x(vm), ts(vm), 1);
                    mc = mean(ts(vm));
                    if mc > 0; slope_matrix(row_idx, w) = (p(1)/mc)*100; end
                end
            end
        end
    end
end

% ========== PLOT 4: TIME SERIES FOR KSAN (7PST) ==========

test_airport = 'KSAN';
test_idx = find(strcmp(airport_codes, test_airport));
if ~isempty(test_idx)
    figure('Position', [100 100 1200 600]);
    hold on;
    plot(year_range, clc_under400(:,test_idx),   'b-o', 'LineWidth',2,'MarkerSize',4,'DisplayName','<400m');
    plot(year_range, clc_400to1000(:,test_idx),  '-s',  'Color',[0.9 0.7 0],'LineWidth',2,'MarkerSize',4,'DisplayName','400-1000m');
    plot(year_range, clc_1000to2000(:,test_idx), 'r-^', 'LineWidth',2,'MarkerSize',4,'DisplayName','1000-2000m');
    hold off;
    xlabel('Year','FontSize',12); ylabel('Cloud Cover (%)','FontSize',12);
    title(sprintf('Cloud Cover Time Series at %s by Height Class – 7AM PST', test_airport),'FontSize',14);
    legend('Location','best','FontSize',11); grid on;
    xlim([min(year_range) max(year_range)]); set(gca,'FontSize',11);
end

% ========== PLOTS 5–8 DATA: NORMALIZED TRENDS (RAW SD) ==========
% (drawn at the end of the script, next to their full-record panels)

raw30_norm  = cell(n_periods, 1);
raw30_insig = cell(n_periods, 1);

for p = 1:n_periods
    fprintf('\nComputing normalized trends for: %s\n', time_periods(p).label);

    [norm_mat, insig_mat] = compute_norm_trends( ...
        all_period_hc{p}, n_airports, n_windows, start_years, win_len, year_range, time_scale);

    raw30_norm{p}  = norm_mat;
    raw30_insig{p} = insig_mat;

    sig_vals = norm_mat(~isnan(norm_mat));
    if ~isempty(sig_vals)
        pos_sig = sig_vals(sig_vals > 0);
        neg_sig = sig_vals(sig_vals < 0);
        fprintf('  [%s] Significant values — smallest positive: %.4f, smallest negative: %.4f\n', ...
            time_periods(p).label, min(pos_sig,[],'omitnan'), max(neg_sig,[],'omitnan'));
        fprintf('  [%s] Range: %.4f to %.4f\n', time_periods(p).label, min(sig_vals), max(sig_vals));
    end
    fprintf('Trends complete: %s\n', time_periods(p).label);
end

fprintf('\n=== Standard Trends Complete ===\n');

% ========== PLOTS 9–12 DATA: NORMALIZED TRENDS (DETRENDED SD) ==========
% (drawn at the end of the script, next to their full-record panels)

fprintf('\nComputing detrended normalized trends...\n');

dt30_norm  = cell(n_periods, 1);
dt30_insig = cell(n_periods, 1);

for p = 1:n_periods
    fprintf('\nComputing detrended normalized trends for: %s\n', time_periods(p).label);

    [norm_mat_dt, insig_mat_dt] = compute_norm_trends_detrended( ...
        all_period_hc{p}, n_airports, n_windows, start_years, win_len, year_range, time_scale);

    dt30_norm{p}  = norm_mat_dt;
    dt30_insig{p} = insig_mat_dt;

    sig_vals_dt = norm_mat_dt(~isnan(norm_mat_dt));
    if ~isempty(sig_vals_dt)
        pos_sig_dt = sig_vals_dt(sig_vals_dt > 0);
        neg_sig_dt = sig_vals_dt(sig_vals_dt < 0);
        fprintf('  [%s Detrended] Significant values — smallest positive: %.4f, smallest negative: %.4f\n', ...
            time_periods(p).label, min(pos_sig_dt,[],'omitnan'), max(neg_sig_dt,[],'omitnan'));
        fprintf('  [%s Detrended] Range: %.4f to %.4f\n', time_periods(p).label, min(sig_vals_dt), max(sig_vals_dt));
    end
    fprintf('Detrended trends complete: %s\n', time_periods(p).label);
end

fprintf('\n=== 30-yr Trend Analysis Complete ===\n');
fprintf('Results saved to height_class_analysis.mat\n');

%% CLC Full-Record SNR Panel
% Produces one figure per time period (4 total): a 6-column heatmap
% showing signal-to-noise ratio over the full 1950–2025 record,
% with columns: May | Jun | Jul | Aug | Sep | Summer Mean
%
% Colormap range: -2.8 to 1.6 in 0.4 increments; -0.8 to 0.8 rendered as dots (no box)

% ========== SETTINGS ==========

month_labels = {'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Summer'};
n_cols       = 6;
nYears       = length(year_range);
min_years    = 50;   % minimum valid years required per cell to compute SNR

% ========== BIN DEFINITIONS ==========

snr_neg_edges = -2.8 : 0.4 : -0.8;          % 6 edges → 5 negative bins (< -0.8)
snr_pos_edges =  0.8 : 0.4 :  1.6;          % 3 edges → 2 positive bins (> 0.8)
snr_n_neg     = length(snr_neg_edges) - 1;   % 5
snr_n_pos     = length(snr_pos_edges) - 1;   % 2
snr_n_bins    = snr_n_neg + snr_n_pos;       % 7

snr_cmap = zeros(snr_n_bins, 3);
for i = 1:snr_n_neg
    intensity = 0.2 + 0.8 * ((snr_n_neg - i + 1) / snr_n_neg);
    snr_cmap(snr_n_neg - i + 1, :) = [1, 1-intensity, 1-intensity];
end
for i = 1:snr_n_pos
    intensity = 0.2 + 0.8 * (i / snr_n_neg);
    snr_cmap(snr_n_neg + i, :) = [1-intensity, 1-intensity, 1];
end

% Full-record results, reused in the side-by-side figures
full_norm  = cell(n_periods, 1);
full_insig = cell(n_periods, 1);
full_hc    = cell(n_periods, 1);   % monthly + summer height-class data

% ========== MAIN LOOP ==========

fprintf('\nGenerating full-record SNR panel figures...\n');

for p = 1:n_periods
    fprintf('\n--- %s ---\n', time_periods(p).label);

    norm_snr  = NaN(n_airports * 3, n_cols);
    insig_snr = NaN(n_airports * 3, n_cols);

    % ------------------------------------------------------------------
    % Step 1: Re-extract monthly data per height level (cumulative),
    %         then difference to get height classes.
    % ------------------------------------------------------------------
    use_cols_base = time_periods(p).cols;
    raw_monthly   = cell(3, 1);  % one [nYears x n_airports x n_cols] array per cum. level

    for h_level = 1:3
        monthly_data = NaN(nYears, n_airports, n_cols);

        for a = 1:n_airports
            ap = airport_codes{a};

            % Column override check
            use_cols = use_cols_base;
            overrides = time_periods(p).airport_col_overrides;
            for ov = 1:length(overrides)
                if strcmpi(overrides(ov).airport, ap)
                    use_cols = overrides(ov).cols;
                    break;
                end
            end
            col     = use_cols{h_level};
            ap_rows = strcmp(T.airport, ap);

            % Individual months (cols 1–5)
            for mi = 1:5
                mo     = summer_months(mi);
                mo_rows = ap_rows & (T.month == mo);
                for y = 1:nYears
                    yr_rows = mo_rows & (T.year == year_range(y));
                    vals    = T{yr_rows, col};
                    valid   = vals(~isnan(vals));
                    if ~isempty(valid)
                        monthly_data(y, a, mi) = mean(valid, 'omitnan');
                    end
                end
            end

            % Summer mean (col 6): mean of 5 months; NaN if fewer than 3 valid
            monthly_data(:, a, 6) = mean(monthly_data(:, a, 1:5), 3, 'omitnan');
            n_valid_months = sum(~isnan(monthly_data(:, a, 1:5)), 3);
            monthly_data(n_valid_months < 3, a, 6) = NaN;
        end

        raw_monthly{h_level} = monthly_data;
    end

    % Height-class differencing
    hc_monthly{1} = raw_monthly{1};                       % <400 m
    hc_monthly{2} = raw_monthly{2} - raw_monthly{1};      % 400–1000 m
    hc_monthly{3} = raw_monthly{3} - raw_monthly{2};      % 1000–2000 m

    % ------------------------------------------------------------------
    % Step 2: Compute detrended SNR over the full record
    % ------------------------------------------------------------------
    x_full = year_range(:);

    for h_class = 1:3
        for j = 1:n_airports
            row_idx = (j-1)*3 + (4 - h_class);

            for c = 1:n_cols
                ts         = squeeze(hc_monthly{h_class}(:, j, c));
                valid_mask = ~isnan(ts);
                n_valid    = sum(valid_mask);

                if n_valid >= min_years
                    x_v  = x_full(valid_mask);
                    ts_v = ts(valid_mask);

                    [~, pval] = corr(x_v, ts_v);
                    p_fit     = polyfit(x_v, ts_v, 1);
                    slope     = p_fit(1);

                    residuals = ts_v - polyval(p_fit, x_v);
                    sd_resid  = std(residuals);

                    if sd_resid > 0
                        nt = (slope / sd_resid) * 76;
                        if pval < 0.05
                            norm_snr(row_idx, c)  = nt;
                        else
                            insig_snr(row_idx, c) = nt;
                        end
                    end
                end
            end
        end
    end

    full_norm{p}  = norm_snr;
    full_insig{p} = insig_snr;
    full_hc{p}    = hc_monthly;

    % ------------------------------------------------------------------
    % Step 3: Diagnostics
    % ------------------------------------------------------------------
    fprintf('\n  === %s | Full-Record SNR Diagnostics ===\n', time_periods(p).label);

    for c = 1:n_cols
        col_sig   = norm_snr(:, c);
        col_insig = insig_snr(:, c);

        sig_vals_c   = col_sig(~isnan(col_sig));
        insig_vals_c = col_insig(~isnan(col_insig));
        n_sig_pos    = sum(sig_vals_c > 0);
        n_sig_neg    = sum(sig_vals_c < 0);
        n_insig_pos  = sum(insig_vals_c > 0);
        n_insig_neg  = sum(insig_vals_c < 0);
        n_total      = n_airports * 3;

        fprintf('\n  [%s]\n', month_labels{c});
        fprintf('    Significant   — positive: %d/%d  |  negative: %d/%d\n', ...
            n_sig_pos, n_total, n_sig_neg, n_total);
        fprintf('    Insignificant — positive: %d/%d  |  negative: %d/%d\n', ...
            n_insig_pos, n_total, n_insig_neg, n_total);

        if ~isempty(sig_vals_c)
            fprintf('    SNR range (sig only): %.3f to %.3f\n', ...
                min(sig_vals_c), max(sig_vals_c));
            fprintf('    Smallest |SNR| (sig): %.4f\n', min(abs(sig_vals_c)));
        else
            fprintf('    No significant cells in this column.\n');
        end

        any_sig = false;
        for j = 1:n_airports
            for h_class = 1:3
                row_idx = (j-1)*3 + (4 - h_class);
                nt = norm_snr(row_idx, c);
                if ~isnan(nt)
                    if ~any_sig
                        fprintf('    Significant cells:\n');
                        any_sig = true;
                    end
                    hc_names  = {'MLS (1000–2000m)', 'LLS (400–1000m)', 'Fog (<400m)'};
                    direction = 'increasing';
                    if nt < 0; direction = 'decreasing'; end
                    fprintf('      %s | %s | SNR = %.3f (%s)\n', ...
                        airport_codes{j}, hc_names{4 - h_class}, nt, direction);
                end
            end
        end
        if ~any_sig
            fprintf('    Significant cells: none\n');
        end
    end

    % ------------------------------------------------------------------
    % Step 4: Draw figure
    % ------------------------------------------------------------------
    fig = figure('Position', [100 60 850 900], 'Color', 'w');
    ax  = axes(fig, 'Position', [0.15 0.07 0.55 0.84]);
    draw_snr_axes(ax, norm_snr, insig_snr, snr_neg_edges, snr_pos_edges, snr_cmap, ...
        month_labels, n_airports, 22, 5.5);
    set(ax, 'FontSize', 12);
    set_airport_ylabels(ax, airport_codes, false);
    ylabel(ax, 'Airport and Height Class', 'FontSize', 11);
    title(ax, sprintf('Full-Record SNR by Month\n%s  (1950–2025, Detrended SD, 76 yr)', ...
        time_periods(p).label), 'FontSize', 13);

    lax = axes(fig, 'Position', [0.73 0.07 0.26 0.84]);
    draw_snr_legend(lax, snr_neg_edges, snr_pos_edges, snr_cmap, ...
        '76-yr SNR', '(SD / 76 yr)', true);

    fprintf('\nFull-record SNR panel complete: %s\n', time_periods(p).label);
end

fprintf('\n=== Full-Record SNR Panels Complete ===\n');

%% ========================================================================
%  SIDE-BY-SIDE FIGURES: every 30-yr window heatmap + its full-record panel
%  ========================================================================

% ---------- Options ----------
show_76_months = true;     % true  = May | Jun | Jul | Aug | Sep | Summer
                           % false = Summer column only

if show_76_months
    cols76  = 1:6;
    sep_col = 5.5;         % dashed line before the Summer column
else
    cols76  = 6;
    sep_col = [];
end

% 30-yr x labels: every other window
xlab30 = window_labels;
xlab30(2:2:end) = {''};

% ---------- Layout (normalized figure units) ----------
% Left to right: 30-yr legend | 30-yr panel | full-record panel | 76-yr legend
% Legends share the heatmaps' bottom and height, so they span the full panel.
lay.bot  = 0.14;   lay.hgt  = 0.78;
lay.xl30 = 0.008;  lay.wl30 = 0.120;
lay.x30  = 0.200;  lay.w30  = 0.455;
lay.x76  = lay.x30 + lay.w30 + 0.015;
lay.w76  = 0.026 * numel(cols76);
lay.xl76 = lay.x76 + lay.w76 + 0.040;
lay.wl76 = 0.120;

% ---------- PLOTS 5–8 (raw SD) and 9–12 (detrended SD) ----------
sd_labels  = {'Raw SD', 'Detrended SD'};
all_norm30  = {raw30_norm,  dt30_norm};
all_insig30 = {raw30_insig, dt30_insig};

for v = 1:2
    for p = 1:n_periods
        norm30  = all_norm30{v}{p};
        insig30 = all_insig30{v}{p};
        norm76  = full_norm{p}(:, cols76);
        insig76 = full_insig{p}(:, cols76);

        fig = figure('Position', [40 80 1900 950], 'Color', 'w');

        % 30-yr running windows
        ax30 = axes(fig, 'Position', [lay.x30 lay.bot lay.w30 lay.hgt]);
        draw_snr_axes(ax30, norm30, insig30, neg_edges, pos_edges, colormap_discrete, ...
            xlab30, n_airports, 16, []);
        set(ax30, 'FontSize', 10);
        xtickangle(ax30, 90);
        set_airport_ylabels(ax30, airport_codes, false);
        xlabel(ax30, '30-Year Window', 'FontSize', 12);
        ylabel(ax30, 'Airport and Height Class', 'FontSize', 11);
        title(ax30, sprintf('%s – 30-yr running windows (Summer mean)\nSNR over %d yr, %s', ...
            time_periods(p).label, time_scale, sd_labels{v}), 'FontSize', 13);

        lax30 = axes(fig, 'Position', [lay.xl30 lay.bot lay.wl30 lay.hgt]);
        draw_snr_legend(lax30, neg_edges, pos_edges, colormap_discrete, ...
            '30-yr SNR', sprintf('(SD / %d yr)', time_scale), true);

        % Full record
        ax76 = axes(fig, 'Position', [lay.x76 lay.bot lay.w76 lay.hgt]);
        draw_snr_axes(ax76, norm76, insig76, snr_neg_edges, snr_pos_edges, snr_cmap, ...
            month_labels(cols76), n_airports, 22, sep_col);
        set(ax76, 'FontSize', 10);
        xtickangle(ax76, 90);
        set_airport_ylabels(ax76, airport_codes, true);
        title(ax76, sprintf('Full record\n1950–2025 (76 yr), Detrended SD'), 'FontSize', 13);

        lax76 = axes(fig, 'Position', [lay.xl76 lay.bot lay.wl76 lay.hgt]);
        draw_snr_legend(lax76, snr_neg_edges, snr_pos_edges, snr_cmap, ...
            '76-yr SNR', '(SD / 76 yr)', false);

        % Significant values outside the legend range are drawn in the nearest bin
        [lo30, hi30, in30] = count_out_of_range(norm30, neg_edges, pos_edges);
        [lo76, hi76, in76] = count_out_of_range(norm76, snr_neg_edges, snr_pos_edges);
        fprintf('\nSide-by-side complete: %s, %s\n', time_periods(p).label, sd_labels{v});
        fprintf('  Cells drawn in nearest bin — 30-yr: %d below, %d above, %d in centre gap | 76-yr: %d, %d, %d\n', ...
            lo30, hi30, in30, lo76, hi76, in76);
    end
end

% ---------- PLOT 3: relative slope (7PST) + its full-record panel ----------
% Full-record slopes use the same method: slope as % of mean, p < 0.05.
slope_full = NaN(n_airports * 3, 6);
for h_class = 1:3
    for j = 1:n_airports
        for c = 1:6
            ts = full_hc{1}{h_class}(:, j, c);
            x  = year_range(:);
            vm = ~isnan(ts);
            if sum(vm) >= min_years
                [~, pval] = corr(x(vm), ts(vm));
                mc = mean(ts(vm));
                if pval < 0.05 && mc > 0
                    pf = polyfit(x(vm), ts(vm), 1);
                    slope_full((j-1)*3 + h_class, c) = (pf(1)/mc)*100;
                end
            end
        end
    end
end
slope_full = slope_full(:, cols76);

% Both panels share one colour scale, set by the 30-yr panel
max_slope = max(abs(slope_matrix(:)), [], 'omitnan');
if isnan(max_slope) || max_slope == 0; max_slope = 1; end
fprintf('\nRelative slope: scale ±%.2f%%/yr; %d full-record cells beyond it (drawn at full colour)\n', ...
    max_slope, sum(abs(slope_full(:)) > max_slope));

fig = figure('Position', [40 80 1900 950], 'Color', 'w');
x30s = 0.105;  w30s = 0.545;
x76s = x30s + w30s + 0.015;

ax30 = axes(fig, 'Position', [x30s lay.bot w30s lay.hgt]);
draw_slope_axes(ax30, slope_matrix, max_slope, xlab30, n_airports, []);
set(ax30, 'FontSize', 10);
xtickangle(ax30, 90);
yl = cell(n_airports*3, 1);
for j = 1:n_airports
    rb = (j-1)*3;
    yl{rb+1} = '\fontsize{9}<400m';
    yl{rb+2} = sprintf('\\bf\\fontsize{12}%s\\rm\\fontsize{9}  400-1000m', airport_codes{j});
    yl{rb+3} = '\fontsize{9}1000-2000m';
end
set(ax30, 'YTick', 1:n_airports*3, 'YTickLabel', yl, 'TickLabelInterpreter', 'tex');
xlabel(ax30, '30-Year Window', 'FontSize', 12);
ylabel(ax30, 'Airport and Height Class', 'FontSize', 11);
title(ax30, sprintf('7 AM (PST) – 30-yr running windows (Summer mean)\nRelative change, %% of mean cloud cover per year'), ...
    'FontSize', 13);

ax76 = axes(fig, 'Position', [x76s lay.bot lay.w76 lay.hgt]);
draw_slope_axes(ax76, slope_full, max_slope, month_labels(cols76), n_airports, sep_col);
set(ax76, 'FontSize', 10);
xtickangle(ax76, 90);
set_airport_ylabels(ax76, airport_codes, true);
title(ax76, sprintf('Full record\n1950–2025 (76 yr)'), 'FontSize', 13);

lax = axes(fig, 'Position', [x76s+lay.w76+0.040 lay.bot 0.120 lay.hgt]);
draw_slope_legend(lax, max_slope);

fprintf('\n=== All Figures Complete ===\n');


% ========================================================================
% HELPER: draw one SNR heatmap into an existing axes
% ========================================================================
function draw_snr_axes(ax, norm_mat, insig_mat, neg_edges, pos_edges, cmap, ...
        xlabels, n_airports, dot_size, sep_col)

    [n_rows, n_c] = size(norm_mat);
    rgb = ones(n_rows, n_c, 3);

    for r = 1:n_rows
        for c = 1:n_c
            nt = norm_mat(r, c);
            if isnan(nt); continue; end
            b = snr_bin(nt, neg_edges, pos_edges);
            if ~isnan(b)
                rgb(r, c, :) = cmap(b, :);
            end
        end
    end

    image(ax, rgb);
    set(ax, 'YDir', 'reverse');
    hold(ax, 'on');

    % Airport separator lines
    for j = 1:n_airports-1
        plot(ax, [0.5 n_c+0.5], [j*3+0.5 j*3+0.5], 'k-', 'LineWidth', 1.5);
    end
    if ~isempty(sep_col)
        plot(ax, [sep_col sep_col], [0.5 n_rows+0.5], 'k--', 'LineWidth', 1.2);
    end

    % Dots for insignificant trends
    [rp, cp] = find(insig_mat > 0);
    [rn, cn] = find(insig_mat < 0);
    if ~isempty(rp)
        scatter(ax, cp, rp, dot_size, 'filled', ...
            'MarkerFaceColor', [0 0 0.85], 'MarkerEdgeColor', 'none');
    end
    if ~isempty(rn)
        scatter(ax, cn, rn, dot_size, 'filled', ...
            'MarkerFaceColor', [0.85 0 0], 'MarkerEdgeColor', 'none');
    end
    hold(ax, 'off');

    set(ax, 'XTick', 1:n_c, 'XTickLabel', xlabels);
end

% ========================================================================
% HELPER: airport / height-class y labels (MLS on top, Fog at the bottom)
% codes_only = true puts airport codes alone on the right-hand side
% ========================================================================
function set_airport_ylabels(ax, airport_codes, codes_only)
    n  = numel(airport_codes);
    yl = repmat({''}, n*3, 1);
    for j = 1:n
        rb = (j-1)*3;
        if codes_only
            yl{rb + 2} = airport_codes{j};
        else
            yl{rb + 1} = '\fontsize{8}MLS';
            yl{rb + 2} = sprintf('\\bf\\fontsize{12}%s\\rm\\fontsize{8} LLS', airport_codes{j});
            yl{rb + 3} = '\fontsize{9}Fog';
        end
    end
    set(ax, 'YTick', 1:n*3, 'YTickLabel', yl, 'TickLabelInterpreter', 'tex');
    if codes_only
        set(ax, 'YAxisLocation', 'right');
    end
end

% ========================================================================
% HELPER: map a significant SNR value to a colormap index
% Values outside the legend range go in the nearest bin, so a significant
% trend is never drawn as a blank cell.
% ========================================================================
function b = snr_bin(nt, neg_edges, pos_edges)
    n_neg = numel(neg_edges) - 1;
    n_pos = numel(pos_edges) - 1;
    if nt < 0
        i = find(nt >= neg_edges(1:n_neg), 1, 'last');
        if isempty(i); i = 1; end
        b = n_neg - i + 1;
    else
        i = find(nt >= pos_edges(1:n_pos), 1, 'last');
        if isempty(i); i = 1; end
        b = n_neg + i;
    end
end

% ========================================================================
% HELPER: count significant values outside the legend range
% ========================================================================
function [n_lo, n_hi, n_gap] = count_out_of_range(m, neg_edges, pos_edges)
    n_lo  = sum(m(:) < neg_edges(1));
    n_hi  = sum(m(:) >= pos_edges(end));
    n_gap = sum(m(:) >= neg_edges(end) & m(:) < pos_edges(1));
end

% ========================================================================
% HELPER: legend panel for one SNR heatmap
% Fills its axes from top to bottom: title, colour boxes, dots, height key.
% ========================================================================
function draw_snr_legend(lax, neg_edges, pos_edges, cmap, title_str, sub_str, show_hc_key)
    fs_label = 14;     % bin labels, e.g. "2.1 to 2.49"
    fs_title = 15;
    fs_note  = 13;     % dots and height-class key

    axis(lax, 'off');
    hold(lax, 'on');
    xlim(lax, [0 1]); ylim(lax, [0 1]);

    n_neg = numel(neg_edges) - 1;
    n_pos = numel(pos_edges) - 1;
    n_b   = n_neg + n_pos;

    text(lax, 0.5, 1.00, title_str, 'FontSize', fs_title, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    text(lax, 0.5, 0.965, sub_str, 'FontSize', fs_note, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

    % Height-class key sits on the bottom edge, dots above it
    row = 0.036;
    y_dots = row/2;                       % centre of the lower dot row
    if show_hc_key
        key = {'\bfHeight Classes:', 'Fog = <400m', 'LLS = 400–1000m', 'MLS = 1000–2000m'};
        for k = 1:4
            text(lax, 0.5, row*(4 - k) + row/2, key{k}, 'FontSize', fs_note, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
        end
        y_dots = 4*row + 0.025 + row/2;
    end

    plot(lax, 0.18, y_dots + row, 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', [0 0 0.85], 'MarkerEdgeColor', 'none');
    text(lax, 0.30, y_dots + row, 'Insig. +', 'FontSize', fs_note, 'Color', [0 0 0.8]);
    plot(lax, 0.18, y_dots, 'o', 'MarkerSize', 7, ...
        'MarkerFaceColor', [0.85 0 0], 'MarkerEdgeColor', 'none');
    text(lax, 0.30, y_dots, 'Insig. –', 'FontSize', fs_note, 'Color', [0.8 0 0]);

    % Colour boxes fill everything between the dots and the title
    y_top  = 0.925;
    y_base = y_dots + 1.5*row + 0.02;
    y_step = (y_top - y_base) / n_b;
    bw     = 0.26;

    for k = 1:n_b                         % k = 1 is the top box
        if k <= n_pos                     % blue, most positive on top
            i   = n_pos - k + 1;
            lo  = pos_edges(i);  hi = pos_edges(i+1);
            col = cmap(n_neg + i, :);
        else                              % red, least negative on top
            i   = n_neg - (k - n_pos) + 1;
            lo  = neg_edges(i);  hi = neg_edges(i+1);
            col = cmap(n_neg - i + 1, :);
        end
        y = y_top - k*y_step;
        rectangle(lax, 'Position', [0.02 y bw y_step*0.94], ...
            'FaceColor', col, 'EdgeColor', 'k', 'LineWidth', 0.5);
        text(lax, 0.33, y + y_step*0.47, sprintf('%.1f to %.2f', lo, hi - 0.01), ...
            'FontSize', fs_label, 'VerticalAlignment', 'middle');
    end
    hold(lax, 'off');
end

% ========================================================================
% HELPER: draw one relative-slope heatmap into an existing axes
% ========================================================================
function draw_slope_axes(ax, slopes, max_slope, xlabels, n_airports, sep_col)
    [n_rows, n_c] = size(slopes);
    image(ax, slope_rgb(slopes, max_slope));
    set(ax, 'YDir', 'reverse');
    hold(ax, 'on');
    for j = 1:n_airports-1
        plot(ax, [0.5 n_c+0.5], [j*3+0.5 j*3+0.5], 'k-', 'LineWidth', 1.5);
    end
    if ~isempty(sep_col)
        plot(ax, [sep_col sep_col], [0.5 n_rows+0.5], 'k--', 'LineWidth', 1.2);
    end
    hold(ax, 'off');
    set(ax, 'XTick', 1:n_c, 'XTickLabel', xlabels);
end

% ========================================================================
% HELPER: slope values to RGB (blue = increasing, red = decreasing)
% ========================================================================
function rgb = slope_rgb(slopes, max_slope)
    it = min(abs(slopes) / max_slope, 1);
    it(isnan(slopes)) = 0;                % not significant = white (min ignores NaN)
    up = slopes > 0;
    r = 1 - it .* up;
    g = 1 - it;
    b = 1 - it .* ~up;
    rgb = cat(3, r, g, b);
end

% ========================================================================
% HELPER: full-height colour scale for the relative-slope heatmaps
% ========================================================================
function draw_slope_legend(lax, max_slope)
    axis(lax, 'off');
    hold(lax, 'on');
    text(lax, 0.5, 1.00, 'Relative Change', 'FontSize', 15, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    text(lax, 0.5, 0.965, '(% of mean / yr)', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');

    y0 = 0.07;  y1 = 0.915;  n = 200;
    dy = (y1 - y0) / n;
    vals = linspace(-max_slope, max_slope, n)';
    image(lax, [0.10 0.30], [y0+dy/2 y1-dy/2], repmat(slope_rgb(vals, max_slope), 1, 2));
    rectangle(lax, 'Position', [0 y0 0.40 y1-y0], 'EdgeColor', 'k', 'LineWidth', 0.5);
    for f = -1:0.25:1
        y = y0 + (f + 1)/2 * (y1 - y0);
        plot(lax, [0.40 0.44], [y y], 'k-', 'LineWidth', 0.5);
        text(lax, 0.48, y, sprintf('%+.2f', f*max_slope), 'FontSize', 14, ...
            'VerticalAlignment', 'middle');
    end
    text(lax, 0.5, 0, 'White = not significant', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    set(lax, 'YDir', 'normal');
    xlim(lax, [0 1]); ylim(lax, [0 1]);
    hold(lax, 'off');
end