%% ============================================================
% DAYTIME PCA OF SUMMER CLOUD HEIGHT CLASSES
% Coastal California airports, May-September, 1950-2025
%
% Daytime = 07:00, 10:00, 13:00 and 16:00 PST (the day_* columns).
%
% Everything here uses daytime data only. Each airport's climatology is
% computed from its own day_* columns and is used to calculate anomalies.
% No 24-hour data are used.
%
% PCA and trends: missing months are filled with the daytime climatology.
% Correlation matrix: NOT filled. Each pair of airports uses the years in
% which both have at least min_months observed months.
%
%   <400 m        = day_400
%   400-1000 m    = day_1000 - day_400
%   1000-2000 m   = day_2000 - day_1000
%% ============================================================

clear; clc;

%% === Settings ===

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

csv_path = fullfile(data_dir, 'CLC_monthly_all_products_1950_2026_04_043026.csv');

stations      = {'KACV','KOAK','KSFO','KMRY','KVBG','KNTD','KLAX','KLGB','KSAN','KNZY'};
year_range    = 1950:2025;   % also the averaging period for the climatology
summer_months = 5:9;         % May-Sep
min_months    = 3;           % months needed for a summer to count in the correlation matrix
day_cols      = {'day_400', 'day_1000', 'day_2000'};   % cumulative levels
day_hours     = [7 10 13 16];                          % PST

height_labels = {'<400 m', '400-1000 m', '1000-2000 m'};

% Export of the paper figure (Figure 4)
save_figs = true;
fig_width = 9.0;   % inches; text width of a LANDSCAPE letter page, 1-inch margins

nYears    = length(year_range);
nStations = length(stations);

%% === Load data ===

fprintf('Loading CSV...\n');
T = readtable(csv_path);
ap_col = upper(strtrim(T.airport));
levels = [T.(day_cols{1}), T.(day_cols{2}), T.(day_cols{3})];

check_day_hours(T, day_cols, day_hours, ap_col, stations, year_range, summer_months);

%% === Build daytime anomalies ===

[X400, Xmid, Xhigh, n_filled, clim] = build_daytime_anomalies( ...
    ap_col, T.year, T.month, levels, stations, year_range, summer_months);

print_fill_report(n_filled, stations, year_range, length(summer_months));
print_climatology(clim, stations, summer_months, height_labels);

x_vals      = (1:nYears)';
xticks_idx  = find(mod(year_range, 10) == 0);
year_labels = arrayfun(@num2str, year_range, 'UniformOutput', false);

%% ============================================================
% MULTILEVEL PCA (all three height classes together)
%% ============================================================

X     = [X400 Xmid Xhigh];
X_std = X ./ std(X);

[~, score, latent, ~, explained] = pca(X_std);

fprintf('\nMultilevel PCA (daytime):\n');
for m = 1:3

    pc          = score(:,m) * sqrt(latent(m));
    p_fit       = polyfit(x_vals, pc, 1);
    [r_t, pv_t] = corr(x_vals, pc);
    fprintf('  PC%d: %.2f%% variance,  trend r = %.4f (p = %.4f)\n', m, explained(m), r_t, pv_t);

    C_mode = zeros(1, 3*nStations);
    for j = 1:3*nStations
        C_mode(j) = corr(X_std(:,j), pc);
    end

    %% === FIGURES 1-3: MULTILEVEL PC1, PC2, PC3 ===

    figure('Position', [100 100 1400 900]);

    subplot(2,1,1)
    plot(x_vals, pc, 'o-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2)
    hold on
    plot(x_vals, movmean(pc, 10), 'r-', 'LineWidth', 1.5)
    plot(x_vals, polyval(p_fit, x_vals), 'k-', 'LineWidth', 1.5)
    hold off
    ylabel(sprintf('PC%d Score', m))
    xlim([1 nYears]); grid on
    set(gca, 'FontSize', 12)
    legend({'Raw Data', 'Smoothed (10-pt MA)', 'Linear Fit'}, 'Location', 'best')
    text(0.02, 0.95, sprintf('r = %.2f  (p = %.4f)', r_t, pv_t), ...
         'FontSize', 12, 'FontAngle', 'italic', ...
         'Units', 'normalized', 'VerticalAlignment', 'top')
    xticks(xticks_idx); xticklabels(year_labels(xticks_idx)); xtickangle(45)

    subplot(2,1,2)
    b = bar(reshape(C_mode, nStations, 3));
    set(b(1), 'FaceColor', [0 0 1])
    set(b(2), 'FaceColor', [1 1 0], 'EdgeColor', [0.6 0.6 0])
    set(b(3), 'FaceColor', [1 0 0])
    ylabel('Correlation (r)')
    ylim([-1 1]); grid on          % correlations with PC2 and PC3 can be negative
    xticks(1:nStations); xticklabels(stations); xtickangle(45)
    legend(height_labels, 'Location', 'northeastoutside')
    set(gca, 'FontSize', 12)

    sgtitle(sprintf('Multilevel PCA - Mode %d (PC%d) - Daytime - Variance Explained: %.1f%%', ...
        m, m, explained(m)), 'FontSize', 14)
end

%% ============================================================
% INDIVIDUAL PCA FOR EACH HEIGHT CLASS
%% ============================================================

X_cells = {X400, Xmid, Xhigh};
n_modes = 2;     % PC1 (Figure 4) and PC2 (Figure 8)
socal   = ismember(stations, {'KNTD','KLAX','KLGB','KSAN','KNZY'});

% Cell arrays indexed {mode}{height class}; numeric arrays (mode, height class)
pcs_m  = cell(1, n_modes);  fits_m = cell(1, n_modes);  C_m = cell(1, n_modes);
r_m    = zeros(n_modes,3);  p_m    = zeros(n_modes,3);  slope_m = zeros(n_modes,3);
expl_m = zeros(n_modes,3);

for k = 1:3
    Xk = X_cells{k};
    [~, sc, la, ~, ex] = pca(Xk ./ std(Xk));
    for m = 1:n_modes
        pc = sc(:,m) * sqrt(la(m));
        C  = zeros(1, nStations);
        for s = 1:nStations
            C(s) = corr(Xk(:,s), pc);
        end
        % The sign of a PC is arbitrary. PC1 keeps MATLAB's sign (loadings
        % positive); PC2 is flipped so Southern California loadings are
        % negative on average.
        if m == 2 && mean(C(socal)) > 0
            pc = -pc;  C = -C;
        end
        p_fit = polyfit(x_vals, pc, 1);
        pcs_m{m}{k}  = pc;
        fits_m{m}{k} = polyval(p_fit, x_vals);
        C_m{m}{k}    = C;
        slope_m(m,k) = p_fit(1);
        expl_m(m,k)  = ex(m);
        [r_m(m,k), p_m(m,k)] = corr(x_vals, pc);
    end
end

for m = 1:n_modes
    fprintf('\nIndividual PCAs (daytime), PC%d:\n', m);
    for k = 1:3
        fprintf('  %-12s %.2f%% variance,  trend r = %.4f (p = %.4f)\n', ...
            height_labels{k}, expl_m(m,k), r_m(m,k), p_m(m,k));
    end
    fprintf('Correlation of each station with PC%d (daytime):\n', m);
    fprintf('%-13s', ''); fprintf('%7s', stations{:}); fprintf('\n');
    for k = 1:3
        fprintf('%-13s', height_labels{k}); fprintf('%7.2f', C_m{m}{k}); fprintf('\n');
    end
end

% PC1 names used by the figures below
pcs = pcs_m{1};  fits = fits_m{1};  C_cells = C_m{1};
r_vals = r_m(1,:);  p_vals = p_m(1,:);  slopes = slope_m(1,:);  expl = expl_m(1,:);

%% ============================================================
% FIGURE 4: COMBINED PAPER FIGURE, one row per height class
%   left:   PC1 time series
%   middle: correlation of each station with PC1
%   right:  airport x airport correlation matrix, NOT gap-filled
%% ============================================================

% Matrix: observed months only, years with data at both airports.
% (The PCA needs a value for every year, so it still uses the filled series.)
R_cells = cell(1,3);
max_change = zeros(1,3);
for k = 1:3
    X_obs = remove_fill(X_cells{k}, n_filled, length(summer_months), min_months);
    [R_cells{k}, N_pairs] = pairwise_corr(X_obs);
    max_change(k) = max(max(abs(R_cells{k} - corrcoef(X_cells{k}))));
end
print_pair_counts(N_pairs, n_filled, stations, length(summer_months), min_months);
fprintf('Largest change in r from the gap-filled matrix: %.2f, %.2f, %.2f (low to high class)\n', max_change);

fig4 = plot_combined(year_range, stations, height_labels, pcs, fits, ...
    r_vals, p_vals, slopes, expl, C_cells, X_cells, R_cells, fig_width, 1);
set(fig4, 'Name', 'Combined PCA and correlations - Daytime');
if save_figs
    exportgraphics(fig4, fullfile(out_dir, 'combined_PCA_Daytime.png'), 'Resolution', 600);
end

%% ============================================================
% FIGURE 8: PC2, same layout without the matrix column
%% ============================================================

fig8 = plot_combined(year_range, stations, height_labels, pcs_m{2}, fits_m{2}, ...
    r_m(2,:), p_m(2,:), slope_m(2,:), expl_m(2,:), C_m{2}, X_cells, {}, fig_width, 2);
set(fig8, 'Name', 'PC2 - Daytime');
if save_figs
    exportgraphics(fig8, fullfile(out_dir, 'PC2_Daytime.png'), 'Resolution', 600);
end

for k = 1:3
    fprintf('\nStation correlation matrix (daytime), %s:\n', height_labels{k});
    fprintf('%-6s', ''); fprintf('%7s', stations{:}); fprintf('\n');
    for a = 1:nStations
        fprintf('%-6s', stations{a}); fprintf('%7.2f', R_cells{k}(a,:)); fprintf('\n');
    end
end

%% ============================================================
% FIGURE 5: STATION TIME SERIES - KSAN & KMRY
%% ============================================================

ts_names = {'KSAN', 'KMRY'};

figure('Position', [100 100 1400 1000]);
for row = 1:3
    for col = 1:2
        subplot(3, 2, (row-1)*2 + col)
        ts   = X_cells{row}(:, strcmp(stations, ts_names{col}));
        p_ts = polyfit(x_vals, ts, 1);
        [r_ts, pval_ts] = corr(x_vals, ts);

        plot(x_vals, ts, 'o-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.0)
        hold on
        plot(x_vals, movmean(ts, 10), 'r-', 'LineWidth', 1.5)
        plot(x_vals, polyval(p_ts, x_vals), 'k-', 'LineWidth', 1.5)
        plot([1 nYears], [0 0], 'b--', 'LineWidth', 0.8)
        hold off
        xlim([1 nYears]); grid on
        set(gca, 'FontSize', 11)
        ylabel('Cloud Freq Anomaly')
        text(0.02, 0.97, ...
             sprintf('r = %.2f\np = %.4f\nslope = %.4f yr^{-1}', r_ts, pval_ts, p_ts(1)), ...
             'FontSize', 10, 'FontAngle', 'italic', ...
             'Units', 'normalized', 'VerticalAlignment', 'top')
        if row == 1
            legend({'Raw Anomaly', 'Smoothed (10-pt MA)', 'Linear Fit', 'Zero'}, ...
                'Location', 'best', 'FontSize', 9)
        end
        title(sprintf('%s - %s', ts_names{col}, height_labels{row}), 'FontSize', 11)
        xticks(xticks_idx); xticklabels(year_labels(xticks_idx)); xtickangle(45)
    end
end
sgtitle('Station Anomaly Time Series - KSAN and KMRY - Daytime', 'FontSize', 14)

%% ============================================================
% FIGURE 6: DIAGNOSTIC - 1000-2000 m anomaly per airport, 1998 in red
%% ============================================================

i98 = find(year_range == 1998);

figure('Position', [100 100 1600 1000]);
fprintf('\n1000-2000 m anomaly in 1998 (daytime):\n');
for a = 1:nStations
    subplot(2, 5, a)
    plot(year_range, Xhigh(:,a), 'o-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'MarkerSize', 3)
    hold on
    plot(1998, Xhigh(i98,a), 'ro', 'MarkerSize', 10, 'LineWidth', 2)
    plot([1950 2025], [0 0], 'b--', 'LineWidth', 0.8)
    hold off
    title(stations{a}, 'FontSize', 11)
    ylabel('Anomaly')
    xlim([1950 2025]); grid on
    xticks([1960 1980 2000 2020]); xtickangle(45)
    set(gca, 'FontSize', 9)
    fprintf('  %-6s %8.4f   (%d of %d months filled)\n', ...
        stations{a}, Xhigh(i98,a), n_filled(i98,a), length(summer_months));
end
sgtitle('1000-2000 m Cloud Anomaly per Airport - Daytime (1998 in red)', 'FontSize', 13)

fprintf('\n=== Daytime analysis complete ===\n');

%% ============================================================
% LOCAL FUNCTIONS
%% ============================================================

function [X400, Xmid, Xhigh, n_filled, clim] = build_daytime_anomalies( ...
                        ap_col, yr_col, mo_col, levels, airports, years, months)
% Summer-mean daytime anomalies, [nYears x nStations], per height class.
%
%   1. Difference the cumulative levels into three height classes. A month
%      counts as observed only if all three levels are present.
%   2. Climatology: for each airport and calendar month, the mean of the
%      observed daytime values over all years.
%   3. Fill missing months with that daytime climatology.
%   4. Average the months, then subtract the mean of the climatology.
%      A summer with no data at all therefore has an anomaly of zero.
%
% n_filled: months filled, [nYears x nStations]
% clim:     climatology,   [nMonths x nStations x 3]

    nY = length(years);  nA = length(airports);  nM = length(months);
    classes = [levels(:,1), levels(:,2) - levels(:,1), levels(:,3) - levels(:,2)];
    ok      = all(~isnan(classes), 2);

    n_filled = zeros(nY, nA);
    clim     = NaN(nM, nA, 3);
    X        = NaN(nY, nA, 3);

    for a = 1:nA
        in_ap = strcmp(ap_col, airports{a}) & ok;
        obs   = NaN(nY, nM, 3);
        for y = 1:nY
            for mi = 1:nM
                rows_ym = in_ap & yr_col == years(y) & mo_col == months(mi);
                if any(rows_ym)
                    obs(y, mi, :) = mean(classes(rows_ym, :), 1);
                end
            end
        end

        missing = isnan(obs(:,:,1));
        n_filled(:,a) = sum(missing, 2);
        if any(all(missing, 1))
            error('%s has a summer month with no daytime data in any year.', airports{a})
        end

        for c = 1:3
            v = obs(:,:,c);
            for mi = 1:nM
                clim(mi, a, c) = mean(v(~missing(:,mi), mi));
                v(missing(:,mi), mi) = clim(mi, a, c);
            end
            X(:, a, c) = mean(v, 2) - mean(clim(:, a, c));
        end
    end

    X400 = X(:,:,1);  Xmid = X(:,:,2);  Xhigh = X(:,:,3);
end


function X_obs = remove_fill(X, n_filled, nM, min_months)
% Undo the gap filling: anomaly averaged over the observed months only.
% A filled month has an anomaly of zero, so the filled summer mean is
% sum(observed anomalies)/nM; rescale it to sum(observed anomalies)/n_obs.
% Summers with fewer than min_months observed months become NaN.
    n_obs = nM - n_filled;
    X_obs = X .* nM ./ n_obs;
    X_obs(n_obs < min_months) = NaN;
end


function [R, N] = pairwise_corr(X)
% Pearson r for each pair of columns, using rows with data in both.
% N: number of rows (years) used for each pair.
    nA = size(X, 2);
    R  = eye(nA);
    N  = zeros(nA);
    for a = 1:nA
        for b = a:nA
            ok = ~isnan(X(:,a)) & ~isnan(X(:,b));
            N(a,b) = sum(ok);  N(b,a) = N(a,b);
            if a ~= b
                c = corrcoef(X(ok,a), X(ok,b));
                R(a,b) = c(1,2);  R(b,a) = c(1,2);
            end
        end
    end
end


function print_pair_counts(N, n_filled, airports, nM, min_months)
% Years used for each pair of airports, and how that depends on the rule.
    nA = length(airports);
    fprintf('\nYears used for each pair in the correlation matrix (>= %d of %d months):\n', min_months, nM);
    fprintf('%-6s', ''); fprintf('%6s', airports{:}); fprintf('\n');
    for a = 1:nA
        fprintf('%-6s', airports{a}); fprintf('%6d', N(a,:)); fprintf('\n');
    end
    pairs = triu(true(nA), 1);
    fprintf('Range of years per pair, by minimum months required:\n');
    for m = 1:nM
        v  = double(nM - n_filled >= m);
        Nm = v' * v;
        if m == min_months
            note = '   <-- used';
        else
            note = '';
        end
        fprintf('  >= %d month(s): %d-%d years%s\n', m, min(Nm(pairs)), max(Nm(pairs)), note);
    end
end


function check_day_hours(T, day_cols, hours, ap_col, airports, years, months)
% Compares the ready-made day_* columns with the mean of the single-hour
% columns (x7PST_400, x10PST_400, ...), if the CSV has them. Prints only;
% the analysis always uses day_*.
    names = T.Properties.VariableNames;
    use   = ismember(ap_col, airports) & ismember(T.year, years) & ismember(T.month, months);

    fprintf('\nCheck: is day_* the mean of %s PST?\n', strtrim(sprintf('%d ', hours)));
    for c = 1:3
        suffix = strrep(day_cols{c}, 'day_', '');
        H = [];
        for h = hours
            hit = find(~cellfun(@isempty, regexpi(names, sprintf('^x?0?%dPST_%s$', h, suffix))), 1);
            if isempty(hit)
                fprintf('  %s: not checked, no column for %d PST\n', day_cols{c}, h);
                H = [];
                break
            end
            H = [H, T.(names{hit})]; %#ok<AGROW>
        end
        if isempty(H)
            continue
        end
        day = T.(day_cols{c});
        k   = use & ~isnan(day) & all(~isnan(H), 2);
        d   = abs(day(k) - mean(H(k,:), 2));
        fprintf('  %s: %d months compared, mean difference %.4f, largest %.4f (average value %.4f)\n', ...
            day_cols{c}, sum(k), mean(d), max([d; NaN]), mean(day(k)));
    end
end


function print_fill_report(n_filled, airports, years, nM)
% How many daytime months were missing and filled, per airport.
    nY = length(years);
    fprintf('\nMissing daytime months filled with daytime climatology:\n');
    fprintf('%-8s%10s%10s%14s%14s%14s\n', 'Airport', 'Filled', 'Percent', ...
        'Yrs w/ 1-2', 'Yrs w/ 3+', 'Yrs w/ all');
    for a = 1:length(airports)
        f = n_filled(:,a);
        fprintf('%-8s%10d%9.1f%%%14d%14d%14d\n', airports{a}, sum(f), 100*sum(f)/(nY*nM), ...
            sum(f >= 1 & f <= 2), sum(f >= 3), sum(f == nM));
    end
    fprintf('(out of %d months per airport; "3+" includes "all")\n', nY*nM);

    thin = find(any(n_filled > 0, 2))';
    if ~isempty(thin)
        fprintf('\nMonths filled, by year (years with none are left out):\n%-6s', 'Year');
        fprintf('%6s', airports{:}); fprintf('\n');
        for y = thin
            fprintf('%-6d', years(y)); fprintf('%6d', n_filled(y,:)); fprintf('\n');
        end
    end
end


function print_climatology(clim, airports, months, labels)
% Daytime climatology used for filling and anomalies.
    for c = 1:3
        fprintf('\nDaytime climatology, %s (rows = month):\n%-6s', labels{c}, '');
        fprintf('%8s', airports{:}); fprintf('\n');
        for mi = 1:length(months)
            fprintf('%-6d', months(mi)); fprintf('%8.3f', clim(mi,:,c)); fprintf('\n');
        end
    end
end


function fig = plot_combined(years, stations, height_labels, pcs, fits, ...
                r_vals, p_vals, slopes, expl, C_cells, X_cells, R_cells, fig_width, mode)
% Paper figure, one row per height class: PC time series, station
% correlations and, if R_cells is not empty, the airport x airport matrix.
% mode: 1 for PC1, 2 for PC2 (labels only). Panels are placed by hand,
% Panels are placed in inches. gap_row leaves room for the x labels under every row.

    fs       = 10;     % axis labels, ticks, statistics and key, in points
    fs_title = 10;     % panel titles (bold)
    fs_cell  = 9;      % r values in the matrices
    nS       = length(stations);

    % --- Layout in inches: adjust these to move things ---
    left = 0.56;  gap1 = 0.60;  gap2 = 0.52;  right = 0.05;
    w_mat  = 2.30;                              % matrix width
    row_h  = 1.30;                              % height of every panel
    w_left = 0.61 * (fig_width - left - gap1 - gap2 - right - w_mat);
    w_mid  = 0.39 * (fig_width - left - gap1 - gap2 - right - w_mat);
    bottom = 1.08;  gap_row = 0.63;  top = 0.24;
    fig_h  = bottom + 3*row_h + 2*gap_row + top;
    x_mid  = left + w_left + gap1;
    x_mat  = x_mid + w_mid + gap2;
    show_matrix = ~isempty(R_cells);
    if ~show_matrix
        fig_width = x_mid + w_mid + 0.30;    % same panel sizes, no third column;
                                             % 0.30 in on the right for the titles
    end
    pc_name = sprintf('PC%d', mode);

    fig = figure('Units', 'inches', 'Position', [0.5 0.5 fig_width fig_h], 'Color', 'w');

    bar_colors  = {[0 0 1], [1 1 0],     [1 0 0]};
    edge_colors = {[0 0 1], [0.6 0.6 0], [1 0 0]};

    % Bars start at 0 unless a station correlates negatively
    r_min = min([0, floor(min([C_cells{:}]) * 5) / 5]);
    if r_min < -0.4
        r_ticks = -1:0.5:1;  r_min = -1;
    else
        r_ticks = r_min:0.2:1;
    end

    % Blue-white-red, white at r = 0
    t    = linspace(0, 1, 128)';
    blue = [0.13 0.40 0.67];  red = [0.70 0.09 0.17];
    cmap = [blue + t .* (1 - blue); 1 + t .* (red - 1)];

    for row = 1:3
        y0 = bottom + (3 - row) * (row_h + gap_row);

        % --- Left: PC time series ---
        ax = axes('Units', 'inches', 'Position', [left y0 w_left row_h]);
        plot(years, pcs{row}, 'o-', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6, 'MarkerSize', 3);
        hold on
        plot(years, movmean(pcs{row}, 10), 'r-', 'LineWidth', 1.25);
        plot(years, fits{row}, 'k-', 'LineWidth', 2.25);   % bold linear fit
        hold off
        lo = min(pcs{row});  hi = max(pcs{row});  rng_pc = hi - lo;
        if row == 1
            pad_low = 0.30;      % clear strip for the key
        else
            pad_low = 0.05;
        end
        ylim([lo - pad_low*rng_pc, hi + 0.25*rng_pc])  % headroom for the statistics
        xlim([years(1) - 1, years(end) + 1])
        xticks(years(mod(years, 10) == 0))
        grid on
        set(ax, 'FontSize', fs, 'Box', 'on')
        ylabel([pc_name ' score'], 'FontSize', fs)
        panel_title(sprintf('%s %s (%.1f%% variance)', height_labels{row}, pc_name, expl(row)), fs_title)
        text(0.015, 0.97, sprintf('r = %.2f,  p = %.4f,  slope = %.4f yr^{-1}', ...
             r_vals(row), p_vals(row), slopes(row)), 'Units', 'normalized', ...
             'VerticalAlignment', 'top', 'FontSize', fs, 'FontAngle', 'italic')
        if row == 1
            draw_key(lo - 0.17*rng_pc, fs)
        end

        % --- Middle: correlation of each station with the PC ---
        ax = axes('Units', 'inches', 'Position', [x_mid y0 w_mid row_h]);
        bar(1:nS, C_cells{row}, 'FaceColor', bar_colors{row}, 'EdgeColor', edge_colors{row});
        hold on
        for s = 1:nS
            [~, pv] = corr(X_cells{row}(:, s), pcs{row}, 'Rows', 'complete');
            if pv < 0.05
                plot(s, 1.04, 'r*', 'MarkerSize', 4.5, 'LineWidth', 0.7)
            end
        end
        hold off
        ylim([r_min 1.10])
        yticks(r_ticks)
        xlim([0.4, nS + 0.6])
        xticks(1:nS)
        grid on
        set(ax, 'FontSize', fs, 'Box', 'on')
        ylabel('Correlation (r)', 'FontSize', fs)
        panel_title(sprintf('%s station correlations', height_labels{row}), fs_title)
        xticklabels(stations)
        xtickangle(ax, 45)

        % --- Right: airport x airport correlation matrix ---
        if ~show_matrix
            continue
        end
        ax = axes('Units', 'inches', 'Position', [x_mat y0 w_mat row_h]);
        R  = R_cells{row};
        imagesc(R, [-1 1]);
        colormap(ax, cmap)
        for i = 1:nS
            for j = 1:nS
                if i == j
                    str = '1';
                else
                    str = strrep(sprintf('%.2f', R(i,j)), '0.', '.');
                end
                if abs(R(i,j)) > 0.78
                    tc = 'w';
                else
                    tc = 'k';
                end
                text(j, i, str, 'HorizontalAlignment', 'center', ...
                     'VerticalAlignment', 'middle', 'FontSize', fs_cell, 'Color', tc)
            end
        end
        set(ax, 'XTick', 1:nS, 'YTick', 1:nS, 'YTickLabel', stations, ...
                'FontSize', fs, 'TickLength', [0 0], 'Box', 'on')
        panel_title(sprintf('%s between airports', height_labels{row}), fs_title)
        set(ax, 'XTickLabel', stations)
        xtickangle(ax, 45)
    end

    % Colour bar under the matrices
    if ~show_matrix
        return
    end
    cb = axes('Units', 'inches', 'Position', [x_mat, 0.48, w_mat, 0.09]);
    imagesc([-1 1], [0 1], linspace(-1, 1, 128), [-1 1]);
    colormap(cb, cmap)
    set(cb, 'XLim', [-1 1], 'XTick', -1:0.5:1, 'YTick', [], 'FontSize', fs, 'Box', 'on')
    xlabel(cb, 'Correlation (r)', 'FontSize', fs)
end


function draw_key(y, font_size)
% Line key along height y of the current axes. Edit x_start to shift entries.
    names   = {'Raw data', '10-yr mean', 'Linear fit'};
    styles  = {'o-', 'r-', 'k-'};
    widths  = [0.6 1.25 2.25];
    x_start = [0.03 0.34 0.69];        % fractions of the panel width
    xl = xlim;
    hold on
    for k = 1:3
        x = xl(1) + (x_start(k) + [0 0.055]) * diff(xl);
        h = plot(x, [y y], styles{k}, 'LineWidth', widths(k));
        if k == 1
            set(h, 'Color', [0.5 0.5 0.5], 'MarkerSize', 3)
        end
        text(x(2) + 0.015*diff(xl), y, names{k}, 'FontSize', font_size, ...
             'VerticalAlignment', 'middle')
    end
    hold off
end


function panel_title(str, font_size)
% Bold title close above the current axes (tighter than title()).
    text(0.5, 1.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', font_size, 'FontWeight', 'bold')
end