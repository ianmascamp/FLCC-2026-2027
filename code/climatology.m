%% ============================================================
% SUMMER MONTHLY MEAN CLOUD FRACTION HEATMAPS
% Coastal California Airports — Day, Night, and Climatology
% Source: CLC_monthly CSV + climatology CSV
%
% Produces one combined figure per time period (climatology, daytime,
% nighttime, 7am): mean cloud fraction heatmap on the left, cloud height
% class shares (pies) on the right, one row of pies per airport.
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

csv_path  = fullfile(data_dir, 'CLC_monthly_all_products_1950_2026_04_043026.csv');
clim_path = fullfile(data_dir, 'climatology_24hr_all_airports.csv');

summer_months = 5:9;   % May–Sep
month_names   = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
n_months      = length(summer_months);

% Full 10-station list (used for day + climatology)
ca_airports_all = {'KACV','KOAK','KSFO','KMRY','KVBG','KNTD','KLAX','KLGB','KSAN','KNZY'};

% Nighttime excludes KVBG and KMRY
ca_airports_night = {'KACV','KOAK','KSFO','KNTD','KLAX','KLGB','KSAN','KNZY'};

year_range = 1950:2024;
nYears     = length(year_range);

%% === Load climatology CSV ===

fprintf('Loading climatology CSV...\n');
C = readtable(clim_path);
C.airport = upper(strtrim(C.airport));
month_name_list = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
C.month = cellfun(@(m) find(strcmpi(strtrim(m), month_name_list)), C.month);

%% === Load main CSV ===

fprintf('Loading main CSV...\n');
T = readtable(csv_path);
T.airport = upper(strtrim(T.airport));

%% ============================================================
% BUILD CLIMATOLOGY MONTHLY MEANS from clim CSV
%% ============================================================

function [clim_400, clim_mid, clim_high, clim_sum_400, clim_sum_mid, clim_sum_high] = ...
        build_clim_means(C, ca_airports, summer_months)

    nS    = length(ca_airports);
    nMo   = length(summer_months);
    clim_400  = NaN(nMo, nS);
    clim_mid  = NaN(nMo, nS);
    clim_high = NaN(nMo, nS);

    for a = 1:nS
        ap      = ca_airports{a};
        ap_rows = C(strcmp(C.airport, ap), :);
        for mi = 1:nMo
            mo     = summer_months(mi);
            mo_row = ap_rows(ap_rows.month == mo, :);
            if ~isempty(mo_row)
                h400  = mo_row.h400_full(1)  / 100;
                h1000 = mo_row.h1000_full(1) / 100;
                h2000 = mo_row.h2000_full(1) / 100;
                clim_400(mi, a)  = h400;
                clim_mid(mi, a)  = h1000 - h400;
                clim_high(mi, a) = h2000 - h1000;
            end
        end
    end

    clim_sum_400  = mean(clim_400,  1, 'omitnan');
    clim_sum_mid  = mean(clim_mid,  1, 'omitnan');
    clim_sum_high = mean(clim_high, 1, 'omitnan');
end

%% ============================================================
% BUILD MONTHLY MEANS from main CSV
%% ============================================================

function [mat_400, mat_mid, mat_high] = build_monthly_means(T, cols, ...
        ca_airports, year_range, summer_months)

    nS   = length(ca_airports);
    nMo  = length(summer_months);
    nY   = length(year_range);

    col_400  = cols{1};
    col_1000 = cols{2};
    col_2000 = cols{3};

    raw400  = NaN(nY, nS, nMo);
    raw1000 = NaN(nY, nS, nMo);
    raw2000 = NaN(nY, nS, nMo);

    for a = 1:nS
        ap      = ca_airports{a};
        ap_rows = strcmp(T.airport, ap);

        for y = 1:nY
            yr      = year_range(y);
            yr_rows = ap_rows & (T.year == yr);

            for mi = 1:nMo
                mo      = summer_months(mi);
                mo_rows = yr_rows & (T.month == mo);

                v400  = T{mo_rows, col_400};
                v1000 = T{mo_rows, col_1000};
                v2000 = T{mo_rows, col_2000};

                if any(~isnan(v400));  raw400(y, a, mi)  = mean(v400,  'omitnan') / 100; end
                if any(~isnan(v1000)); raw1000(y, a, mi) = mean(v1000, 'omitnan') / 100; end
                if any(~isnan(v2000)); raw2000(y, a, mi) = mean(v2000, 'omitnan') / 100; end
            end
        end
    end

    m400  = squeeze(mean(raw400,  1, 'omitnan'))';   % [nMo x nS]
    m1000 = squeeze(mean(raw1000, 1, 'omitnan'))';
    m2000 = squeeze(mean(raw2000, 1, 'omitnan'))';

    mat_400  = m400;
    mat_mid  = m1000 - m400;
    mat_high = m2000 - m1000;
end

%% ============================================================
% PLOTTING FUNCTION: heatmap + pies, side by side
%% ============================================================

function draw_combined_figure(mat_400, mat_mid, mat_high, ...
        sum_400, sum_mid, sum_high, ...
        ca_airports, month_names, n_months, plot_title, top_label)

    % top_label (optional): text at the top end of the colorbar
    if nargin < 11; top_label = '0.50+'; end

    nStations = length(ca_airports);
    n_cols    = n_months + 1;
    n_rows    = nStations * 3;

    frac_matrix = NaN(n_rows, n_cols);

    for a = 1:nStations
        a_flipped = nStations - a + 1;
        for h = 1:3
            row_idx = (a-1)*3 + h;
            switch h
                case 1;  mo_vals = mat_400(:, a_flipped)';
                case 2;  mo_vals = mat_mid(:, a_flipped)';
                case 3;  mo_vals = mat_high(:, a_flipped)';
            end
            frac_matrix(row_idx, 1:n_months) = mo_vals;
            switch h
                case 1;  frac_matrix(row_idx, n_cols) = sum_400(a_flipped);
                case 2;  frac_matrix(row_idx, n_cols) = sum_mid(a_flipped);
                case 3;  frac_matrix(row_idx, n_cols) = sum_high(a_flipped);
            end
        end
    end

    bin_edges = 0:0.05:0.5;
    n_bins    = length(bin_edges) - 1;

    % Viridis, sampled at 10 evenly spaced steps (one per bin).
    % Perceptually uniform and colorblind-safe (deuteranopia/protanopia/
    % tritanopia). Lightness rises monotonically (CIE L* ~15 -> 91, about
    % +8 per bin), so dark = low fraction and light = high fraction in B&W.
    viridis10 = [
        0.267, 0.005, 0.329;   % 0.00–0.05
        0.281, 0.156, 0.469;   % 0.05–0.10
        0.245, 0.288, 0.537;   % 0.10–0.15
        0.191, 0.407, 0.556;   % 0.15–0.20
        0.148, 0.512, 0.557;   % 0.20–0.25
        0.120, 0.618, 0.536;   % 0.25–0.30
        0.208, 0.719, 0.473;   % 0.30–0.35
        0.431, 0.808, 0.346;   % 0.35–0.40
        0.710, 0.869, 0.169;   % 0.40–0.45
        0.993, 0.906, 0.144;   % 0.45–0.50+
    ];
    % Bins 1–5 are dark enough for white text; 6–10 take black text
    dark_bins = 1:5;

    binned_matrix = NaN(size(frac_matrix));
    for i = 1:n_rows
        for j = 1:n_cols
            val = frac_matrix(i, j);
            if ~isnan(val)
                val_c   = min(val, 0.5 - 1e-9);
                bin_idx = find(val_c >= bin_edges(1:end-1) & val_c < bin_edges(2:end), 1);
                if ~isempty(bin_idx)
                    binned_matrix(i, j) = bin_idx;
                end
            end
        end
    end

    % --- Layout in pixels: change these to resize ---
    row_px    = 62;    % height of one airport (3 heatmap rows = 1 pie row)
    heat_w    = 440;   % heatmap width
    pie_px    = 62;    % pie column width
    left_px   = 120;   % room for heatmap row labels
    mid_px    = 26;    % space between heatmap and pies
    right_px  = 72;    % room for airport labels
    top_px    = 42;    % room for the title
    bottom_px = 104;   % room for months, colorbar and legend line

    pie_x0 = left_px + heat_w + mid_px;
    body_h = nStations * row_px;
    fig_w  = pie_x0 + n_cols*pie_px + right_px;
    fig_h  = bottom_px + body_h + top_px;

    fig = figure('Position', [60 60 fig_w fig_h]);
    ax_pos = [left_px/fig_w, bottom_px/fig_h, heat_w/fig_w, body_h/fig_h];
    ax = axes('Position', ax_pos);

    set(gcf, 'Color', 'w');
    % Missing data shows as white (marked with a dash below), which can't
    % be confused with any viridis bin in color or in grayscale
    set(gca, 'Color', 'w');

    h_img = imagesc(1:n_cols, 1:n_rows, binned_matrix);
    colormap(ax, viridis10);
    caxis([0.5, n_bins + 0.5]);
    set(gca, 'YDir', 'normal');
    set(h_img, 'AlphaData', ~isnan(binned_matrix));

    % Horizontal colorbar below the month labels, ticks on the bin edges
    cb = colorbar(ax, 'southoutside');
    ax.Position         = ax_pos;   % undo any shrinking done by colorbar()
    cb.Position         = [ax_pos(1), 50/fig_h, ax_pos(3), 14/fig_h];
    cb.Ticks            = 0.5:1:(n_bins + 0.5);
    cb_labels           = arrayfun(@(e) sprintf('%.2f', e), bin_edges, ...
                              'UniformOutput', false);
    cb_labels{end}      = top_label;  % values above 0.50 share the top bin
    cb.TickLabels       = cb_labels;
    cb.FontSize         = 10;
    cb.Label.String     = 'Mean Cloud Fraction';
    cb.Label.FontSize   = 12;
    cb.Label.FontWeight = 'bold';

    xticks(1:n_cols);
    xticklabels([]);
    airport_fontsize = 11;
    height_fontsize  = 8;

    yticks(1:n_rows);
    y_labels = cell(n_rows, 1);
    for a = 1:nStations
        a_flipped = nStations - a + 1;
        rb = (a-1)*3;
        y_labels{rb+1} = sprintf('\\fontsize{%d}Fog', height_fontsize);
        y_labels{rb+2} = sprintf('\\bf\\fontsize{%d}%s\\rm\\fontsize{%d} LLS', ...
                                  airport_fontsize, ca_airports{a_flipped}, height_fontsize);
        y_labels{rb+3} = sprintf('\\fontsize{%d}MLS', height_fontsize);
    end
    yticklabels(y_labels);
    set(gca, 'TickLabelInterpreter', 'tex');
    ylabel('Airport and Height Class', 'FontSize', 10, 'FontWeight', 'bold');

    grid_color = [0.65 0.65 0.65];   % lines between airports and months
    hold on;
    for r = 1:n_rows-1
        if mod(r,3) == 0
            plot([0.5, n_cols+0.5], [r+0.5, r+0.5], '-', 'Color', grid_color, 'LineWidth', 2.5);
        else
            plot([0.5, n_cols+0.5], [r+0.5, r+0.5], '-', ...
                'Color', [0.5 0.5 0.5], 'LineWidth', 0.3);
        end
    end
    for m = 1:n_months
        plot([m+0.5, m+0.5], [0.5, n_rows+0.5], '-', 'Color', grid_color, 'LineWidth', 2.0);
    end
    plot([n_months+0.5, n_months+0.5], [0.5, n_rows+0.5], '-', 'Color', grid_color, 'LineWidth', 3.0);

    % --- Cell value labels (keeps the figure exact in B&W) ---
    for i = 1:n_rows
        for j = 1:n_cols
            v = frac_matrix(i, j);
            if isnan(v)
                text(j, i, '–', 'FontSize', 9, 'Color', [0.4 0.4 0.4], ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
            else
                if ismember(binned_matrix(i, j), dark_bins)
                    tc = 'w';
                else
                    tc = 'k';
                end
                fw = 'normal';
                if j == n_cols; fw = 'bold'; end   % Summer column
                text(j, i, sprintf('%.2f', v), 'FontSize', 9, 'Color', tc, ...
                    'FontWeight', fw, ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
            end
        end
    end
    hold off;

    set(ax, 'FontSize', 12);

    % ---------------- PIES, LABELS AND LEGEND ----------------
    % One transparent axes over the whole figure, in pixel units
    ov = axes('Position', [0 0 1 1], 'Color', 'none', 'Visible', 'off', ...
              'XLim', [0 fig_w], 'YLim', [0 fig_h]);
    hold(ov, 'on');

    % Pie colors: Blue (Fog), Yellow (LLS), Red (MLS)
    pie_colors = [0.2, 0.4, 0.8;
                  1.0, 0.9, 0.0;
                  0.9, 0.2, 0.2];
    pie_r = 0.46 * min(row_px, pie_px);

    for a = 1:nStations
        yc = bottom_px + body_h - (a - 0.5)*row_px;

        % Share of each height class [n_cols x 3]; a month is used only if
        % all three classes have data. Summer = mean of the monthly shares.
        shares = [mat_400(:,a), mat_mid(:,a), mat_high(:,a)];
        shares = shares ./ sum(shares, 2);
        shares(n_cols, :) = mean(shares(1:n_months, :), 1, 'omitnan');

        for m = 1:n_cols
            xc = pie_x0 + (m - 0.5)*pie_px;
            if any(isnan(shares(m,:))); continue; end
            edges = pi/2 + 2*pi*[0, cumsum(shares(m,:))];   % from 12 o'clock
            for h = 1:3
                if shares(m,h) <= 0; continue; end
                th = linspace(edges(h), edges(h+1), 80);
                patch(ov, [xc, xc + pie_r*cos(th)], [yc, yc + pie_r*sin(th)], ...
                    pie_colors(h,:), 'EdgeColor', 'k', 'LineWidth', 0.5);
            end
        end

        text(ov, pie_x0 + n_cols*pie_px + 8, yc, ca_airports{a}, ...
            'FontSize', 12, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end

    % Grid lines between pies
    for a = 1:nStations-1
        yl = bottom_px + a*row_px;
        plot(ov, pie_x0 + [0, n_cols*pie_px], [yl yl], '-', ...
            'Color', [0.3 0.3 0.3], 'LineWidth', 1);
    end
    for m = 1:n_cols-1
        xl = pie_x0 + m*pie_px;
        plot(ov, [xl xl], bottom_px + [0, body_h], '-', ...
            'Color', [0.3 0.3 0.3], 'LineWidth', 1);
    end

    % Month labels under both halves
    col_labels = [month_names, {'Summer'}];
    for m = 1:n_cols
        fw = 'normal';
        if m == n_cols; fw = 'bold'; end
        x_both = [left_px + (m-0.5)*heat_w/n_cols, pie_x0 + (m-0.5)*pie_px];
        for x = x_both
            text(ov, x, bottom_px - 6, col_labels{m}, 'FontSize', 12, ...
                'FontWeight', fw, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'top');
        end
    end

    % Height class legend: one line under the pies, in the pie colors
    legend_str = ['\bf\color{black}Cloud height classes:  ' ...
                  '\color[rgb]{0.2,0.4,0.8}Fog\color{black},  ' ...
                  '\color[rgb]{1.0,0.9,0.0}LLS\color{black},  ' ...
                  '\color[rgb]{0.9,0.2,0.2}MLS'];
    text(ov, pie_x0 + n_cols*pie_px/2, 57, legend_str, 'Interpreter', 'tex', ...
        'FontSize', 13, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');

    % Title centered over the whole figure
    text(ov, fig_w/2, fig_h - top_px/2, plot_title, 'FontSize', 14, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');
    hold(ov, 'off');

    % To save a clean, high-resolution copy instead of a screenshot:
    % exportgraphics(fig, fullfile(out_dir, [strrep(plot_title, ' ', '_') '.png']), 'Resolution', 300);
end

%% ============================================================
% COMPUTE ALL MEANS
%% ============================================================

% --- Climatology (all 10 airports) ---
[clim_400_all, clim_mid_all, clim_high_all, ...
 clim_sum_400_all, clim_sum_mid_all, clim_sum_high_all] = ...
    build_clim_means(C, ca_airports_all, summer_months);

% --- Climatology (8 night airports) ---
[clim_400_night, clim_mid_night, clim_high_night, ...
 clim_sum_400_night, clim_sum_mid_night, clim_sum_high_night] = ...
    build_clim_means(C, ca_airports_night, summer_months);

% --- Daytime (all 10) ---
fprintf('Building daytime monthly means...\n');
[day_400, day_mid, day_high] = build_monthly_means(T, ...
    {'day_400','day_1000','day_2000'}, ca_airports_all, year_range, summer_months);

% --- Nighttime (8, no KVBG/KMRY) ---
fprintf('Building nighttime monthly means...\n');
[night_400, night_mid, night_high] = build_monthly_means(T, ...
    {'night_400','night_1000','night_2000'}, ca_airports_night, year_range, summer_months);

% --- 7am (all 10 airports) ---
fprintf('Building 7am monthly means...\n');
[am7_400, am7_mid, am7_high] = build_monthly_means(T, ...
    {'x7PST_400','x7PST_1000','x7PST_2000'}, ca_airports_all, year_range, summer_months);

%% ============================================================
% COMBINED FIGURES
%% ============================================================

% Climatology
draw_combined_figure( ...
    clim_400_all, clim_mid_all, clim_high_all, ...
    clim_sum_400_all, clim_sum_mid_all, clim_sum_high_all, ...
    ca_airports_all, month_names, n_months, ...
    'Climatology (24-hr) Summer Cloud Fraction and Height Classes');

% Daytime
draw_combined_figure( ...
    day_400, day_mid, day_high, ...
    mean(day_400,1,'omitnan'), mean(day_mid,1,'omitnan'), mean(day_high,1,'omitnan'), ...
    ca_airports_all, month_names, n_months, ...
    'Daytime Summer Cloud Fraction and Height Classes (1950–2024)', ...
    '0.50');   % no daytime value exceeds 0.50, so no "+"

% Nighttime (8 airports)
draw_combined_figure( ...
    night_400, night_mid, night_high, ...
    mean(night_400,1,'omitnan'), mean(night_mid,1,'omitnan'), mean(night_high,1,'omitnan'), ...
    ca_airports_night, month_names, n_months, ...
    'Nighttime Summer Cloud Fraction and Height Classes (1950–2024)');

% 7am
draw_combined_figure( ...
    am7_400, am7_mid, am7_high, ...
    mean(am7_400,1,'omitnan'), mean(am7_mid,1,'omitnan'), mean(am7_high,1,'omitnan'), ...
    ca_airports_all, month_names, n_months, ...
    '7am (PST) Summer Cloud Fraction and Height Classes (1950–2024)');

fprintf('\n=== All plots complete ===\n');