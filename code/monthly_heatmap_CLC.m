%% Figure 3 and Figure S11: airport FLCC trend signal-to-noise ratios (SNR)
% (a) SNR of summer-mean (May-Sep) trends in 30-year moving windows
% (b) SNR of monthly and summer-mean trends over the full record, 1950-2025
%
% SNR = (OLS slope / SD of the residuals from that fit) x T, where
% T = 30 yr for the moving windows and 76 yr for the full record.
% Colored cells are significant (p < 0.05); dots are not significant.
%
%   Figure 3   = daytime (07, 10, 13, 16 PST observations)
%   Figure S11 = 7 AM PST only (for comparison with Williams et al., 2015)
%
% Input : data/CLC_monthly_all_products_1950_2026_04_043026.csv
% Output: output/Fig3_trend_SNR_daytime.png
%         output/FigS11_trend_SNR_7am.png
% Needs the Statistics and Machine Learning Toolbox (corr).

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

%% ========== SETTINGS ==========

csv_path = fullfile(data_dir, 'CLC_monthly_all_products_1950_2026_04_043026.csv');

airport_codes = {'KACV', 'KOAK', 'KSFO', 'KMRY', ...
                 'KVBG', 'KNTD', 'KLAX', 'KLGB', 'KSAN', 'KNZY'};
n_airports    = numel(airport_codes);
year_range    = 1950:2025;
summer_months = 5:9;
month_labels  = {'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Summer'};

% The CSV columns are cumulative (all cloud at or below 400, 1000, 2000 m).
% MATLAB renames columns that start with a digit: '7PST_400' -> 'x7PST_400'.
periods(1).label = 'Daytime';
periods(1).cols  = {'day_400', 'day_1000', 'day_2000'};
periods(1).file  = 'Fig3_trend_SNR_daytime.png';

periods(2).label = '7 AM (PST)';
periods(2).cols  = {'x7PST_400', 'x7PST_1000', 'x7PST_2000'};
periods(2).file  = 'FigS11_trend_SNR_7am.png';

win_len      = 30;     % moving-window length (yr)
min_years_30 = 24;     % valid years needed in a 30-yr window
min_years_76 = 50;     % valid years needed over the full record
min_months   = 3;      % valid months needed for a May-Sep mean

start_years = year_range(1):(year_range(end) - win_len + 1);
xlab30 = arrayfun(@(y) sprintf('%d\x2013%d', y, y + win_len - 1), ...
    start_years, 'UniformOutput', false);
xlab30(2:2:end) = {''};        % label every other window

% Color bins. Values between the negative and positive bins are not drawn.
neg_edges_30 = [-3.3 -2.9 -2.5 -2.1 -1.7 -1.3];   % 30-yr panel
pos_edges_30 = [ 1.3  1.7  2.1  2.5];
neg_edges_76 = -2.8 : 0.4 : -0.8;                 % full-record panel
pos_edges_76 =  0.8 : 0.4 :  1.6;
cmap_30 = make_snr_cmap(neg_edges_30, pos_edges_30);
cmap_76 = make_snr_cmap(neg_edges_76, pos_edges_76);

% Layout (normalized figure units), left to right:
% 30-yr legend | 30-yr panel | full-record panel | full-record legend
lay.bot  = 0.14;   lay.hgt  = 0.78;
lay.xl30 = 0.008;  lay.wl30 = 0.120;
lay.x30  = 0.200;  lay.w30  = 0.455;
lay.x76  = lay.x30 + lay.w30 + 0.015;
lay.w76  = 0.026 * numel(month_labels);
lay.xl76 = lay.x76 + lay.w76 + 0.040;
lay.wl76 = 0.120;
sep_col  = 5.5;    % dashed line before the Summer column

%% ========== LOAD CSV ==========

fprintf('Loading CSV...\n');
T = readtable(csv_path);
T.airport = upper(strtrim(T.airport));

%% ========== ONE FIGURE PER TIME PERIOD ==========

for p = 1:numel(periods)
    fprintf('\n=== %s ===\n', periods(p).label);
    cols = periods(p).cols;

    % (a) 30-yr moving windows of the summer mean
    hc_summer = summer_height_classes(T, cols, airport_codes, year_range, ...
        summer_months, min_months);
    [norm30, insig30] = window_snr(hc_summer, start_years, win_len, ...
        year_range, min_years_30);

    % (b) full record, each month and the summer mean
    hc_monthly = monthly_height_classes(T, cols, airport_codes, year_range, ...
        summer_months, min_months);
    [norm76, insig76] = full_record_snr(hc_monthly, year_range, min_years_76);

    print_significant(norm76, airport_codes, month_labels);

    % ---------- Figure ----------
    fig = figure('Position', [40 80 1900 950], 'Color', 'w');

    ax30 = axes(fig, 'Position', [lay.x30 lay.bot lay.w30 lay.hgt]);
    draw_snr_axes(ax30, norm30, insig30, neg_edges_30, pos_edges_30, cmap_30, ...
        xlab30, n_airports, 16, []);
    set(ax30, 'FontSize', 10);
    xtickangle(ax30, 90);
    set_airport_ylabels(ax30, airport_codes, false);
    xlabel(ax30, '30-Year Window', 'FontSize', 12);
    ylabel(ax30, 'Airport and Height Class', 'FontSize', 11);
    title(ax30, sprintf('%s – 30-yr running windows (Summer mean)\nSNR over %d yr, Detrended SD', ...
        periods(p).label, win_len), 'FontSize', 13);
    panel_letter(ax30, 'a');

    lax30 = axes(fig, 'Position', [lay.xl30 lay.bot lay.wl30 lay.hgt]);
    draw_snr_legend(lax30, neg_edges_30, pos_edges_30, cmap_30, ...
        '30-yr SNR', sprintf('(SD / %d yr)', win_len), true);

    ax76 = axes(fig, 'Position', [lay.x76 lay.bot lay.w76 lay.hgt]);
    draw_snr_axes(ax76, norm76, insig76, neg_edges_76, pos_edges_76, cmap_76, ...
        month_labels, n_airports, 22, sep_col);
    set(ax76, 'FontSize', 10);
    xtickangle(ax76, 90);
    set_airport_ylabels(ax76, airport_codes, true);
    title(ax76, sprintf('Full record\n%d–%d (%d yr), Detrended SD', ...
        year_range(1), year_range(end), numel(year_range)), 'FontSize', 13);
    panel_letter(ax76, 'b');

    lax76 = axes(fig, 'Position', [lay.xl76 lay.bot lay.wl76 lay.hgt]);
    draw_snr_legend(lax76, neg_edges_76, pos_edges_76, cmap_76, ...
        sprintf('%d-yr SNR', numel(year_range)), ...
        sprintf('(SD / %d yr)', numel(year_range)), false);

    % Significant values outside the legend range are drawn in the nearest bin
    [lo30, hi30, in30] = count_out_of_range(norm30, neg_edges_30, pos_edges_30);
    [lo76, hi76, in76] = count_out_of_range(norm76, neg_edges_76, pos_edges_76);
    fprintf('  Cells drawn in nearest bin — 30-yr: %d below, %d above, %d in centre gap | full record: %d, %d, %d\n', ...
        lo30, hi30, in30, lo76, hi76, in76);

    exportgraphics(fig, fullfile(out_dir, periods(p).file), 'Resolution', 300);
    fprintf('  Saved %s\n', periods(p).file);
end

fprintf('\n=== Done ===\n');


%% ========================================================================
%  HELPER FUNCTIONS
%  Rows of every SNR matrix: three per airport, MLS on top, Fog at bottom.
%% ========================================================================

function hc = summer_height_classes(T, cols, airport_codes, year_range, ...
        summer_months, min_months)
    % May-Sep mean of each cumulative level, then differenced into the three
    % height classes: hc{1} = <400 m, hc{2} = 400-1000 m, hc{3} = 1000-2000 m.
    % Each is [n_years x n_airports]; years with < min_months months are NaN.
    n_years = numel(year_range);
    n_ap    = numel(airport_codes);
    cum     = cell(3, 1);
    for h = 1:3
        S = NaN(n_years, n_ap);
        for a = 1:n_ap
            summer_rows = strcmp(T.airport, airport_codes{a}) & ...
                ismember(T.month, summer_months);
            for y = 1:n_years
                vals = T{summer_rows & T.year == year_range(y), cols{h}};
                vals = vals(~isnan(vals));
                if numel(vals) >= min_months
                    S(y, a) = mean(vals);
                end
            end
        end
        cum{h} = S;
    end
    hc = {cum{1}; cum{2} - cum{1}; cum{3} - cum{2}};
end


function hc = monthly_height_classes(T, cols, airport_codes, year_range, ...
        summer_months, min_months)
    % Like summer_height_classes, but [n_years x n_airports x 6]:
    % columns 1-5 are May-Sep, column 6 is the May-Sep mean.
    n_years = numel(year_range);
    n_ap    = numel(airport_codes);
    n_m     = numel(summer_months);
    cum     = cell(3, 1);
    for h = 1:3
        M = NaN(n_years, n_ap, n_m + 1);
        for a = 1:n_ap
            ap_rows = strcmp(T.airport, airport_codes{a});
            for mi = 1:n_m
                mo_rows = ap_rows & T.month == summer_months(mi);
                for y = 1:n_years
                    vals = T{mo_rows & T.year == year_range(y), cols{h}};
                    vals = vals(~isnan(vals));
                    if ~isempty(vals)
                        M(y, a, mi) = mean(vals);
                    end
                end
            end
            M(:, a, n_m + 1) = mean(M(:, a, 1:n_m), 3, 'omitnan');
            M(sum(~isnan(M(:, a, 1:n_m)), 3) < min_months, a, n_m + 1) = NaN;
        end
        cum{h} = M;
    end
    hc = {cum{1}; cum{2} - cum{1}; cum{3} - cum{2}};
end


function [norm_mat, insig_mat] = window_snr(hc, start_years, win_len, ...
        year_range, min_years)
    % SNR of the summer-mean trend in each 30-yr window.
    % Significant values go in norm_mat, the rest in insig_mat.
    n_ap      = size(hc{1}, 2);
    norm_mat  = NaN(n_ap * 3, numel(start_years));
    insig_mat = NaN(n_ap * 3, numel(start_years));
    for h = 1:3
        for j = 1:n_ap
            row = (j-1)*3 + (4 - h);
            for w = 1:numel(start_years)
                in_win = year_range >= start_years(w) & ...
                         year_range <= start_years(w) + win_len - 1;
                [nt, pval] = snr_fit(year_range(in_win), hc{h}(in_win, j), ...
                    win_len, min_years);
                if ~isnan(nt)
                    if pval < 0.05, norm_mat(row, w) = nt;
                    else,           insig_mat(row, w) = nt;
                    end
                end
            end
        end
    end
end


function [norm_mat, insig_mat] = full_record_snr(hc, year_range, min_years)
    % SNR of the full-record trend for each month and the summer mean.
    [~, n_ap, n_c] = size(hc{1});
    norm_mat  = NaN(n_ap * 3, n_c);
    insig_mat = NaN(n_ap * 3, n_c);
    for h = 1:3
        for j = 1:n_ap
            row = (j-1)*3 + (4 - h);
            for c = 1:n_c
                [nt, pval] = snr_fit(year_range, hc{h}(:, j, c), ...
                    numel(year_range), min_years);
                if ~isnan(nt)
                    if pval < 0.05, norm_mat(row, c) = nt;
                    else,           insig_mat(row, c) = nt;
                    end
                end
            end
        end
    end
end


function [nt, pval] = snr_fit(x, ts, time_scale, min_years)
    % OLS slope divided by the SD of its residuals, times time_scale.
    % pval is the Pearson correlation p-value. NaN if too few valid years.
    nt = NaN;  pval = NaN;
    ok = ~isnan(ts(:));
    if sum(ok) < min_years, return; end
    x  = x(:);  x = x(ok);
    ts = ts(:); ts = ts(ok);
    [~, pval] = corr(x, ts);
    p_fit     = polyfit(x, ts, 1);
    sd_resid  = std(ts - polyval(p_fit, x));
    if sd_resid > 0
        nt = (p_fit(1) / sd_resid) * time_scale;
    end
end


function print_significant(norm_mat, airport_codes, col_labels)
    % Lists the significant full-record trends.
    hc_names = {'MLS', 'LLS', 'Fog'};          % row order within each airport
    fprintf('  Significant full-record trends (p < 0.05):\n');
    for c = 1:numel(col_labels)
        [rows] = find(~isnan(norm_mat(:, c)));
        for r = rows'
            j = ceil(r / 3);
            fprintf('    %-6s %s %-3s SNR = %6.2f\n', col_labels{c}, ...
                airport_codes{j}, hc_names{r - (j-1)*3}, norm_mat(r, c));
        end
    end
end


function cmap = make_snr_cmap(neg_edges, pos_edges)
    % Reds for negative bins (most negative darkest), blues for positive.
    n_neg = numel(neg_edges) - 1;
    n_pos = numel(pos_edges) - 1;
    cmap  = zeros(n_neg + n_pos, 3);
    for i = 1:n_neg
        intensity = 0.2 + 0.8 * ((n_neg - i + 1) / n_neg);
        cmap(n_neg - i + 1, :) = [1, 1-intensity, 1-intensity];
    end
    for i = 1:n_pos
        intensity = 0.2 + 0.8 * (i / n_neg);
        cmap(n_neg + i, :) = [1-intensity, 1-intensity, 1];
    end
end


function panel_letter(ax, letter)
    text(ax, -0.01, 1.045, letter, 'Units', 'normalized', 'FontSize', 18, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom');
end


function draw_snr_axes(ax, norm_mat, insig_mat, neg_edges, pos_edges, cmap, ...
        xlabels, n_airports, dot_size, sep_col)
    % One SNR heatmap: colored cells = significant, dots = not significant.
    [n_rows, n_c] = size(norm_mat);
    rgb = ones(n_rows, n_c, 3);
    for r = 1:n_rows
        for c = 1:n_c
            nt = norm_mat(r, c);
            if isnan(nt); continue; end
            rgb(r, c, :) = cmap(snr_bin(nt, neg_edges, pos_edges), :);
        end
    end

    image(ax, rgb);
    set(ax, 'YDir', 'reverse');
    hold(ax, 'on');
    for j = 1:n_airports-1
        plot(ax, [0.5 n_c+0.5], [j*3+0.5 j*3+0.5], 'k-', 'LineWidth', 1.5);
    end
    if ~isempty(sep_col)
        plot(ax, [sep_col sep_col], [0.5 n_rows+0.5], 'k--', 'LineWidth', 1.2);
    end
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


function set_airport_ylabels(ax, airport_codes, codes_only)
    % Height-class labels (MLS / LLS / Fog) with the airport code, or airport
    % codes alone on the right-hand side when codes_only is true.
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


function b = snr_bin(nt, neg_edges, pos_edges)
    % Colormap index for a significant SNR value. Values outside the legend
    % range go in the nearest bin, so a significant trend is never blank.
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


function [n_lo, n_hi, n_gap] = count_out_of_range(m, neg_edges, pos_edges)
    n_lo  = sum(m(:) < neg_edges(1));
    n_hi  = sum(m(:) >= pos_edges(end));
    n_gap = sum(m(:) >= neg_edges(end) & m(:) < pos_edges(1));
end


function draw_snr_legend(lax, neg_edges, pos_edges, cmap, title_str, sub_str, show_hc_key)
    % Legend panel: title, color boxes, dot key, and (optionally) height key.
    fs_label = 14;
    fs_title = 15;
    fs_note  = 13;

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

    row = 0.036;
    y_dots = row/2;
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