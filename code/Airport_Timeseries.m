%% Airport Cloud Cover Time Series
% Produces 9 figures, each with 10 subplots (one per airport):
%   1-6: combined <=2000m (fog + LLS + MLS): May, June, July, August,
%        September, and the summer (May-Sep) mean
%   7-9: summer mean for each height class: <400m, 400-1000m, 1000-2000m
%
% Reads the raw monthly CSV directly; no .mat file is needed.
% The CSV columns are cumulative (all cloud at or below 400, 1000, 2000m):
%   <400m      = *_400
%   400-1000m  = *_1000 - *_400
%   1000-2000m = *_2000 - *_1000
%   <=2000m    = *_2000

clear; clc;

%% ========== USER-ADJUSTABLE SETTINGS ==========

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

time_period = 'day';         % 'day', 'night', '7PST' or '19PST'

year_range    = 1950:2025;
summer_months = 5:9;         % May-Sep
month_names   = {'May', 'June', 'July', 'August', 'September'};   % one per summer month

min_summer_months = 1;       % months a year needs to get a summer mean

% The 10 airports to plot, in subplot order
airport_codes_target = { 'KACV', 'KOAK', 'KSFO', 'KMRY', ...
                          'KVBG', 'KNTD', 'KLAX', 'KLGB', 'KSAN', 'KNZY'};

subplot_rows = 5;     % rows in subplot grid
subplot_cols = 2;     % cols in subplot grid  (rows*cols must be >= n_airports_target)

add_trend_line   = true;     % overlay linear least-squares trend line
fixed_ylim       = false;    % set true to force same y-limits across all subplots in a figure
manual_ylim      = [0 60];   % used only if fixed_ylim = true

line_color   = [0 0.4470 0.7410];  % MATLAB default blue
trend_color  = [0.85 0.1 0.1];      % red trend line

%% ========== LOAD RAW CSV ==========

switch time_period
    case 'day',   col_prefix = 'day';          period_label = 'Daytime';
    case 'night', col_prefix = 'night';        period_label = 'Nighttime';
    case '7PST',  col_prefix = 'x7PST';     period_label = '7 AM PST';
    case '19PST', col_prefix = 'x19PST';    period_label = '7 PM PST';
    otherwise,    error('Unknown time_period: %s', time_period);
end

fprintf('Loading CSV...\n');
T = readtable(csv_path);
csv_airports = upper(strtrim(T.airport));

%% ========== BUILD MONTHLY SERIES ==========

n_airports_target = length(airport_codes_target);
nYears            = length(year_range);
n_summer          = length(summer_months);

% cum_data: [nYears x n_airports_target x n_summer x 3], cumulative levels
levels   = [400, 1000, 2000];
cum_data = NaN(nYears, n_airports_target, n_summer, 3);

for j = 1:n_airports_target
    airport = airport_codes_target{j};

    % KMRY has no nighttime values in the CSV, so use its 7 PM columns
    prefix = col_prefix;
    if strcmp(time_period, 'night') && strcmp(airport, 'KMRY')
        prefix = 'x19PST';
    end

    in_airport = strcmp(csv_airports, airport);
    if ~any(in_airport)
        warning('Airport %s not found in the CSV.', airport);
    end

    for h = 1:3
        vals = T.(sprintf('%s_%d', prefix, levels(h)));
        for m = 1:n_summer
            rows = find(in_airport & T.month == summer_months(m));
            [found, y_idx] = ismember(T.year(rows), year_range);
            cum_data(y_idx(found), j, m, h) = vals(rows(found));
        end
    end
end

% If the CSV stores fractions (0-1), convert to percent to match the labels
if max(cum_data(:)) <= 1
    cum_data = cum_data * 100;
    fprintf('Values look like fractions (0-1); converted to percent.\n');
end

% Monthly series: combined <=2000m, then the three separate height classes
combined   = cum_data(:, :, :, 3);
class_data = {cum_data(:, :, :, 1), ...
              cum_data(:, :, :, 2) - cum_data(:, :, :, 1), ...
              cum_data(:, :, :, 3) - cum_data(:, :, :, 2)};
class_labels = {'<400m', '400-1000m', '1000-2000m'};

%% ========== LIST OF FIGURES TO DRAW ==========
% One entry per figure: data [nYears x n_airports_target], period, height class

fig_data = {};  fig_period = {};  fig_class = {};

for m = 1:n_summer                                   % combined, each month
    fig_data{end+1}   = combined(:, :, m);
    fig_period{end+1} = month_names{m};
    fig_class{end+1}  = '\leq2000m (Combined)';
end

fig_data{end+1}   = summer_average(combined, min_summer_months);   % combined, summer
fig_period{end+1} = 'Summer';
fig_class{end+1}  = '\leq2000m (Combined)';

for h = 1:3                                          % each height class, summer
    fig_data{end+1}   = summer_average(class_data{h}, min_summer_months);
    fig_period{end+1} = 'Summer';
    fig_class{end+1}  = class_labels{h};
end

n_figures      = length(fig_data);
n_valid_months = sum(~isnan(combined), 3);

% Report gaps
fprintf('\nMissing May-Sep months (%s, of %d):\n', period_label, nYears * n_summer);
for j = 1:n_airports_target
    fprintf('  %s: %d\n', airport_codes_target{j}, ...
        nYears * n_summer - sum(n_valid_months(:, j)));
end

%% ========== DRAW FIGURES ==========

for f = 1:n_figures

    figure('Position', [50 50 1300 1500], 'Color', 'w');

    for j = 1:n_airports_target

        airport = airport_codes_target{j};
        ts = fig_data{f}(:, j);

        subplot(subplot_rows, subplot_cols, j);
        hold on;

        if all(isnan(ts))
            % No data for this airport — leave blank panel
            axis off;
            title(sprintf('%s (no data)', airport), 'FontSize', 10);
            continue;
        end

        % Plot the time series
        plot(year_range, ts, '-o', 'Color', line_color, ...
            'MarkerFaceColor', line_color, 'MarkerSize', 3, 'LineWidth', 1.3);

        % Optional trend line (least-squares fit, ignoring NaNs)
        if add_trend_line
            valid_mask = ~isnan(ts);
            n_valid = sum(valid_mask);
            if n_valid >= 2
                x_valid = year_range(valid_mask)';
                y_valid = ts(valid_mask);
                p = polyfit(x_valid, y_valid, 1);
                y_fit = polyval(p, year_range);
                plot(year_range, y_fit, '-', 'Color', trend_color, 'LineWidth', 1.8);

                [r, pval] = corr(x_valid, y_valid);
                title(sprintf('%s (slope=%.3f%%/yr, p=%.3f)', airport, p(1), pval), ...
                    'FontSize', 10);
            else
                title(airport, 'FontSize', 10);
            end
        else
            title(airport, 'FontSize', 10);
        end

        hold off;
        grid on;
        xlim([min(year_range) max(year_range)]);
        if fixed_ylim
            ylim(manual_ylim);
        end

        if j > (subplot_rows-1)*subplot_cols
            xlabel('Year', 'FontSize', 9);
        end
        if mod(j, subplot_cols) == 1
            ylabel('Cloud Cover (%)', 'FontSize', 9);
        end
        set(gca, 'FontSize', 8);
    end

    sgtitle(sprintf('%s %s Cloud Cover Time Series by Airport — Height Class: %s', ...
        fig_period{f}, period_label, fig_class{f}), 'FontSize', 15, 'FontWeight', 'bold');

end

fprintf('\n=== Generated %d figures, %d subplots each ===\n', n_figures, n_airports_target);

%% ========== LOCAL FUNCTION ==========

function avg = summer_average(monthly, min_months)
% Mean over months (3rd dimension), skipping missing months. Years with
% fewer than min_months valid months are left as NaN.
    avg = mean(monthly, 3, 'omitnan');
    avg(sum(~isnan(monthly), 3) < min_months) = NaN;
end