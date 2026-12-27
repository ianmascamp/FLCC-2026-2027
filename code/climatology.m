% Figure 1: summer fog and low cloud at the 10 coastal airports.
% (a) map of the stations, (b) heatmap of mean cloud fraction for fog, LLS
% and MLS at each airport for May-Sep and the summer mean, and (c) pies
% showing how the cloud splits between the three height classes.
%
% Draws four versions: 24-hr climatology, daytime, nighttime and 7 am.
% The daytime one is Figure 1 in the paper. The nighttime one leaves out
% KVBG and KMRY (no night obs).
%
% The map uses the Mapping Toolbox's built-in coastlines and state
% outlines, so nothing needs downloading.

clear; clc;

%% Settings

% Paths are relative to the repo folder, so nothing needs editing.
this_dir  = fileparts(mfilename('fullpath'));
if isempty(this_dir), this_dir = pwd; end   % empty if you run one section at a time
repo_root = fileparts(this_dir);
data_dir  = fullfile(repo_root, 'data');
out_dir   = fullfile(repo_root, 'output');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

csv_path  = fullfile(data_dir, 'CLC_monthly_all_products_1950_2026_04_043026.csv');
clim_path = fullfile(data_dir, 'climatology_24hr_all_airports.csv');

summer_months = 5:9;   % May-Sep
month_names   = {'May', 'Jun', 'Jul', 'Aug', 'Sep'};
n_months      = length(summer_months);

% Full 10-station list (used for day + climatology)
ca_airports_all = {'KACV','KOAK','KSFO','KMRY','KVBG','KNTD','KLAX','KLGB','KSAN','KNZY'};

% Nighttime excludes KVBG and KMRY
ca_airports_night = {'KACV','KOAK','KSFO','KNTD','KLAX','KLGB','KSAN','KNZY'};

year_range = 1950:2025;
nYears     = length(year_range);

%% Load climatology CSV

fprintf('Loading climatology CSV...\n');
C = readtable(clim_path);
C.airport = upper(strtrim(C.airport));
month_name_list = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
C.month = cellfun(@(m) find(strcmpi(strtrim(m), month_name_list)), C.month);

%% Load main CSV

fprintf('Loading main CSV...\n');
T = readtable(csv_path);
T.airport = upper(strtrim(T.airport));

%% Build climatology monthly means from clim CSV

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

%% Build monthly means from main CSV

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

%% Plotting function: map, heatmap and pies side by side

function draw_combined_figure(mat_400, mat_mid, mat_high, ...
        sum_400, sum_mid, sum_high, ...
        ca_airports, month_names, n_months, plot_title, top_label, stn)

    % top_label is the text at the top end of the colorbar, and stn holds
    % each station's code, lat and lon for the map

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

    % Viridis, 10 colors (one per bin). It's colorblind-safe and still
    % works in black and white: dark = low fraction, light = high.
    viridis10 = [
        0.267, 0.005, 0.329;   % 0.00-0.05
        0.281, 0.156, 0.469;   % 0.05-0.10
        0.245, 0.288, 0.537;   % 0.10-0.15
        0.191, 0.407, 0.556;   % 0.15-0.20
        0.148, 0.512, 0.557;   % 0.20-0.25
        0.120, 0.618, 0.536;   % 0.25-0.30
        0.208, 0.719, 0.473;   % 0.30-0.35
        0.431, 0.808, 0.346;   % 0.35-0.40
        0.710, 0.869, 0.169;   % 0.40-0.45
        0.993, 0.906, 0.144;   % 0.45-0.50+
    ];
    % Bins 1-5 are dark enough for white text; 6-10 take black text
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

    % Layout in pixels: change these to resize
    row_px    = 62;    % height of one airport (3 heatmap rows = 1 pie row)
    map_x0    = 40;    % room for latitude labels
    map_w     = 220;   % map width
    heat_w    = 370;   % heatmap width
    pie_px    = 58;    % pie column width
    label_px  = 98;    % room for heatmap row labels
    mid_px    = 26;    % space between heatmap and pies
    right_px  = 72;    % room for airport labels
    top_px    = 30;    % room for the panel letters
    bottom_px = 104;   % room for months, colorbar and legend line

    left_px = map_x0 + map_w + label_px;   % left edge of heatmap
    pie_x0 = left_px + heat_w + mid_px;
    body_h = nStations * row_px;
    fig_w  = pie_x0 + n_cols*pie_px + right_px;
    fig_h  = bottom_px + body_h + top_px;

    fig = figure('Position', [60 60 fig_w fig_h]);
    map_ax = axes('Position', [map_x0/fig_w, bottom_px/fig_h, map_w/fig_w, body_h/fig_h]);
    draw_station_map(map_ax, stn, ca_airports, map_w, body_h);
    ax_pos = [left_px/fig_w, bottom_px/fig_h, heat_w/fig_w, body_h/fig_h];
    ax = axes('Position', ax_pos);

    set(gcf, 'Color', 'w');
    % Missing data shows as white with a dash, which can't be mistaken
    % for any of the viridis colors
    set(gca, 'Color', 'w');

    h_img = imagesc(1:n_cols, 1:n_rows, binned_matrix);
    colormap(ax, viridis10);
    caxis([0.5, n_bins + 0.5]);
    set(gca, 'YDir', 'normal');
    set(h_img, 'AlphaData', ~isnan(binned_matrix));

    % Horizontal colorbar below the month labels, ticks on the bin edges
    cb = colorbar(ax, 'southoutside');
    ax.Position         = ax_pos;   % undo any shrinking done by colorbar()
    cb.Position         = [ax_pos(1), 55/fig_h, ax_pos(3), 14/fig_h];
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

    % Cell value labels (keeps the figure exact in B&W)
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

    % Pies, labels and legend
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

    % Height class legend: one line under the pies. Fog, LLS and MLS are in
    % the pie colors with a thin black outline, since the yellow is hard to
    % read on white. MATLAB text has no outline option, so each word is drawn
    % in black at small offsets all around and then in color on top.
    leg_txt   = {'Cloud height classes:', 'Fog', ',', 'LLS', ',', 'MLS'};
    leg_col   = {[0 0 0], pie_colors(1,:), [0 0 0], pie_colors(2,:), [0 0 0], pie_colors(3,:)};
    leg_gap   = [10 0 10 0 10 0];     % pixels after each piece
    outlined  = [false true false true false true];
    leg_y     = 62;
    leg_fs    = 12;
    stroke    = 0.4;                  % outline thickness, in pixels
    w = zeros(1, numel(leg_txt));     % measure each piece so the line can be centered
    for k = 1:numel(leg_txt)
        h = text(ov, 0, leg_y, leg_txt{k}, 'FontSize', leg_fs, 'FontWeight', 'bold', ...
            'Interpreter', 'none');
        w(k) = h.Extent(3);
        delete(h);
    end
    x = pie_x0 + n_cols*pie_px/2 - (sum(w) + sum(leg_gap))/2;
    ang = (0:7) * pi/4;
    for k = 1:numel(leg_txt)
        if outlined(k)
            for a = ang
                text(ov, x + stroke*cos(a), leg_y + stroke*sin(a), leg_txt{k}, ...
                    'FontSize', leg_fs, 'FontWeight', 'bold', 'Color', 'k', ...
                    'Interpreter', 'none', 'VerticalAlignment', 'middle');
            end
        end
        text(ov, x, leg_y, leg_txt{k}, 'FontSize', leg_fs, 'FontWeight', 'bold', ...
            'Color', leg_col{k}, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
        x = x + w(k) + leg_gap(k);
    end

    % Panel letters just above the top-left corner of the map, heatmap and pies
    letter_y = bottom_px + body_h + 4;
    letter_x = [map_x0, left_px, pie_x0];
    letters  = {'(a)', '(b)', '(c)'};
    for k = 1:3
        text(ov, letter_x(k), letter_y, letters{k}, 'FontSize', 14, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end
    set(fig, 'Name', plot_title);   % no title on the plot; the window name says which version it is
    hold(ov, 'off');

    % Uncomment to save a high-res copy:
    % exportgraphics(fig, fullfile(out_dir, [strrep(plot_title, ' ', '_') '.png']), 'Resolution', 300);
end

%% Map panel, rotated so the coast runs top to bottom

function draw_station_map(ax, stn, codes, w_px, h_px)

    % Settings
    rot_deg   = 30;             % clockwise rotation; 0 = north up
    lat0      = 36.75;          % map center
    lon0      = -120.75;
    height_km = 1230;           % distance covered top to bottom
    shift_km  = 30;             % + moves the coast left, - moves it right
    land_color  = [0.80 0.90 0.72];
    ocean_color = [0.76 0.88 0.97];
    grid_color  = [0.66 0.70 0.72];

    % Labels: code, name, side of the station, offset in pixels [x y]
    lab = {
        'KACV', 'Arcata',        'right', [ 16   0];
        'KOAK', 'Oakland',       'right', [ 24  17];
        'KSFO', 'San Francisco', 'right', [ 32 -22];
        'KMRY', 'Monterey',      'right', [ 20  -2];
        'KVBG', 'Vandenberg',    'right', [ 20   0];
        'KNTD', 'Point Mugu',    'right', [ 20  12];
        'KLAX', 'Los Angeles',   'left',  [-22  -4];
        'KLGB', 'Long Beach',    'right', [ 17   2];
        'KSAN', 'San Diego',     'right', [ 18   8];
        'KNZY', 'North Island',  'left',  [-20   0]};

    km = height_km / h_px;      % km per pixel
    xl = shift_km + w_px*km*[-0.5 0.5];
    yl = height_km*[-0.5 0.5];
    proj = @(lat, lon) rotated_stereo(lat, lon, lat0, lon0, rot_deg);

    set(ax, 'XLim', xl, 'YLim', yl, 'Box', 'on', ...
        'XTick', [], 'YTick', [], 'Layer', 'top');
    hold(ax, 'on');
    patch(ax, xl([1 2 2 1]), yl([1 1 2 2]), ocean_color, 'EdgeColor', 'none');

    % Land south of the US border (coarse world outline)
    land = shaperead('landareas', 'UseGeoCoords', true);
    for k = 1:numel(land)
        near = land(k).Lat > 25 & land(k).Lat < 33 & ...
               land(k).Lon > -119 & land(k).Lon < -109;
        if ~any(near); continue; end
        [la, lo] = keep_south_of_border(land(k).Lat, land(k).Lon);
        [x, y] = proj(la, lo);
        patch(ax, x, y, land_color, 'EdgeColor', 'none');
    end

    % US states (detailed outline)
    states = shaperead('usastatehi', 'UseGeoCoords', true);
    use = {'California','Oregon','Nevada','Arizona','Idaho','Utah'};
    for k = 1:numel(states)
        if ~any(strcmp(states(k).Name, use)); continue; end
        brk = [0, find(isnan(states(k).Lat(:)')), numel(states(k).Lat)+1];
        for b = 1:numel(brk)-1
            id = brk(b)+1 : brk(b+1)-1;
            if numel(id) < 3; continue; end
            [x, y] = proj(states(k).Lat(id), states(k).Lon(id));
            patch(ax, x, y, land_color, 'EdgeColor', [0.45 0.45 0.45], 'LineWidth', 0.6);
        end
    end

    % Latitude / longitude lines, labeled where they meet the frame
    for la = 28:2:46
        [x, y] = proj(la*ones(1,400), linspace(-135, -105, 400));
        plot(ax, x, y, '-', 'Color', grid_color, 'LineWidth', 0.4);
        i = find(x(1:end-1) < xl(1) & x(2:end) >= xl(1), 1);
        if ~isempty(i) && y(i) > yl(1) + 10*km && y(i) < yl(2) - 5*km
            text(ax, xl(1) - 4*km, y(i), sprintf('%d°N', la), 'FontSize', 9, ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        end
    end
    for lo = -134:2:-106
        [x, y] = proj(linspace(26, 48, 400), lo*ones(1,400));
        plot(ax, x, y, '-', 'Color', grid_color, 'LineWidth', 0.4);
        i = find(y(1:end-1) < yl(1) & y(2:end) >= yl(1), 1);
        if ~isempty(i) && x(i) > xl(1) + 12*km && x(i) < xl(2) - 12*km
            text(ax, x(i), yl(1) - 5*km, sprintf('%d°W', -lo), 'FontSize', 9, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        end
    end

    % Stations: leader lines first, then markers and labels
    for pass = 1:2
        for a = 1:numel(codes)
            s = find(strcmp(stn.code, codes{a}), 1);
            L = find(strcmp(lab(:,1), codes{a}), 1);
            if isempty(s) || isempty(L)
                if pass == 1; warning('No map position for %s', codes{a}); end
                continue;
            end
            [x, y] = proj(stn.lat(s), stn.lon(s));
            tx = x + lab{L,4}(1)*km;
            ty = y + lab{L,4}(2)*km;
            if pass == 1
                plot(ax, [x tx], [y ty], '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.8);
            else
                plot(ax, x, y, 'o', 'MarkerSize', 5, ...
                    'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
                if strcmp(lab{L,3}, 'left')
                    ha = 'right';  tx = tx - 3*km;
                else
                    ha = 'left';   tx = tx + 3*km;
                end
                text(ax, tx, ty, {['\bf' codes{a}], ['\rm' lab{L,2}]}, ...
                    'FontSize', 10, 'Interpreter', 'tex', ...
                    'HorizontalAlignment', ha, 'VerticalAlignment', 'middle');
            end
        end
    end

    % North arrow (tilted with the map)
    t  = rot_deg*pi/180;
    n  = [sin(t) cos(t)];   e = [cos(t) -sin(t)];
    p0 = [xl(1) + 22*km, yl(2) - 52*km];
    P  = [p0 + 30*km*n; p0 - 7*km*e; p0 + 7*km*n; p0 + 7*km*e];
    patch(ax, P(:,1)', P(:,2)', 'k', 'EdgeColor', 'k');
    text(ax, p0(1) + 39*km*n(1), p0(2) + 39*km*n(2), 'N', 'FontSize', 11, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');

    % Scale bar
    sx = xl(1) + 6*km;   sy = yl(2) - 79*km;    % under the north arrow
    plot(ax, sx + [0 0 100 100], sy + [5 0 0 5]*km, 'k-', 'LineWidth', 1);
    text(ax, sx + 50, sy + 4*km, '100 km', 'FontSize', 9, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    hold(ax, 'off');
end

function [x, y] = rotated_stereo(lat, lon, lat0, lon0, rot_deg)
    % Stereographic projection (km) about lat0/lon0, rotated clockwise
    d = pi/180;
    lat = lat(:)'*d;   dl = (lon(:)' - lon0)*d;   p0 = lat0*d;
    k  = 2*6371 ./ (1 + sin(p0)*sin(lat) + cos(p0)*cos(lat).*cos(dl));
    u  = k .* cos(lat) .* sin(dl);
    v  = k .* (cos(p0)*sin(lat) - sin(p0)*cos(lat).*cos(dl));
    t  = rot_deg*d;
    x  =  u*cos(t) + v*sin(t);
    y  = -u*sin(t) + v*cos(t);
end

function [la2, lo2] = keep_south_of_border(la, lo)
    % Clip an outline to just south of the California-Mexico border, so the
    % coarse world coastline never shows along the US coast
    ok = ~isnan(la) & ~isnan(lo);
    la = la(ok);   lo = lo(ok);
    g  = @(a, o) (32.55 + 0.0786*(o + 117.12)) - a;    % > 0 = south
    la2 = [];   lo2 = [];
    n = numel(la);
    for i = 1:n
        j = mod(i, n) + 1;
        gi = g(la(i), lo(i));   gj = g(la(j), lo(j));
        if gi >= 0
            la2(end+1) = la(i);   lo2(end+1) = lo(i); %#ok<AGROW>
        end
        if (gi >= 0) ~= (gj >= 0)
            f = gi/(gi - gj);
            la2(end+1) = la(i) + f*(la(j) - la(i)); %#ok<AGROW>
            lo2(end+1) = lo(i) + f*(lo(j) - lo(i)); %#ok<AGROW>
        end
    end
end

%% Compute all means

% Climatology (all 10 airports)
[clim_400_all, clim_mid_all, clim_high_all, ...
 clim_sum_400_all, clim_sum_mid_all, clim_sum_high_all] = ...
    build_clim_means(C, ca_airports_all, summer_months);

% Climatology (8 night airports)
[clim_400_night, clim_mid_night, clim_high_night, ...
 clim_sum_400_night, clim_sum_mid_night, clim_sum_high_night] = ...
    build_clim_means(C, ca_airports_night, summer_months);

% Daytime (all 10)
fprintf('Building daytime monthly means...\n');
[day_400, day_mid, day_high] = build_monthly_means(T, ...
    {'day_400','day_1000','day_2000'}, ca_airports_all, year_range, summer_months);

% Nighttime (8, no KVBG/KMRY)
fprintf('Building nighttime monthly means...\n');
[night_400, night_mid, night_high] = build_monthly_means(T, ...
    {'night_400','night_1000','night_2000'}, ca_airports_night, year_range, summer_months);

% 7am (all 10 airports)
fprintf('Building 7am monthly means...\n');
[am7_400, am7_mid, am7_high] = build_monthly_means(T, ...
    {'x7PST_400','x7PST_1000','x7PST_2000'}, ca_airports_all, year_range, summer_months);

%% Combined figures

% Station coordinates for the map, taken from the first row for each airport
[~, first_idx] = unique(T.airport, 'stable');
stn = struct('code', {cellstr(T.airport(first_idx))}, ...
             'lat', T.lat(first_idx), 'lon', T.lon(first_idx));

% Climatology
draw_combined_figure( ...
    clim_400_all, clim_mid_all, clim_high_all, ...
    clim_sum_400_all, clim_sum_mid_all, clim_sum_high_all, ...
    ca_airports_all, month_names, n_months, ...
    'Climatology (24-hr) Summer Cloud Fraction and Height Classes', ...
    '0.50+', stn);

% Daytime
draw_combined_figure( ...
    day_400, day_mid, day_high, ...
    mean(day_400,1,'omitnan'), mean(day_mid,1,'omitnan'), mean(day_high,1,'omitnan'), ...
    ca_airports_all, month_names, n_months, ...
    'Daytime Summer Cloud Fraction and Height Classes (1950–2025)', ...
    '0.50', stn);   % no daytime value exceeds 0.50, so no "+"

% Nighttime (8 airports)
draw_combined_figure( ...
    night_400, night_mid, night_high, ...
    mean(night_400,1,'omitnan'), mean(night_mid,1,'omitnan'), mean(night_high,1,'omitnan'), ...
    ca_airports_night, month_names, n_months, ...
    'Nighttime Summer Cloud Fraction and Height Classes (1950–2025)', ...
    '0.50+', stn);

% 7am
draw_combined_figure( ...
    am7_400, am7_mid, am7_high, ...
    mean(am7_400,1,'omitnan'), mean(am7_mid,1,'omitnan'), mean(am7_high,1,'omitnan'), ...
    ca_airports_all, month_names, n_months, ...
    '7am (PST) Summer Cloud Fraction and Height Classes (1950–2025)', ...
    '0.50+', stn);

fprintf('\n=== All plots complete ===\n');