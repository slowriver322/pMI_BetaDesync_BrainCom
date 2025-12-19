%% Semi-Automated Movement Onset Detection

APDM_DATA = load('APDM_DATA');
acc = APDM_DATA.data;
acc_t = APDM_DATA.time;
slope_window = 5;       
drop_percentage = 0.70; 
retained_ratio = 1 - drop_percentage; 

% Manual Identification
figure;
plot(acc_t, acc, 'k-', 'LineWidth', 1); hold on;
xlabel('Time (s)'); ylabel('Angular Accel Magnitude');
grid on;
[x_click, ~] = ginput(1); 
plot([x_click x_click], ylim, 'b--', 'LineWidth', 1.5);

% Find Local Maximum
idx_click = round(x_click * fs);
search_width = round(0.5 * fs); 
search_range = max(1, idx_click - search_width) : min(length(acc), idx_click + search_width);
[~, loc_max_idx_rel] = max(acc(search_range));
peak_idx = search_range(loc_max_idx_rel);
plot(acc_t(peak_idx), acc(peak_idx), 'ro', 'MarkerFaceColor', 'r');

% Back-Search for Onset 
slopes = zeros(size(acc));
half_win = floor(slope_window/2);

for i = (1 + half_win) : (length(acc) - half_win)
    y_segment = acc(i-half_win : i+half_win);
    x_segment = (-half_win:half_win)';
    p = polyfit(x_segment, y_segment', 1);
    slopes(i) = p(1);
end

search_back_indices = peak_idx:-1:1;
[max_rising_slope, max_slope_loc_rel] = max(slopes(search_back_indices));
max_slope_idx = search_back_indices(max_slope_loc_rel);

threshold_slope = max_rising_slope * retained_ratio; 
onset_idx = NaN;

for i = max_slope_idx:-1:2
    if slopes(i) <= threshold_slope
        onset_idx = i;
        break; 
    end
end

mov_onset = acc_t(onset_idx);