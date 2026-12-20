function [refined_peaks, coarse_peaks, RFT_map_no] = f_AFDM_RFT_v8( ...
    Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, delay_search_grid, doppler_search_grid, ...
    para, max_num_peaks, peak_guard_bins, local_num_levels)
%% 版本信息
% v8（2026年12月17日，Codex）：沿用 v7 的非相干 RFT 功率统计量和多峰抑制，
% 在每个粗峰附近用同一统计量进行多级亚格搜索，共用接收频谱。
%
% 输入：
%   Rx_PS_remove_GPS      - 预处理后的复数接收矩阵，行是采样点、列是符号。
%   Tx_signal_PS_AFDM_eff - 复数发射参考，每列对应同一个接收符号。
%   delay_search_grid     - 递增的初始归一化时延粗网格 tau*fs_up，单位为上采样点。
%   doppler_search_grid   - 递增的归一化多普勒粗网格 fd/delta_f。
%   para                  - 波形参数，使用 Nsym、samples_per_symbol、L、Nc、delta_f、fc。
%   max_num_peaks         - 粗峰数量上限，非负整数。
%   peak_guard_bins       - 邻域抑制半宽 [时延格数, 多普勒格数]，单位为粗网格格数。
%   local_num_levels      - 局部网格加密次数，非负整数，0 时直接返回粗估计。
%
% 输出：
%   refined_peaks         - 亚格估计，每行 [tau*fs_up, fd/delta_f]，与 coarse_peaks 同序。
%   coarse_peaks          - 按非相干粗功率降序排列的候选，每行 [tau*fs_up, fd/delta_f]。
%   RFT_map_no            - 非相干粗功率面，行对应时延，列对应多普勒。

    delay_search_grid = delay_search_grid(:).';
    doppler_search_grid = doppler_search_grid(:).';
    num_reference = size(Tx_signal_PS_AFDM_eff, 1);
    num_receive = size(Rx_PS_remove_GPS, 1);
    num_effective_samples = para.Nc * para.L;

    % 与 v7 一样，徙动从首符号起点计时，符号间隔包含 CP 和前后保护区。
    symbol_sample_relative = (0:para.Nsym-1) * para.samples_per_symbol * para.L;
    migration_per_doppler = para.delta_f / para.fc * symbol_sample_relative;
    max_shift = ceil(max(abs(doppler_search_grid)) * max(abs(migration_per_doppler)));
    fft_length = 2^nextpow2(num_receive + num_reference + ceil(max(abs(delay_search_grid))) + max_shift);
    delay_frequency = ifftshift(-floor(fft_length/2):ceil(fft_length/2)-1).' / fft_length;
    fast_time = (0:num_reference-1).' / num_effective_samples;

    % 单次接收 FFT 供整张粗图和所有局部候选复用。
    receive_spectrum = fft(Rx_PS_remove_GPS, fft_length, 1);
    RFT_map_no = evaluateNoncoherentMap(delay_search_grid, doppler_search_grid);
    coarse_peaks = findRftPeaks(RFT_map_no, delay_search_grid, doppler_search_grid, ...
        max_num_peaks, peak_guard_bins);
    refined_peaks = coarse_peaks;

    for peak_idx = 1:size(coarse_peaks, 1)
        center = coarse_peaks(peak_idx, :);
        delay_idx = find(delay_search_grid == center(1), 1);
        doppler_idx = find(doppler_search_grid == center(2), 1);

        % 固定局部搜索的外边界为粗峰相邻格点，边缘峰只搜索网格内的一侧。
        lower = [delay_search_grid(max(1, delay_idx - 1)), doppler_search_grid(max(1, doppler_idx - 1))];
        upper = [delay_search_grid(min(numel(delay_search_grid), delay_idx + 1)), ...
            doppler_search_grid(min(numel(doppler_search_grid), doppler_idx + 1))];
        step = max(center - lower, upper - center);

        % 每级把步长缩小到四分之一，搜索上一级峰值附近，保留中心候选。
        for level = 1:local_num_levels
            step = step / 4;
            local_delays = unique(min(max(center(1) + (-4:4) * step(1), lower(1)), upper(1)));
            local_dopplers = unique(min(max(center(2) + (-4:4) * step(2), lower(2)), upper(2)));
            local_power = evaluateNoncoherentMap(local_delays, local_dopplers);
            [~, local_peak_idx] = max(local_power(:));
            [local_delay_idx, local_doppler_idx] = ind2sub(size(local_power), local_peak_idx);
            center = [local_delays(local_delay_idx), local_dopplers(local_doppler_idx)];
        end
        refined_peaks(peak_idx, :) = center;
    end

    function power_map = evaluateNoncoherentMap(delay_grid, doppler_grid)
        % 输入为一组时延、多普勒候选，返回同样行列顺序的非相干功率面。
        delay_basis = exp(2j * pi * (delay_grid(:) * delay_frequency.')) / fft_length;
        power_map = zeros(numel(delay_grid), numel(doppler_grid));
        for idx = 1:numel(doppler_grid)
            doppler = doppler_grid(idx);
            % 候选多普勒同时决定快时间参考相位和各符号的分数时延轨迹。
            reference = Tx_signal_PS_AFDM_eff .* exp(2j * pi * doppler * fast_time);
            matched_spectrum = receive_spectrum .* conj(fft(reference, fft_length, 1));
            migration_delay = doppler * migration_per_doppler;
            migration_phase = exp(2j * pi * (delay_frequency * migration_delay));

            % 复相关先按符号取模平方，再等权平均。v7 中未启用的候选能量归一化不参与此式。
            correlation = delay_basis * (matched_spectrum .* migration_phase) / num_effective_samples;
            power_map(:, idx) = mean(abs(correlation).^2, 2);
        end
    end
end

function peaks = findRftPeaks(power_map, delay_grid, doppler_grid, max_num_peaks, peak_guard_bins)
%% 版本信息
% v7（2026年12月17日，Codex）：筛选八邻域局部峰，并按功率逐个施加矩形邻域抑制。
%
% 输入：
%   power_map       - 待搜索的二维功率面，行对应时延，列对应多普勒。
%   delay_grid      - 时延行对应的 tau*fs_up。
%   doppler_grid    - 多普勒列对应的 fd/delta_f。
%   max_num_peaks   - 候选输出上限，非负整数。
%   peak_guard_bins - [时延半宽, 多普勒半宽]，单位为搜索格，含窗口边界。
%
% 输出：
%   peaks          - 按功率降序排列的候选矩阵，每行 [tau*fs_up, fd/delta_f]。
%                    候选耗尽时提前结束，无有效候选时返回 0×2。

    % 边界外填负无穷，因此边界点只和图内邻点比较。相等的相邻格不算严格局部峰。
    [num_delays, num_dopplers] = size(power_map);
    delay_rows = 2:num_delays + 1;
    doppler_cols = 2:num_dopplers + 1;
    padded_power = -inf(num_delays + 2, num_dopplers + 2);
    padded_power(delay_rows, doppler_cols) = power_map;
    is_peak = isfinite(power_map) & power_map > 0;
    for delay_offset = -1:1
        for doppler_offset = -1:1
            if delay_offset == 0 && doppler_offset == 0
                continue;
            end
            neighbor_power = padded_power(delay_rows + delay_offset, doppler_cols + doppler_offset);
            is_peak = is_peak & (power_map > neighbor_power);
        end
    end

    % 在候选副本上操作。每轮保留最高峰，剩余候选不足时提前结束。
    candidate_power = power_map;
    candidate_power(~is_peak) = -inf;
    num_to_select = min(max_num_peaks, nnz(is_peak));
    peaks = zeros(num_to_select, 2);
    num_selected = 0;
    for peak_idx = 1:num_to_select
        [peak_power, linear_idx] = max(candidate_power(:));
        if ~isfinite(peak_power)
            break;
        end
        [delay_idx, doppler_idx] = ind2sub(size(power_map), linear_idx);
        peaks(peak_idx, :) = [delay_grid(delay_idx), doppler_grid(doppler_idx)];
        num_selected = peak_idx;

        % 将抑制窗口裁剪到图内，只移除窗口内的候选。原功率面保持供调用端使用。
        delay_bounds = max(1, delay_idx - peak_guard_bins(1)):min(num_delays, delay_idx + peak_guard_bins(1));
        doppler_bounds = max(1, doppler_idx - peak_guard_bins(2)):min(num_dopplers, doppler_idx + peak_guard_bins(2));
        candidate_power(delay_bounds, doppler_bounds) = -inf;
    end
    peaks = peaks(1:num_selected, :);
end
