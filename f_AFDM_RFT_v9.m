function [RFT_paramenter_esti, RFT_no_paramenter_esti, RFT_map, RFT_map_no] = f_AFDM_RFT_v9( ...
    Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, delay_search_grid, doppler_search_grid, ...
    para, max_num_peaks)
%% 版本信息
% v9（2026年12月18日，Codex）：沿用 v7 的相干、非相干功率面，两条支路各取全图功率最高的
% max_num_peaks 个格点。允许同一主瓣的多个格点入选，用于固定输出数量的 RMSE 仿真。
%
% 输入：
%   Rx_PS_remove_GPS       - 预处理后的复数接收矩阵，行是上采样点，列是 AFDM 符号。
%   Tx_signal_PS_AFDM_eff  - 有效符号的复数发射参考，每列与接收矩阵的同一符号对应。
%   delay_search_grid      - 初始归一化时延 tau*fs_up，单位为上采样采样点。
%   doppler_search_grid    - 归一化多普勒 fd/delta_f。
%   para                  - 波形参数，使用 Nsym、samples_per_symbol、L、Nc、delta_f 和 fc。
%   max_num_peaks          - 每条支路返回的格点数，非负整数，不能超过功率面的格点总数。
%
% 输出：
%   RFT_paramenter_esti    - 相干估计，max_num_peaks × 2，按格点功率降序排列。
%   RFT_no_paramenter_esti - 非相干估计，维度和排序同上。两矩阵各行为 [tau*fs_up, fd/delta_f]。
%   RFT_map、RFT_map_no    - 相干、非相干功率面，行对应时延，列对应多普勒。

    num_symbol = para.Nsym;
    num_reference = size(Tx_signal_PS_AFDM_eff, 1);
    num_receive = size(Rx_PS_remove_GPS, 1);
    len_delay_search_grid = numel(delay_search_grid);
    len_doppler_search_grid = numel(doppler_search_grid);

    RFT_complex = zeros(len_delay_search_grid, len_doppler_search_grid);
    RFT_map_no = zeros(len_delay_search_grid, len_doppler_search_grid);

    % 符号起点间隔包含 CP 和前后保护区，单位为过采样后的采样点。
    symbol_sample_relative = (0:num_symbol - 1) * para.samples_per_symbol * para.L;
    migration_per_doppler = para.delta_f / para.fc * symbol_sample_relative;

    % 在原始参考后补零，为初始时延及正、负徙动留出空间。
    max_shift = ceil(max(abs(doppler_search_grid)) * max(abs(migration_per_doppler)));
    fft_length = 2^nextpow2(num_receive + num_reference + ceil(max(abs(delay_search_grid))) + max_shift);
    delay_frequency = ifftshift(-floor(fft_length/2):ceil(fft_length/2)-1).' / fft_length;
    reference_energy = sum(abs(Tx_signal_PS_AFDM_eff).^2, 1);
    fast_time = (0:num_reference - 1).' / (para.Nc * para.L);

    % 接收频谱和初始时延的逆变换基只计算一次，供全部候选复用。
    receive_spectrum = fft(Rx_PS_remove_GPS, fft_length, 1);
    delay_basis = exp(2j * pi * (delay_search_grid(:) * delay_frequency.')) / fft_length;

    % 窗口内模板能量也是时延的傅里叶级数。其系数由参考频谱的
    % 非循环自相关与接收矩形窗口决定，因而无需逐时延生成时域模板。
    energy_frequency = (0:fft_length - 1).' / fft_length;
    window_sum = zeros(fft_length, 1);
    window_sum(1) = num_receive;
    window_sum(2:end) = exp(1j * pi * energy_frequency(2:end) * (num_receive - 1)) ...
        .* sin(pi * energy_frequency(2:end) * num_receive) ./ sin(pi * energy_frequency(2:end));
    energy_basis = exp(-2j * pi * (delay_search_grid(:) * energy_frequency.'));

    % 每个候选多普勒只生成一次参考频谱，所有时延、符号一起计算。
    for doppler_idx = 1:len_doppler_search_grid
        nor_doppler = doppler_search_grid(doppler_idx);
        migration_delay = nor_doppler * migration_per_doppler;

        % 模板乘正号多普勒相位，相关时取共轭，与 V5 的符号内补偿约定一致。
        reference_doppler = Tx_signal_PS_AFDM_eff .* exp(2j * pi * nor_doppler * fast_time);
        reference_spectrum = fft(reference_doppler, fft_length, 1);

        % 先在频域相乘完成相关，再用相移读取 d0 + migration_delay。
        matched_spectrum = receive_spectrum .* conj(reference_spectrum);
        migration_phase = exp(2j * pi * (delay_frequency * migration_delay));
        correlation_value = delay_basis * (matched_spectrum .* migration_phase);

        % 频率从负到正排列后做非循环自相关，保留真实的频率差，
        % 避免把分数时延下相差一个采样频率的项错误合并。
        ordered_spectrum = fftshift(reference_spectrum, 1);
        spectrum_autocorrelation = ifft(abs(fft(ordered_spectrum, 2 * fft_length, 1)).^2, [], 1);
        energy_coefficient = spectrum_autocorrelation(1:fft_length, :) .* window_sum;
        % 正、负频率差互为共轭，取两倍实部；零频系数先减半以免重复。
        energy_coefficient(1, :) = energy_coefficient(1, :) / 2;
        energy_migration_phase = exp(-2j * pi * (energy_frequency * migration_delay));
        observed_energy = 2 * real(energy_basis * (energy_coefficient .* energy_migration_phase)) / fft_length^2;

        % 保留 v6 的候选能量计算。当前系数为 1，轨迹相关值只除以有效符号采样点数。
        % noise_gain_scale = sqrt(reference_energy ./ observed_energy);
        noise_gain_scale = 1;
        trajectory_value = correlation_value .* noise_gain_scale / (para.Nc * para.L);

        % 模板已补偿符号内多普勒，此处补偿符号间慢时间相位。
        slow_time_phase = exp(-2j * pi * nor_doppler / (para.Nc * para.L) .* symbol_sample_relative);
        RFT_complex(:, doppler_idx) = trajectory_value * slow_time_phase.' / num_symbol;
        RFT_map_no(:, doppler_idx) = mean(abs(trajectory_value).^2, 2);
    end

    RFT_map = abs(RFT_complex).^2;

    % 请求 0 个格点时，仍返回两张完整功率面，参数矩阵为 0×2。
    if max_num_peaks == 0
        RFT_paramenter_esti = zeros(0, 2);
        RFT_no_paramenter_esti = zeros(0, 2);
        return;
    end

    % 相干功率面按全图取前 K 格，再将线性索引换成归一化时延和多普勒。
    [~, peak_idx] = maxk(RFT_map(:), max_num_peaks);
    [delay_idx, doppler_idx] = ind2sub(size(RFT_map), peak_idx);
    delays = delay_search_grid(delay_idx);
    dopplers = doppler_search_grid(doppler_idx);
    RFT_paramenter_esti = [delays(:), dopplers(:)];

    % 非相干功率面独立取前 K 格。两条支路的零功率和噪声格点也参与排序。
    [~, peak_idx] = maxk(RFT_map_no(:), max_num_peaks);
    [delay_idx, doppler_idx] = ind2sub(size(RFT_map_no), peak_idx);
    delays = delay_search_grid(delay_idx);
    dopplers = doppler_search_grid(doppler_idx);
    RFT_no_paramenter_esti = [delays(:), dopplers(:)];
end

% 保留 v7 的邻域选峰方法，供后续需要局部峰和矩形抑制时使用。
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
