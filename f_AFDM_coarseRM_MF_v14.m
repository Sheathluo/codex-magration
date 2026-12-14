function [coarse_RM_map, peaks, peak_delay_shift_bins, Migration_non] = ...
    f_AFDM_coarseRM_MF_v14(X_pulseShaped_remove_preSuffix, Tx_signal_pulsedAFDM_eff, ...
    para, algorithm, cfg, max_num_peaks)
% AFDM 多目标时延–多普勒粗估计
%
% 版本信息
%   V14.0（2026-12-13）沿用 v13 的整数循环移位，按多普勒列独立补偿。
%   逐符号做二维匹配滤波，非相干累积成一张功率图，并返回多个峰及其移位。
%   V14.1（2026-12-13）用 N_delay_peak、N_doppler_peak 控制粗峰比较窗口。
%
% 输入参数
%   X_pulseShaped_remove_preSuffix  去除前后保护区的接收矩阵，每列一个符号。
%                                  每列须覆盖有效区和最大搜索时延所需的采样点。
%   Tx_signal_pulsedAFDM_eff        成形后的发射匹配参考，尺寸为 (N*L) × Nsym。
%   para                           N 为有效符号长度，L 为过采样倍数，Nsym 为符号数。
%                                  samples_per_symbol 为含 CP 和保护区的符号间隔（过采样前的点数）。
%                                  fs、fc、delta_f 分别为基带采样率、载频、子载波间隔（Hz），c 为光速（m/s）。
%   algorithm                      coarse_delay_search_step、coarse_doppler_search_step
%                                  分别为 tau*fs_up 和 fd/delta_f 网格的步长，其中 fs_up = fs*L。
%                                  N_delay_peak、N_doppler_peak 为判峰半宽，单位为粗搜索格。
%                                  半宽为非负整数，缺省时对应方向取 1 格。
%   cfg                            min_nor_delay、max_nor_delay 为归一化时延边界。
%                                  min_nor_doppler、max_nor_doppler 为归一化多普勒边界。
%                                  delta_tau 为时延分辨单元（s），flag_delayMigration 为 3 时关闭补偿。
%   max_num_peaks                  最多返回的峰数，非负整数。
%
% 输出参数
%   coarse_RM_map          补偿后的二维平均匹配滤波功率，时延为行，多普勒为列。
%   peaks                  按功率降序排列的峰值表，只取比较窗口内的有限正功率严格局部峰。
%                          delay_index、doppler_index 为 MATLAB 行列索引。
%                          nor_delay = tau*fs_up，nor_doppler = fd/delta_f，power 为峰值线性功率。
%   peak_delay_shift_bins  峰数 × Nsym，第 p 行对应 peaks 第 p 行，第 k 列对应第 k 个符号。
%                          记录传给 circshift 的有符号整数，单位为粗时延格，正值向行号增大方向移位。
%                          v13 记录的是徙动格数。若精估计内部会取负，传入本输出对应行的相反数。
%   Migration_non          同一网格上未补偿徙动的二维平均匹配滤波功率。

    validateattributes(max_num_peaks, {'numeric'}, {'scalar', 'finite', 'integer', 'nonnegative'}, ...
        mfilename, 'max_num_peaks');

    % 读取判峰半宽，兼容未设置这两个字段的调用。
    delay_peak_half_width = 1;
    doppler_peak_half_width = 1;
    if isfield(algorithm, 'N_delay_peak')
        delay_peak_half_width = algorithm.N_delay_peak;
    end
    if isfield(algorithm, 'N_doppler_peak')
        doppler_peak_half_width = algorithm.N_doppler_peak;
    end
    validateattributes(delay_peak_half_width, {'numeric'}, {'scalar', 'finite', 'integer', 'nonnegative'}, ...
        mfilename, 'algorithm.N_delay_peak');
    validateattributes(doppler_peak_half_width, {'numeric'}, {'scalar', 'finite', 'integer', 'nonnegative'}, ...
        mfilename, 'algorithm.N_doppler_peak');

    % 用与匹配滤波相同的边界和步长生成搜索轴，供峰值索引换算。
    delay_step = algorithm.coarse_delay_search_step;
    doppler_step = algorithm.coarse_doppler_search_step;
    delay_grid = (cfg.min_nor_delay : delay_step : cfg.max_nor_delay).';
    doppler_grid = (cfg.min_nor_doppler : doppler_step : cfg.max_nor_doppler).';
    num_delays = numel(delay_grid);
    num_dopplers = numel(doppler_grid);
    num_symbols = para.Nsym;

    % 1. 沿用 v13 的距离徙动换算和向零取整，补偿方向与徙动方向相反。
    % 每行对应一个多普勒候选，每列对应一个符号。关闭补偿时各格位移为零。
    delay_shift_bins = zeros(num_dopplers, num_symbols);
    if cfg.flag_delayMigration ~= 3
        % 将归一化多普勒换成单站径向速度（m/s）。
        velocity = doppler_grid .* para.delta_f * para.c / (2 * para.fc);
        % 以首个符号起点为零，计算各符号起点的过采样索引差。
        symbol_sample_relative = (0:num_symbols - 1) * para.L * para.samples_per_symbol;
        % 先乘双程距离变化率，再按 v13 的 c 和 fs 换算为等效时延（s）。
        round_trip_range_change = (2 * velocity) * symbol_sample_relative;
        migration_delay_seconds = (round_trip_range_change / para.c) / para.fs;
        % 除以时延分辨单元和粗网格步长。fix 对正值取 floor、负值取 ceil，再取负补偿。
        delay_shift_bins = -fix(migration_delay_seconds / cfg.delta_tau / delay_step);
    end

    % 2. 逐符号做一次二维匹配滤波，各多普勒列分别循环移位并累加功率。
    coarse_RM_map = zeros(num_delays, num_dopplers);
    Migration_non = zeros(num_delays, num_dopplers);
    for n_sym = 1:num_symbols
        % 用当前符号的发射参考计算复数匹配滤波面，行是候选时延，列是候选多普勒。
        mf = f_DelayDopEst_ML_timeDomain_v10(delay_step, doppler_step, ...
            Tx_signal_pulsedAFDM_eff(:, n_sym), X_pulseShaped_remove_preSuffix(:, n_sym), ...
            cfg.min_nor_delay, cfg.max_nor_delay, cfg.min_nor_doppler, cfg.max_nor_doppler, para.L, para.N);
        % 先取功率，再跨符号做非相干累积。
        mf_power = abs(mf).^2;
        Migration_non = Migration_non + mf_power;
        for doppler_idx = 1:num_dopplers
            % 只移当前多普勒列的时延行，移出搜索窗的元素按 v13 的规则循环回绕。
            aligned_power = circshift(mf_power(:, doppler_idx), delay_shift_bins(doppler_idx, n_sym), 1);
            coarse_RM_map(:, doppler_idx) = coarse_RM_map(:, doppler_idx) + aligned_power;
        end
    end
    coarse_RM_map = coarse_RM_map / num_symbols;
    Migration_non = Migration_non / num_symbols;

    % 3. 在二维功率图上取严格局部峰。判峰只比较搜索窗内的邻点。
    % 最大有效半宽是轴长减一。窗外填 -Inf，使边界点只与窗内邻点比较。
    delay_peak_half_width = min(double(delay_peak_half_width), max(0, num_delays - 1));
    doppler_peak_half_width = min(double(doppler_peak_half_width), max(0, num_dopplers - 1));
    delay_rows = (1:num_delays) + delay_peak_half_width;
    doppler_cols = (1:num_dopplers) + doppler_peak_half_width;
    padded_power = -inf(num_delays + 2 * delay_peak_half_width, num_dopplers + 2 * doppler_peak_half_width);
    padded_power(delay_rows, doppler_cols) = coarse_RM_map;
    is_peak = isfinite(coarse_RM_map) & coarse_RM_map > 0;
    for delay_offset = -delay_peak_half_width:delay_peak_half_width
        for doppler_offset = -doppler_peak_half_width:doppler_peak_half_width
            if delay_offset == 0 && doppler_offset == 0
                continue;
            end
            neighbor_power = padded_power(delay_rows + delay_offset, doppler_cols + doppler_offset);
            is_peak = is_peak & (coarse_RM_map > neighbor_power);
        end
    end

    % 对局部峰按功率排序并截取，再将线性索引还原为时延行和多普勒列。
    peak_indices = find(is_peak(:));
    power_values = coarse_RM_map(:);
    [~, power_order] = sort(power_values(peak_indices), 'descend');
    peak_indices = peak_indices(power_order(1:min(max_num_peaks, numel(power_order))));
    [delay_index, doppler_index] = ind2sub(size(coarse_RM_map), peak_indices);
    nor_delay = delay_grid(delay_index);
    nor_doppler = doppler_grid(doppler_index);
    peaks = table(delay_index(:), doppler_index(:), nor_delay(:), nor_doppler(:), ...
        power_values(peak_indices), 'VariableNames', {'delay_index', 'doppler_index', 'nor_delay', 'nor_doppler', 'power'});
    % 按峰所在的多普勒列提取完整移位序列，行序与峰值表一致。
    peak_delay_shift_bins = delay_shift_bins(doppler_index, :);
end
