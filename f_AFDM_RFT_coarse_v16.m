function [RFT_power_map, peaks, peak_delay_shift_bins, refine_power_map, Migration_non] = f_AFDM_RFT_coarse_v16( ...
    Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, delay_search_grid, doppler_search_grid, cfg, para, max_num_peaks)
% AFDM-RFT 多目标粗估计
%
% 版本信息
%   V16.0（2026-12-14）沿用 v15 的多目标粗搜索，增加供现有 Newton 使用的固定补偿功率图。
%   粗搜索图的每列用各自的轨迹，精估计图的所有列用最强粗峰的同一条逐符号轨迹。
%
% 输入参数
%   Rx_PS_remove_GPS       接收矩阵，每列一个符号，长度须覆盖有效区和最大搜索时延。
%   Tx_signal_PS_AFDM_eff  成形后的匹配滤波参考，尺寸为 (N*L) × Nsym。
%   delay_search_grid      初始时延 tau*fs_up，使用非负、递增的等间隔整数网格。
%                          相邻时延点之差为补偿单位，单点网格按一个上采样点计。
%   doppler_search_grid    递增的归一化多普勒 fd/delta_f 搜索网格。
%   cfg                    flag_delayMigration 为 3 时关闭距离徙动补偿。
%   para                   N 为有效符号长度，L 为过采样倍数，Nsym 为符号数。
%                          samples_per_symbol 为含 CP 和保护区的符号间隔（过采样前的点数）。
%                          delta_f、fc 分别为子载波间隔和载频（Hz）。
%   max_num_peaks          返回的候选峰数上限，非负整数。
%
% 输出参数
%   RFT_power_map         补偿后的二维非相干功率图，时延为行，多普勒为列。
%   peaks                 正功率的八邻域严格局部峰，按功率降序，最多返回 max_num_peaks 行。
%                         表中记录行列索引、归一化粗时延、粗多普勒和线性功率。
%   peak_delay_shift_bins 峰数 × Nsym。第 p 行为 peaks 第 p 个峰的逐符号实际补偿位移。
%                         单位为粗时延格，正值表示向行号增大方向循环移动。
%   refine_power_map      给精估计的二维观测。所有列按 peak_delay_shift_bins(1,:) 补偿。
%                         无候选峰时为空。传给精估计的徙动格数取该行的负值。
%   Migration_non         未补偿徙动的二维平均功率图，与两张补偿图使用同一网格。

    % 统一为行向量，供逐符号匹配滤波使用。
    delay_search_grid = double(delay_search_grid(:).');
    doppler_search_grid = double(doppler_search_grid(:).');
    num_symbol = para.Nsym;
    num_delays = numel(delay_search_grid);
    num_dopplers = numel(doppler_search_grid);

    % 一个粗时延格对应相邻搜索点之间的上采样点数。
    delay_step = 1;
    if num_delays > 1
        delay_step = delay_search_grid(2) - delay_search_grid(1);
    end

    % 1. 沿用 RFT v5 的二维匹配滤波。功率矩阵三维依次是时延、多普勒和符号。
    mf_power_cube = zeros(num_delays, num_dopplers, num_symbol);
    for n_sym = 1:num_symbol
        mf = f_DelayDopEst_ML_timeDomain_v12(Tx_signal_PS_AFDM_eff(:, n_sym), ...
            Rx_PS_remove_GPS(:, n_sym), delay_search_grid, doppler_search_grid, para.L, para.N);
        mf_power_cube(:, :, n_sym) = abs(mf).^2;
    end

    % 2. 计算各多普勒候选下的逐符号整数补偿。首符号为参考，位移为零。
    delay_shift_bins = zeros(num_dopplers, num_symbol);
    if cfg.flag_delayMigration ~= 3
        % 符号起点的间隔包含 CP 和保护区，索引单位为上采样点。
        symbol_sample_relative = (0:num_symbol - 1) * para.samples_per_symbol * para.L;
        % 按候选多普勒计算相对首符号的累计时延徙动，单位为上采样点。
        migration_per_doppler = para.delta_f / para.fc * symbol_sample_relative;
        migration_delay = doppler_search_grid(:) * migration_per_doppler;
        % 累计徙动达到一格才补偿一格，fix 向零取整，取负号得到实际移位方向。
        delay_shift_bins = -fix(migration_delay / delay_step);
    end

    % 各多普勒列独立积累。symbol_offsets 将每个符号的行号换成线性索引。
    RFT_power_map = zeros(num_delays, num_dopplers);
    symbol_offsets = (0:num_symbol - 1) * num_delays;
    for doppler_idx = 1:num_dopplers
        % 取同一候选多普勒下的所有时延剖面，每列对应一个符号。
        delay_profiles = reshape(mf_power_cube(:, doppler_idx, :), num_delays, num_symbol);
        % 输出行 i 从原行 i-位移 读值，mod 实现与 circshift 相同的循环边界。
        trajectory_rows = 1 + mod((0:num_delays - 1).' - delay_shift_bins(doppler_idx, :), num_delays);
        % 同一初始时延沿各符号整数轨迹取得的功率，按符号等权平均。
        RFT_power_map(:, doppler_idx) = mean(delay_profiles(trajectory_rows + symbol_offsets), 2);
    end

    % 3. 在整张功率图上找候选峰。每格比较周围八个邻点，边界只比较图内邻点。
    delay_rows = 2:num_delays + 1;
    doppler_cols = 2:num_dopplers + 1;
    padded_power = -inf(num_delays + 2, num_dopplers + 2);
    padded_power(delay_rows, doppler_cols) = RFT_power_map;
    is_peak = isfinite(RFT_power_map) & RFT_power_map > 0;
    for delay_offset = -1:1
        for doppler_offset = -1:1
            if delay_offset == 0 && doppler_offset == 0
                continue;
            end
            neighbor_power = padded_power(delay_rows + delay_offset, doppler_cols + doppler_offset);
            is_peak = is_peak & (RFT_power_map > neighbor_power);
        end
    end

    % 候选峰按功率排序并截取，再从行列索引读出粗参数和对应的移位轨迹。
    peak_indices = find(is_peak(:));
    [peak_power, power_order] = sort(RFT_power_map(peak_indices), 'descend');
    num_peaks = min(max_num_peaks, numel(peak_indices));
    peak_indices = peak_indices(power_order(1:num_peaks));
    peak_power = peak_power(1:num_peaks);
    [delay_index, doppler_index] = ind2sub(size(RFT_power_map), peak_indices);
    nor_delay = delay_search_grid(delay_index);
    nor_doppler = doppler_search_grid(doppler_index);
    peaks = table(delay_index(:), doppler_index(:), nor_delay(:), nor_doppler(:), peak_power(:), ...
        'VariableNames', {'delay_index', 'doppler_index', 'nor_delay', 'nor_doppler', 'power'});
    peak_delay_shift_bins = delay_shift_bins(doppler_index, :);

    % 4. 用最强粗峰的轨迹重新对齐已经算好的逐符号功率面，供整窗 Newton 拟合。
    % 每个符号的所有多普勒列施加同一个时延移位，与现有理论模板的处理一致。
    refine_power_map = [];
    if nargout >= 4 && num_peaks > 0
        refine_power_map = zeros(num_delays, num_dopplers);
        for n_sym = 1:num_symbol
            shifted_power = circshift(mf_power_cube(:, :, n_sym), peak_delay_shift_bins(1, n_sym), 1);
            refine_power_map = refine_power_map + shifted_power;
        end
        refine_power_map = refine_power_map / num_symbol;
    end
    if nargout >= 5
        Migration_non = mean(mf_power_cube, 3);
    end
end
