function [best_maps, best_pages, best_peaks] = f_find_Refinement_Peaks( ...
    observed_maps, ambiguity_template, initial_parameters, echo_rows, echo_cols, migration_bins, ...
    gamma, L_delay_aver, L_Doppler_aver, L_delay_noDelayDop, L_Doppler_noDelayDop, para, cfg)
%% 版本信息
% v13（2026年12月17日，Codex）：复用跨页频谱和时延相位，逐页重构并扣除其他目标的功率响应。
% 遍历全部补偿页，为每个目标保留残差峰最高的一页，供局部 Newton 精炼。
%
% 输入参数：
%   observed_maps                     - 观测功率面，维度为时延格 × 多普勒格 × 补偿页。
%   ambiguity_template                - 零时延、零多普勒参考点的二维理论模糊函数模板。
%   initial_parameters                - 3 × 目标数初估矩阵，各行为 tau*fs_up、f_d/delta_f、目标功率。
%   echo_rows, echo_cols              - 从理论模板抽取接收搜索区域的行、列索引。
%   migration_bins                    - 每行对应一个补偿页，每列对应一个符号，单位为时延搜索格。
%                                       输入为正向徙动量，实际沿时延维反向循环移位。
%   gamma                             - 单位归一化多普勒引起的每符号时延增量，单位为上采样采样点。
%   L_delay_aver, L_Doppler_aver       - 接收时延、多普勒搜索网格的步长倒数。
%   L_delay_noDelayDop, L_Doppler_noDelayDop - 理论模板两轴的采样倍率，用于将初估参数换算为模板格数。
%   para, cfg                         - 使用 para.Nsym、cfg.symbol_power_weight 和 cfg.flag_delayMigration。
%
% 输出参数：
%   best_maps  - 各目标选中的残差功率面，维度为时延格 × 多普勒格 × 目标数。
%   best_pages - 每个目标所选的原补偿页索引，1 × 目标数。
%   best_peaks - 每个目标在所选页内的峰值线性索引，1 × 目标数，可用 ind2sub 得到行列。

    % 理论模板和接收搜索网格的尺寸分开使用。重构在模板网格上进行，扣除在接收网格上进行。
    [num_delay, num_doppler] = size(ambiguity_template);
    [num_search_delay, num_search_doppler, num_pages] = size(observed_maps);
    num_targets = size(initial_parameters, 2);
    num_symbol = para.Nsym;
    % 权重直接作用于各符号的功率响应，排成行向量以便按列加权。
    symbol_weights = reshape(cfg.symbol_power_weight(1:num_symbol), 1, []);
    no_migration = cfg.flag_delayMigration == 3;

    % 预计算理论模板的频率格和公共多普勒向 FFT，供所有目标和补偿页复用。
    delay_bins = ((0:num_delay - 1) - num_delay / 2).';
    doppler_bins = (0:num_doppler - 1) - num_doppler / 2;
    delay_phase_scale = (-1i * 2 * pi / num_delay) * delay_bins;
    shared_doppler_spectrum = fftshift(fft(ambiguity_template, [], 2), 2);
    % 每个目标缓存一张时延频谱。逐符号时延相位的行对应时延频点，列对应符号。
    target_delay_spectra = zeros(num_delay, numel(echo_cols), num_targets, 'like', shared_doppler_spectrum);
    weighted_delay_phases = cell(1, num_targets);

    for target_idx = 1:num_targets
        % 各目标的初估多普勒固定。做一次分数多普勒移位，再截取接收列并缓存时延频谱。
        doppler = initial_parameters(2, target_idx);
        doppler_on_template = doppler * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
        % 在多普勒频域乘线性相位，实现模板沿多普勒轴的分数格移位。
        doppler_phase = exp(-1i * 2 * pi / num_doppler * doppler_on_template * doppler_bins);
        shifted_template = ifft(fftshift(shared_doppler_spectrum .* doppler_phase, 2), [], 2);
        target_delay_spectra(:, :, target_idx) = fftshift(fft(shifted_template(:, echo_cols), [], 1), 1);

        % 第 k 个符号的时延为 tau0 + k*gamma*doppler，首符号 k=0。
        % 这是目标的时延轨迹。补偿页改变的是接收网格上用来对齐响应的移位量。
        delay = initial_parameters(1, target_idx) + (0:num_symbol-1).' .* gamma * doppler;
        delay_on_template = delay * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
        % 无徙动时所有符号共用首符号的时延相位。其余情况预存逐符号加权相位。
        if no_migration
            weighted_delay_phases{target_idx} = exp((-1i * 2 * pi / num_delay) * delay_on_template(1) * delay_bins);
        else
            % 频率格与各符号时延的外积生成逐符号相位，再乘对应的符号功率权重。
            weighted_delay_phases{target_idx} = exp(delay_phase_scale * delay_on_template.') .* symbol_weights;
        end
    end

    % 暂存当前页的所有目标响应。跨页时每个目标只保留自己的最佳残差面。
    page_responses = zeros(num_search_delay, num_search_doppler, num_targets);
    best_maps = zeros(num_search_delay, num_search_doppler, num_targets, 'like', observed_maps);
    best_values = -inf(1, num_targets);
    best_pages = ones(1, num_targets);
    best_peaks = ones(1, num_targets);

    for page_idx = 1:num_pages
        % 徙动表的正值表示响应向较大时延移动，补偿时取负号。
        % 同一页内位移相同的符号归为一组，分组关系供该页所有目标复用。
        [shifts, ~, group_index] = unique(-migration_bins(page_idx, :).', 'stable');
        num_groups = numel(shifts);
        members_by_group = accumarray(group_index, (1:num_symbol).', [num_groups, 1], @(indices) {indices});
        if no_migration
            group_weights = cellfun(@(members) sum(symbol_weights(members)), members_by_group);
        end

        % 每个目标在本页只重构一次。先抽取接收网格，再做整数循环移位。
        for target_idx = 1:num_targets
            accumulated = zeros(num_search_delay, num_search_doppler);
            delay_phases = weighted_delay_phases{target_idx};
            for group_idx = 1:num_groups
                if no_migration
                    % 组内时延相位相同，提出公共相位后只需求权重和。
                    phase_sum = group_weights(group_idx) * delay_phases;
                else
                    % 沿符号维累加本组的加权相位，保留每个时延频点的和。
                    phase_sum = sum(delay_phases(:, members_by_group{group_idx}), 2);
                end
                % IFFT 是线性的，同组先累加相位再做一次逆变换，等价于逐符号还原后求和。
                response = ifft(fftshift(target_delay_spectra(:, :, target_idx) .* phase_sum, 1), [], 1);
                % 移位量以接收网格为单位，因此在抽取时延行后再循环移位。
                accumulated = accumulated + circshift(response(echo_rows, :), shifts(group_idx), 1);
            end
            % 按符号数平均得到单位功率响应，再乘该目标的初估功率。
            page_responses(:, :, target_idx) = initial_parameters(3, target_idx) * real(accumulated / num_symbol);
        end

        for target_idx = 1:num_targets
            residual = observed_maps(:, :, page_idx);
            % 对待精炼目标 q，从本页观测 Y 减去所有 j≠q 的 P_j*A_j，保留 q 的观测响应。
            % 同一理论面可用于多个残差面，仍按 v11 的目标顺序逐项相减。
            other_targets = [1:target_idx-1, target_idx+1:num_targets];
            for other_idx = other_targets
                residual = residual - page_responses(:, :, other_idx);
            end
            % 页内找最大残差，再与该目标此前的最高峰比较。同值优先保留较早的页和格点。
            [peak_value, peak_idx] = max(residual(:));
            if page_idx == 1 || peak_value > best_values(target_idx) || ...
                    (isnan(best_values(target_idx)) && ~isnan(peak_value))
                best_values(target_idx) = peak_value;
                best_pages(target_idx) = page_idx;
                best_peaks(target_idx) = peak_idx;
                best_maps(:, :, target_idx) = residual;
            end
        end
    end
end
