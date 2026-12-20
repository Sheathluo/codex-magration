function [coarse_RM_compensate_matrix, RM_compensated_max_page, range_migra_compensate_bin_all, ...
    velocity_migra_compensate_bin_all, Migration_non] = f_AFDM_coarseRM_MF_v13(Rx_PS_remove_GPS, ...
    Tx_PS_eff_symbol, para, algorithm, cfg)
%%  版本信息
%%2026/12/11 V13.0
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Modification:
%   f_AFDM_coarseRM_MF_v8:         - 增加返回变量，返回因补偿徙动的逐列移动量; 修改日期：2026年07月21日 修改人：LuoTao
%   f_AFDM_coarseRM_MF_v9:         - 支持不徙动时不需要搜索参数;   修改日期：2026年08月29日 修改人：LuoTao
%   f_AFDM_coarseRM_MF_v10:        - 实现分段相干累积;  修改日期：2026年09月11日 修改人：LuoTao
%   f_AFDM_coarseRM_MF_v11:        - 减少函数计算量：提前根据采样率计算徙动，若不同多普勒之间的徙动完全一致，则只需要搜索一个多普勒;
%                                    修改日期：2026年10月22日 修改人：LuoTao
%   f_AFDM_coarseRM_MF_v12:        - 减少函数计算量：优化输入参数;修改日期：2026年11月4日 修改人：LuoTao
%   f_AFDM_coarseRM_MF_v13:        - 支持多目标; 1.migration_compensate_bin变量输出所有移位量，后续在精估计函数中多目标精估计要用
%                                              2.ML_value_refine_set_aver参数输出改成3维的，以便多目标估计时
%                                               去掉强目标后找不同多普勒下弱目标
%                                              3.调整函数的输出参数，函数输出强目标功率最大值所在的页
%                                              修改日期：2026年12月11日 修改人：LuoTao
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function
% Description：先对所有符号进行二维时域匹配滤波，再根据粗多普勒假设进行距离徙动补偿（时延维循环移位），最后非相干积累或分段相干累积
%
% 输入参数：
%   Rx_PS_remove_GPS               - 接收端有效 AFDM 符号矩阵，列为符号索引
%   Tx_PS_eff_symbol               - 发射端有效 AFDM 符号的 pulse-shaped 匹配滤波参考
%   para                           - AFDM 与雷达参数结构体
%   algorithm                      - 控制算法的结构体
%   cfg_trial                      - 参数配置结构体
%
% 输出参数：
%   coarse_RM_compensate_matrix     - 粗距离徙动补偿后的平均匹配滤波功率面行对应归一化时延搜索点，列对应归一化多普勒搜索点
%   RM_compensated_max_page         - 粗徙动补偿后，峰值最大的功率面的序号，根据Nor_doppler_Search_real变量来决定，
%                                       因为有些多普勒是不参加搜索的
%   range_migra_compensate_bin_all  - 距离徙动导致的位移量，
%   velocity_migra_compensate_bin_all - 速度徙动导致的位移量
%   Migration_non                   - 不补偿徙动的功率面

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % 输入矩阵已经由 f_AFDM_Rx_preprocess_v1 去掉前后保护区，每列只保留 CP + 有效 AFDM 符号，因此 RM 时间间隔也按该长度计算。
    % samples_per_symbol = para.Nc + para.Ncp + 2 * para.N_preSuffix;

    % 预分配结果向量
    est_len_delay = length(algorithm.nor_delay_search_set);
    est_doppler_len = length(algorithm.nor_doppler_search_set);

    % 加速度搜索范围
    acc = 10;
    velocity_migra_compensate_bin_all = zeros(acc, para.Nsym);
    
    % ============ 第一步：对所有符号分别进行二维匹配滤波 ============
    ML_value_all = zeros(est_len_delay, est_doppler_len, para.Nsym);
    for n_sym = 1:para.Nsym
        ML_value_all(:, :, n_sym) = f_DelayDopEst_ML_timeDomain_v10(algorithm.coarse_delay_search_step, ...
            algorithm.coarse_doppler_search_step, Tx_PS_eff_symbol(:, n_sym), Rx_PS_remove_GPS(:, n_sym), ...
            cfg.min_nor_delay, cfg.max_nor_delay, cfg.min_nor_doppler, cfg.max_nor_doppler, para.L, para.N);
    end
    % [~, max_idx_ML] = max(ML_value_all(:));
    % [~, ~, max_page_ML] = ind2sub(size(ML_value_all), max_idx_ML);
    Migration_non = sum(abs(ML_value_all).^2, 3) ./ para.Nsym;

    % figure;
    % [X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
    % mesh(X, Y, 10 * log10(abs(ML_value_all(:,:,1)) / max(max(abs(ML_value_all(:,:,1))))));
    % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
    % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
    % zlabel('Normalized average squared MF');
    % set(gca, 'FontSize', 10);
    % % axis([-inf inf -inf inf -40 2]);
    % title('接收回波匹配滤波结果-粗估计函数');

    % figure;
    % [X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
    % mesh(X, Y, 10 * log10(Migration_non / max(max(Migration_non))));
    % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
    % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
    % zlabel('Normalized average squared MF');
    % set(gca, 'FontSize', 10);
    % % axis([-inf inf -inf inf -40 2]);
    % title('接收回波匹配滤波结果-粗估计函数');

    % 如果设置不徙动，直接返回匹配滤波结果
    if cfg.flag_delayMigration == 3
        coarse_RM_compensate_matrix = zeros(est_len_delay,est_doppler_len,1);
        coarse_RM_compensate_matrix(:,:,1) = Migration_non;
        range_migra_compensate_bin_all = zeros(est_doppler_len, para.Nsym);
        RM_compensated_max_page = 1;
        return;
    end

    % 剔除徙动量相同的多普勒，以减少计算量
    Nor_doppler_Search_real = [];
    last_migration_bin = 0;
    Nor_doppler_Search_set = algorithm.nor_doppler_search_set;
    for dop_idx = 1:est_doppler_len
        % 根据当前粗多普勒假设计算每个符号的时延偏移量（整数采样点）
        velocity_search = Nor_doppler_Search_set(dop_idx) .* para.delta_f * para.c / (2*para.fc);
        %%%% 时间向量
        time_vec = (0:para.Nsym-1) * para.L * para.samples_per_symbol; %%%% !! 暂时使用符号的第一个点作为整个符号的时延
        %%%% 双程距离变化
        delta_range = velocity_search * 2 * time_vec;
        %%%% 预补偿徙动变化
        migration_delta_tau_norm = delta_range / para.c;
        % 徙动采样点转换为时延的真实徙动量
        migration_delta_tau_time = migration_delta_tau_norm / para.fs;
        % 时延的真实徙动量除以时间分辨单元，得到跨越距离门的数量
        migration_compensate = migration_delta_tau_time / cfg.delta_tau / algorithm.coarse_delay_search_step;
        if Nor_doppler_Search_set(dop_idx) >= 0
            range_migration_bin = floor(migration_compensate);
        else
            range_migration_bin = ceil(migration_compensate);
        end
        % 计算徙动量与前一次徙动量相比有没有区别，如果徙动量完全一致，那么不需要搜索这一次
        save_flag = sum(last_migration_bin - range_migration_bin);
        if save_flag == 0
            last_migration_bin = range_migration_bin;
            continue;
        else
            last_migration_bin = range_migration_bin;
            Nor_doppler_Search_real = [Nor_doppler_Search_real, Nor_doppler_Search_set(dop_idx)];
        end
    end
    % 为了防止符号数太短，根本不会导致徙动而出现的bug，就直接搜索所都有的多普勒
    if isempty(Nor_doppler_Search_real)
        fprintf("符号太少，归一化多普勒太小，未出现徙动")
        Nor_doppler_Search_real = Nor_doppler_Search_set;
    end

    % 提前定义不同多普勒补偿后的功率面
    est_doppler_len_real = numel(Nor_doppler_Search_real);
    ML_value_refine_set_tensor = zeros(est_len_delay, est_doppler_len, est_doppler_len_real);
    ML_value_seg_coher_tensor = zeros(est_len_delay, est_doppler_len, est_doppler_len_real);
    % 因补偿徙动导致的后续的逐列位移量（包含距离徙动和速度徙动的位移量）
    range_migra_compensate_bin_all = zeros(est_doppler_len_real, para.Nsym);
    % 为了补偿慢时间的多普勒
    filter_half_length = para.N_tapFiler * para.L / 2;
    data_start_offset = (para.Ncp + para.N_preSuffix) * para.L;
    % matlab从1开始的
    symbol_data_start = filter_half_length + data_start_offset + (0:para.Nsym - 1) * para.samples_per_symbol * para.L;
    symbol_data_start = symbol_data_start + 1;

    % ============ 第二步：遍历粗多普勒假设，进行距离徙动补偿和非相干积累 ============
    for dop_idx = 1:est_doppler_len_real
        % dop_idx = 31; % 补偿值为0
        % dop_idx = 20;
        % dop_idx = 46;
        % 根据当前粗多普勒假设计算每个符号的时延偏移量（整数采样点）
        velocity_search = Nor_doppler_Search_real(dop_idx) .* para.delta_f * para.c / (2*para.fc);
        %%%% 时间向量
        % time_vec = (0:para.Nsym-1) * para.L * para.samples_per_symbol + floor(para.L * para.samples_per_symbol / 2);
        time_vec = (0:para.Nsym-1) * para.L * para.samples_per_symbol; %%%% !! 暂时使用符号的第一个点作为整个符号的时延
        %%%% 双程距离变化
        delta_range = velocity_search * 2 * time_vec;
        %%%% 预补偿徙动变化
        migration_delta_tau_norm = delta_range / para.c;
        % 徙动采样点转换为时延的真实徙动量
        migration_delta_tau_time = migration_delta_tau_norm / para.fs;
        % 时延的真实徙动量除以时间分辨单元，得到跨越距离门的数量
        migration_compensate = migration_delta_tau_time / cfg.delta_tau / algorithm.coarse_delay_search_step;

        if Nor_doppler_Search_real(dop_idx) >= 0
            range_migration_bin = floor(migration_compensate);
        else
            range_migration_bin = ceil(migration_compensate);
        end
        range_migra_compensate_bin_all(dop_idx,:) = range_migration_bin;
        % 对每个符号的二维匹配滤波结果沿时延维进行循环移位（对齐峰值）
        ML_delay_aligned = zeros(size(ML_value_all));
        % ML_slow_time_doppler_aligned = zeros(size(ML_value_all));

        for n_sym = 1:para.Nsym
            % 反向移动：目标时延应减去偏移量，故取负
            shift_amount = -range_migration_bin(n_sym);
            % 使用 circshift 沿第一维（时延）循环移位
            ML_delay_aligned(:, :, n_sym) = circshift(ML_value_all(:, :, n_sym), shift_amount, 1);
            % 若希望避免循环绕回，可用下面的补零平移
            % ML_aligned(:, :, n_sym) = zeroPadShift(ML_value_all(:, :, n_sym), shift_amount);
        end

        %%%%%%%%%%%%%%%%%%%%%%% 非相干累积 %%%%%%%%%%%%%%%%%%%%%%%%%%
        % 非相干积累：幅度平方后平均（！！！非相干累积就是会放大噪声，特别是在低信噪比条件下对目标幅度的估计性能会严重下降）
        ML_value_refine_set_aver_ = sum(abs(ML_delay_aligned).^2, 3) ./ para.Nsym;
        ML_value_refine_set_tensor(:, :, dop_idx) = ML_value_refine_set_aver_;

        %%%%%%%%%%%%%%%%%%%%%%% 相干累积 %%%%%%%%%%%%%%%%%%%%%%%%%%
        % 补偿慢时间的相位
        slow_time_phase = exp(-1i * 2 * pi * Nor_doppler_Search_real(dop_idx) / (para.Nc * para.L) .* symbol_data_start);
        ML_slow_time_doppler_aligned =  ML_delay_aligned .* reshape(slow_time_phase, 1, 1, para.Nsym);
        % 相干积累
        ML_value_coh = abs(sum(ML_slow_time_doppler_aligned,3)).^2./para.Nsym^2;
        % 相干累积符号数
        num_sym_coherent = 5;
        seg_count = ceil(para.Nsym/num_sym_coherent);
        % 提前生成分段累积后的存储位置
        [row, col] = size(ML_slow_time_doppler_aligned, 1, 2);
        seg_coherent_acc = zeros([row, col, seg_count]);
        for seg_idx = 1:seg_count
            if seg_idx == seg_count
                idx = num_sym_coherent*(seg_idx-1)+1:para.Nsym;
                seg_coherent_acc(:,:,seg_idx) = abs(sum(ML_slow_time_doppler_aligned(:,:,idx),3)).^2./(length(idx))^2;
            else
                idx = num_sym_coherent*(seg_idx-1)+1:num_sym_coherent*seg_idx;
                seg_coherent_acc(:,:,seg_idx) = abs(sum(ML_slow_time_doppler_aligned(:,:,idx),3)).^2./num_sym_coherent^2;
            end
        end
        ML_value_refine_seg = sum(abs(seg_coherent_acc).^2, 3) ./ seg_count;
        ML_value_seg_coher_tensor(:,:,dop_idx) = ML_value_refine_seg;

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        % figure;
        % [X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
        % mesh(X, Y, 10 * log10(ML_value_refine_seg / max(max(ML_value_refine_seg))));
        % % mesh(X, Y, ML_value_refine_set_aver);
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % title('实际匹配滤波结果-非相干累积');
        % 
        % figure;
        % mesh(X, Y, 10 * log10(ML_value_coh / max(max(ML_value_coh))));
        % % mesh(X, Y, ML_value_refine_set_aver_co);
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % axis([-inf inf -inf inf -60 2]);
        % title('实际匹配滤波结果-相干累积');
        % 
        % figure;
        % mesh(X, Y, 10 * log10(ML_value_refine_seg / max(max(ML_value_refine_seg))));
        % % mesh(X, Y, ML_value_refine_set_aver_co);
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % % axis([-inf inf -inf inf -40 2]);
        % title('实际匹配滤波结果-分段相干累积');

    end

    %%%%%%%%%%%%%%%%%%%%%% 计算多普勒失配导致的功率损失 %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % M = para.Nsym;
    % P = samples_per_symbol * para.L;
    % D = para.Nc * para.L;
    %
    % delta_nu = 0.1;
    % residual_phase = exp(1i * 2*pi * delta_nu / D .* (0:M-1) * P);
    % coherent_power_gain = abs(sum(residual_phase) / M).^2;
    % loss_dB = 10*log10(coherent_power_gain);
    %
    % fprintf('相干功率损失 = %.2f dB\n', loss_dB);
    %%%%%%%%%%%%%%%%%%%%%% 计算多普勒失配导致的功率损失 %%%%%%%%%%%%%%%%%%%%%%%%%%%

    % ============ 第三步：按峰值锐度选择粗多普勒页面 ============
    % 选择全局最大值所在的粗补偿页，作为后续 NOMP/梯度精估计输入。
    [~, max_idx] = max(ML_value_refine_set_tensor(:));
    [~, ~, max_page] = ind2sub(size(ML_value_refine_set_tensor), max_idx);
    % ML_value_refine_set_aver = ML_value_refine_set_tensor(:, :, max_page);
    % RM_compensated_max_page = Nor_doppler_Search_real(max_page);
    coarse_RM_compensate_matrix = ML_value_refine_set_tensor;
    RM_compensated_max_page = max_page;

    % ===== 第一步：每页取出最大值 =====
    % ML_value_refine_set_tensor 是 [行, 列, 页]
    % pageMax = squeeze(max(max(ML_value_refine_set_tensor, [], 1), [], 2));  % N×1
    % 
    % % ===== 第二步：对页最大值降序排序 =====
    % [~, sortedPages] = sort(pageMax, 'descend');
    % 
    % % ===== 第三步：取第 k 大对应的页 =====
    % multi_target_power_profile = zeros(est_len_delay, est_doppler_len, cfg.num_target);
    % multi_target_doppler_est = zeros(1, cfg.num_target);
    % % for k=1:cfg.num_target
    % for k=1:1
    %     max_page = sortedPages(k);
    %     multi_target_power_profile(:,:,k) = ML_value_refine_set_tensor(:, :, max_page);
    %     multi_target_doppler_est(1,k) = Nor_doppler_Search_real(max_page);
    % end

    %{
    %%%%%%%%%%%%%%%%%%%%%%% 分段相干累积 %%%%%%%%%%%%%%%%%%%%%%%%%%
    % 用非相干累积初步估计出时延和多普勒，然后再做分段相干累积输出
    [~, max_peak_idxs] = max(ML_value_refine_set_aver(:));
    [I_row_max_refine, I_col_max_refine] = ind2sub(size(ML_value_refine_set_aver), max_peak_idxs);
    nor_delay_est = Nor_delay_Search_set(I_row_max_refine);
    nor_doppler_est = Nor_doppler_Search_set(I_col_max_refine);

    %%%% 相干累积的基本原则：
    % 一、相干时间内目标移动距离不超过距离分辨率(速度)；
    % 二、相关时间内目标多普勒频移不超过多普勒分辨率(加速度)；
    % 三、相干时间目标的RCS起伏不超过阈值；
    % 根据距离分辨率计算相干累积的最长时间
    coherent_time_range = para.delta_range_rad/(abs(nor_doppler_est)*para.delta_f*para.lambda);
    % 根据多普勒分辨率计算相干累积的最长时间
    % coherent_time_doppler = para.delta_fd;
    time_AFDM_upsample = para.samples_per_symbol*para.L/para.fs_up;
    % num_sym_coherent = floor(coherent_time_range/time_AFDM_upsample);
    num_sym_coherent = 15;
    % 分段相干累积
    seg_count = ceil(para.Nsym/num_sym_coherent);
    % 提前生成分段累积后的存储位置
    [row, col] = size(ML_aligned, 1, 2);
    seg_coherent_acc = zeros([row, col, seg_count]);
    for seg_idx = 1:seg_count
        if seg_idx == seg_count
            idx = num_sym_coherent*(seg_idx-1)+1:para.Nsym;
            seg_coherent_acc(:,:,seg_idx) = abs(sum(ML_value_all(:,:,idx),3)).^2./(length(idx))^2;
        else
            idx = num_sym_coherent*(seg_idx-1)+1:num_sym_coherent*seg_idx;
            seg_coherent_acc(:,:,seg_idx) = abs(sum(ML_value_all(:,:,idx),3)).^2./num_sym_coherent^2;
        end
    end
    % 分段相干累积后再做相干累积
    ML_value_refine_set_aver_co = sum(abs(seg_coherent_acc).^2, 3) ./ seg_count;
    %%%%%%%%%%%%%%%%%%%%%%% 分段相干累积 %%%%%%%%%%%%%%%%%%%%%%%%%%
    %}

    % figure;
    % [X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
    % mesh(X, Y, 10 * log10(ML_value_refine_set_tensor(:,:,max_page) / max(max(ML_value_refine_set_tensor(:,:,max_page)))));
    % % mesh(X, Y, ML_value_refine_set_aver);
    % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
    % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
    % zlabel('Normalized average squared MF');
    % set(gca, 'FontSize', 10);
    % title('最大值-补偿徙动后-非相干累积-粗估计函数');

    % figure;
    % [X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
    % mesh(X, Y, 10 * log10(ML_value_coh / max(max(ML_value_coh))));
    % % mesh(X, Y, ML_value_refine_set_aver_co);
    % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
    % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
    % zlabel('Normalized average squared MF');
    % set(gca, 'FontSize', 10);
    % % axis([-inf inf -inf inf -80 2]);
    % title('分段相干累积-粗估计函数');


end

% ===== 辅助函数：补零平移（非循环） =====
function shifted = zeroPadShift(mat, shift)
    % mat: 二维矩阵（时延 × 多普勒）
    % shift: 整数，正数向下平移（时延增加），负数向上平移（时延减少）
    [N_delay, N_dopp] = size(mat);
    shifted = zeros(N_delay, N_dopp);
    if shift > 0
        % 向下平移：底部移出，顶部补零
        shifted(shift+1:end, :) = mat(1:end-shift, :);
    elseif shift < 0
        % 向上平移：顶部移出，底部补零
        shifted(1:end+shift, :) = mat(-shift+1:end, :);
    else
        shifted = mat;
    end
end
