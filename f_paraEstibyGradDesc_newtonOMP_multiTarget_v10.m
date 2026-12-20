function [set_nor_parameters_esti] = f_paraEstibyGradDesc_newtonOMP_multiTarget_v10(ML_value_refine_set_aver_matrix, ...
    AmbigFunc_pulsedAFDM, Nor_delay_refineSearch_set, Nor_Doppler_refineSearch_set, ...
    L_delay, L_Doppler, max_norDelay, max_norDoppler, N_delay_peak, N_Doppler_peak, ...
    Num_iter_single, Num_iter_cyclic, Th_noTarget, Max_num_target, Migration_non, para, cfg)
%% 版本信息
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function
% Description：基于理论模糊函数构造，利用牛顿迭代估计的多目标归一化时延、多普勒和功率
% Modification：
%               - 修改内容：
%                 1.适配多目标；
%                 2.优化了函数的输出参数  
%                 版本：v10 修改时间：2026年12月11日 修改人：LuoTao
%               - 修改内容：输入增加了不补偿的非相干累积结果，但是还是要使用补偿后的累积结果作粗估计。
%                 版本：v9 修改时间：2026年07月17日；修改人：LuoTao。
% 算法流程：
%   1. 根据输入门限和经验下限确定最终检测门限。
%   2. 在当前残差匹配滤波面中寻找最大峰值，若低于门限则停止。
%   3. 以峰值为中心裁剪局部时延/多普勒窗口，做单目标 Newton refine。
%   4. 对所有已检测目标做循环 refinement，降低目标间互扰。
%   5. 重构并扣除所有已检测目标的匹配滤波响应，更新残差并进入下一轮 OMP。
%
% 输入参数：
%   ML_value_refine_set_aver_matrix - 接收数据得到的二维平均匹配滤波功率面集合，每个补偿后的多普勒的功率面都在
%   AmbigFunc_pulsedAFDM            - 脉冲成形后的AFDM理论模糊函数
%   Nor_delay_refineSearch_set      - 归一化时延搜索集合
%   Nor_Doppler_refineSearch_set    - 归一化多普勒搜索集合
%   L_delay, L_Doppler              - 接收端时延/多普勒搜索过采样倍数
%   max_norDelay, max_norDoppler    - 重构目标回波时使用的最大归一化时延/多普勒
%   N_delay_peak, N_Doppler_peak    - 峰值附近用于 Newton refine 的局部窗口半宽
%   Num_iter_single                 - 单目标 Newton refine 最大迭代控制参数
%   Num_iter_cyclic                 - 多目标循环 refinement 轮数
%   Th_noTarget                     - 无目标检测门限
%   Max_num_target                  - OMP 最多检测目标数
%   Migration_non                   - 未做距离徙动补偿的非相干累积结果
%   para                            - 系统参数结构体
%   cfg                             - 仿真参数结构体
% 输出参数：
%   set_nor_parameters_esti - 3 x Num_detected_target 估计矩阵
%                             第 1 行：归一化时延
%                             第 2 行：归一化多普勒
%                             第 3 行：目标匹配滤波功率/增益估计
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% 1. 输入检查及反复使用参数的初始化
    % 为了尽量保证代码少改动，先把需要用的参数从结构体中取出来
    Ts = para.Ts;                       % 采样间隔
    fs_up = para.fs_up;                 % 上采样后采样率
    N = para.Nc;                        % AFDM 子载波数
    L = para.L;                         % 过采样倍数
    delta_f = para.delta_f;             % 子载波间隔
    num_symbol = para.Nsym;             % 符号数量
    % 所有真实搜索的多普勒补偿的位移量
    all_RM_compensate_bin = cfg.all_RM_compensate_bin;
    % 此时估计的目标功率最高所在的页，对于估计的第一个目标而言由外部粗估计函数返回，后续不同目标需要更新
    this_targ_RM_comp_max_page = cfg.RM_compensated_max_page;
    % 功率最高所在的页所对应补偿了多少徙动，对于估计的第一个目标而言由外部粗估计函数返回，后续不同目标需要更新,第一行表示的距离徙动，第二行预留速度徙动
    this_targ_RM_VM_comp_bin = [all_RM_compensate_bin(this_targ_RM_comp_max_page, :); zeros(1,num_symbol)];

    % 取最强的目标的功率面
    ML_value_refine_set_aver = ML_value_refine_set_aver_matrix(:,:,cfg.RM_compensated_max_page);
    % ML_value_refine_set_aver = ML_value_refine_set_aver_matrix;
    % 默认返回空集；只有检测到目标后才裁剪为 3 x Num_detected_target。
    [Len_x, Len_y] = size(ML_value_refine_set_aver);

    % 离线理论模糊函数的采样倍率。
    L_delay_noDelayDop = 2;
    L_Doppler_noDelayDop = 2;
    L_delay_aver = 1 / (Nor_delay_refineSearch_set(2) - Nor_delay_refineSearch_set(1));
    L_Doppler_aver = 1 / (Nor_Doppler_refineSearch_set(2) - Nor_Doppler_refineSearch_set(1));
    delay_grid_step = Nor_delay_refineSearch_set(2) - Nor_delay_refineSearch_set(1);
    Doppler_grid_step = Nor_Doppler_refineSearch_set(2) - Nor_Doppler_refineSearch_set(1);
    Delta_tau = 1 / fs_up / L_delay_aver / (L_delay_noDelayDop / L_delay_aver);
    Delta_v = delta_f / L_Doppler_aver / (L_Doppler_noDelayDop / L_Doppler_aver);

    % 重构目标响应后，只截取接收搜索范围对应的二维功率面。
    echo_rows = 1:L_delay_noDelayDop:max_norDelay * L * L_delay_noDelayDop;
    echo_cols = N * L * L_Doppler_noDelayDop / 2 - max_norDoppler * L * L_Doppler_noDelayDop / 2 + 1 : ...
        N * L * L_Doppler_noDelayDop / 2 + max_norDoppler * L * L_Doppler_noDelayDop / 2;

    % 考虑强目标消除后的残留误差，沿用 v1 的经验门限下限以抑制假目标。
    max_ML_value = max(ML_value_refine_set_aver(:));
    Th_noTarget = max(Th_noTarget, 0.0044 * max_ML_value);

    % 预分配最多 Max_num_target 个目标，避免每检测一个目标都动态扩展矩阵。
    set_nor_parameters_esti = nan(3, Max_num_target);
    set_index_delay_set_fracEst = zeros(Max_num_target, 2 * N_delay_peak + 1);
    set_index_Doppler_set_fracEst = zeros(Max_num_target, 2 * N_Doppler_peak + 1);

    ML_value_residual = ML_value_refine_set_aver;
    Num_detected_target = 0;                        % 用于记录检测的是第几个目标

    % 计算徙动的系数，如果要修改徙动的计算规则，则需要修改这个参数
    samples_per_symbol = para.Nc + para.Ncp + 2 * para.N_preSuffix;
    gamma = samples_per_symbol * L * delta_f / para.fc;
    if cfg.flag_delayMigration == 3
        gamma = 0;
    end 
    
    % 正常 Newton 步不做限制；仅当原始步长超过一个粗网格时触发保护，
    % 并将该异常更新缩放到半个网格以内，避免跳出当前主峰吸引域。
    newton_step_guard_threshold = [delay_grid_step; Doppler_grid_step];
    max_guarded_newton_step = 0.5 * newton_step_guard_threshold;
    
    % 先对模糊函数做FFT
    AFDM_AF_F = fft(AmbigFunc_pulsedAFDM, [], 1);
    %% 2. OMP 检测、Newton 精估计和循环 SIC
    while Num_detected_target < Max_num_target
        
        %% 此次循环中所估计目标的参数
        % 正在估计第几个目标
        Num_detected_target = Num_detected_target + 1;
        %% 2.1 在当前残差面中检测最大峰值
        [value_max_refine, max_idx] = max(ML_value_residual(:));
        [I_row_max_refine, I_col_max_refine] = ind2sub(size(ML_value_residual), max_idx);

        % 为了低SNR仿真
        % if value_max_refine <= Th_noTarget
        %     break;
        % end

        %% 2.2 构造峰值附近的局部 refine 窗口
        % 当峰值靠近边界时，只平移局部窗口中心；粗估计仍使用原峰值索引，防止索引越界
        I_row_window_center = min(max(I_row_max_refine, N_delay_peak + 1), Len_x - N_delay_peak);
        I_col_window_center = min(max(I_col_max_refine, N_Doppler_peak + 1), Len_y - N_Doppler_peak);
        % 建立索引
        index_delay_set_fracEst = I_row_window_center - N_delay_peak:I_row_window_center + N_delay_peak;
        index_Doppler_set_fracEst = I_col_window_center - N_Doppler_peak:I_col_window_center + N_Doppler_peak;

        nor_delay_est = Nor_delay_refineSearch_set(I_row_max_refine);
        nor_Doppler_est = Nor_Doppler_refineSearch_set(I_col_max_refine);
        % 粗补偿徙动后的匹配滤波功率面
        D_func = ML_value_residual(index_delay_set_fracEst, index_Doppler_set_fracEst);
        % 未补偿徙动的功率面
        % D_func_migration = Migration_non(index_delay_set_fracEst, index_Doppler_set_fracEst);

        % figure;
        % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
        % mesh(X, Y, 10 * log10(D_func / max(max(D_func))));
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % title('截取出的粗补偿徙动后实际匹配滤波');
        %
        % figure;
        % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
        % mesh(X, Y, 10 * log10(D_func_migration / max(max(D_func_migration))));
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % title('未补偿徙动的实际匹配滤波');

        %% 2.3 对新检测目标执行单目标 Newton refine
        nor_tau_list = Nor_delay_refineSearch_set(index_delay_set_fracEst) / ...
            L_delay_aver * L_delay_noDelayDop;
        nor_v_list = Nor_Doppler_refineSearch_set(index_Doppler_set_fracEst) / ...
            L_Doppler_aver * L_Doppler_noDelayDop;
        % 仍以补偿后功率面的离散峰值作为 Newton 初值。前级补偿量已经包含在v7 理论面中，不再额外用平均残余徙动修正初值，避免采样点级徙动时
        % 因逐符号近似造成系统性时延偏差。
        tau_prev = nor_delay_est;
        doppler_prev = nor_Doppler_est;

        P_prev = value_max_refine;
        max_newton_iter = max(1, Num_iter_single - 1);
        
        fprintf('\n第%d次粗估计结果:\n', Num_detected_target);
        fprintf('粗估计时延= %.4f \n', tau_prev);
        fprintf('粗估计多普勒= %.4f \n', doppler_prev);
        fprintf('粗估计幅度= %.4f \n', P_prev);

        for iter = 1:max_newton_iter
            % 梯度函数返回局部模型相对 delay/Doppler 的一阶和二阶信息。
            % [Ja_matrix, He_matrix] = f_grad2DAmbigFunc_dealyDoppler_noParfor_newton_v8( ...
            %     tau_prev, doppler_prev, AmbigFunc_pulsedAFDM, D_func, nor_tau_list, ...
            %     nor_v_list, index_delay_set_fracEst, index_Doppler_set_fracEst, Ts, delta_f, ...
            %     Delta_tau, Delta_v, N, L, L_delay, L_Doppler, L_delay_noDelayDop, ...
            %     L_Doppler_noDelayDop, max_norDelay, max_norDoppler, P_prev, para, D_func, cfg);

            [Ja_matrix, He_matrix] = f_grad2DAmbigFunc_dealyDoppler_noParfor_newton_v9( ...
                tau_prev, doppler_prev, AFDM_AF_F, index_delay_set_fracEst, index_Doppler_set_fracEst, ...
                Delta_tau, Delta_v, L_delay, L_Doppler, L_delay_noDelayDop, L_Doppler_noDelayDop, ...
                P_prev, D_func, this_targ_RM_VM_comp_bin, para, cfg);

            % 使用线性方程求解代替显式矩阵求逆，提高数值稳定性。
            %%%%%%%%%%%%%%%%%%%% 优化方法一：全步长牛顿法 %%%%%%%%%%%%%%%%%%%%%%
            del_delayDoppler_raw = He_matrix \ Ja_matrix;

            %%%%%%%%%%%%%%%%%%%% 优化方法二：牛顿法-硬约束步长 %%%%%%%%%%%%%%%%%%%%%%
            % 使用一个函数来判断，如果补偿超过一个时延或者多普勒网格，直接缩放搜索步长，避免发散。
            del_delayDoppler = f_guardNewtonDelayDopplerStep(del_delayDoppler_raw, ...
                newton_step_guard_threshold, max_guarded_newton_step);

            tau_new = tau_prev - del_delayDoppler(1);
            doppler_new = doppler_prev - del_delayDoppler(2);
            % tau_new = 5.1686;
            % doppler_new = -5.5693;
            % 估计目标幅度
            % 根据估计出的时延和多普勒计算时延徙动
            if cfg.flag_delayMigration == 3
                gamma = 0;
            end

            tau_new_migration = tau_new + (0:num_symbol-1).' .* gamma * doppler_new;

            nor_delay_esti_upSam = tau_new_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
            nor_Doppler_esti_upSam = doppler_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);

            % theoretical_echo_unit = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v5(AmbigFunc_pulsedAFDM, ...
            %     1, nor_delay_esti_upSam, nor_Doppler_esti_upSam, para, echo_rows, echo_cols, cfg);
            theoretical_echo_unit = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6(AmbigFunc_pulsedAFDM, ...
                1, nor_delay_esti_upSam, nor_Doppler_esti_upSam, echo_rows, echo_cols, this_targ_RM_VM_comp_bin, para, cfg);
            theoretical_echo_local = theoretical_echo_unit(index_delay_set_fracEst, index_Doppler_set_fracEst);

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % figure
            % plot(Nor_delay_refineSearch_set, 10*log10(abs(ML_value_residual(:,I_col_max_refine))./max(max(abs(echo_unit)))), '-b*');
            % hold on;
            % plot(Nor_delay_refineSearch_set, 10*log10(abs(echo_unit(:,I_col_max_refine))./max(max(abs(echo_unit)))), '--ro');
            % xline(cfg.delay_vec, 'g--');
            % grid on; axis([-inf inf -30 2]);
            % set(gca,'FontSize',10);
            % xlabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % ylabel('Normalized average squared MF');
            % legend('Received','Reconstructed', 'True delay','Location','south');
            % annotation('textbox', [0.45 0.8 0.1 0.1], 'String', ['$\hat \tau = $', num2str(tau_new,'%10.5f')], ...
            %     'FitBoxToText', 'on', 'EdgeColor','none', 'FontSize', 10,'Interpreter','latex');
            % title('时延切片对比');
            %
            % figure
            % plot(Nor_Doppler_refineSearch_set, 10*log10(abs(ML_value_residual(I_row_max_refine,:))./max(max(abs(echo_unit)))), '-b*');
            % hold on;
            % plot(Nor_Doppler_refineSearch_set, 10*log10(abs(echo_unit(I_row_max_refine,:))./max(max(abs(echo_unit)))), '--ro');
            % xline(cfg.doppler_vec, 'g--');
            % grid on; axis([-inf inf -30 2]);
            % set(gca,'FontSize',10);
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % ylabel('Normalized average squared MF');
            % legend('Received','Reconstructed', 'True doppler','Location','south');
            % annotation('textbox', [0.45 0.8 0.1 0.1], 'String', ['$\hat \nu = $', num2str(doppler_new,'%10.5f')], ...
            %     'FitBoxToText', 'on', 'EdgeColor','none', 'FontSize', 10,'Interpreter','latex');
            % title('多普勒切片对比');
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % P_fit = sum(D_func .* echo_local, "all") / sum(echo_local.^2, "all");
            %
            % R_unit  = D_func - echo_local;
            % R_shape = D_func - P_fit * echo_local;
            %
            % figure;
            % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
            % % mesh(X, Y, 10 * log10(R_unit / max(max(R_unit))));
            % mesh(X, Y, R_unit);
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % % axis([-inf inf -inf inf -40 2]);
            % % title('构造的理论模糊函数');
            %
            % figure;
            % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
            % mesh(X, Y, R_shape);
            % % mesh(X, Y, 10 * log10(R_shape / max(max(R_shape))));
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % % title('接收回波匹配滤波结果');
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            % figure;
            % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
            % mesh(X, Y, 10 * log10(D_func / max(max(D_func))));
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % title('移位后实际匹配滤波');
            % 
            % figure;
            % % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
            % [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
            % % mesh(X, Y, 10 * log10(theoretical_echo_local / max(max(theoretical_echo_local))));
            % mesh(X, Y, 10 * log10(theoretical_echo_unit));
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % title('移位后理论模糊函数');

            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % save_file = 'ERR_result.mat';
            % var_name  = 'data_cube';
            %
            % new_matrix = err;   % 每次的二维矩阵
            %
            % if exist(save_file, 'file')
            %     S = load(save_file);
            %     data_cube = S.data_cube;
            %     data_cube(:, :, end+1) = new_matrix;
            % else
            %     data_cube = new_matrix;
            % end
            %
            % save(save_file, var_name);
            %
            % S = load('ERR_result.mat');
            % data_cube = S.data_cube;
            % junzhi = mean(data_cube,3);
            %
            %
            % figure;
            % [X, Y] = meshgrid(index_Doppler_set_fracEst, index_delay_set_fracEst);
            % mesh(X, Y, junzhi);
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % title('残差均值');
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            % 在求幅度的时候使用符号的均值来做一下归一化
            P_new = sum(D_func .* theoretical_echo_local, "all") ./ norm(theoretical_echo_local, 'fro')^2 / cfg.weight_symbol_mean;
            cost = norm(D_func - P_new * theoretical_echo_local, 'fro')^2;

            del_iter = norm([tau_new, doppler_new, P_new] - [tau_prev, doppler_prev, P_prev]);
            tau_prev = tau_new;
            doppler_prev = doppler_new;
            P_prev = P_new;

            % if mod(iter, 4) == 1
            if mod(iter, 1) == 0
            % if iter == 5
                fprintf('\n第%d个目标:', Num_detected_target);
                fprintf('\n第%d轮迭代:\n', iter);
                fprintf('真实归一化时延= %.5f \n', cfg.delay_vec(Num_detected_target));
                fprintf('估计归一化时延= %.5f \n', tau_prev);
                fprintf('归一化时延估计误差 = %.5f \n', cfg.delay_vec(Num_detected_target) - tau_prev);

                fprintf('真实归一化多普勒= %.5f \n', cfg.doppler_vec(Num_detected_target));
                fprintf('估计归一化多普勒= %.5f \n', doppler_prev);
                fprintf('归一化多普勒估计误差 = %.5f \n', cfg.doppler_vec(Num_detected_target) - doppler_prev);

                fprintf('估计幅度= %.5f \n', sqrt(P_prev));
                fprintf('真实幅度= %.5f \n', cfg.chan_coef(Num_detected_target));
                fprintf('幅度估计误差= %.5f \n', cfg.chan_coef(Num_detected_target)-sqrt(P_prev));

                fprintf('\n三个估计误差的范数 = %.13f \n', del_iter);
                fprintf('损失值 = %.6f \n', cost);
            end

            if del_iter < 1e-10
                break;
            end
        end

        target_para_esti = [tau_prev; doppler_prev; P_prev];
        % 按照随机产生的内容保留规定位数的小数
        target_para_esti = round(target_para_esti, cfg.decimals);
        % 保存新目标参数及其窗口索引，供后续循环 精估计 重复使用。
        
        set_nor_parameters_esti(:, Num_detected_target) = target_para_esti;
        set_index_delay_set_fracEst(Num_detected_target, :) = index_delay_set_fracEst;
        set_index_Doppler_set_fracEst(Num_detected_target, :) = index_Doppler_set_fracEst;

        %% 2.4 用粗估计的所有多普勒补偿的功率面减去已估计出的强目标相应，然后再在所有功率面中找最大值的以获取弱目标
        %%%%%%%%%%%%%%%%%%%%% 测试徙动条件下消除强目标的可行性 %%%%%%%%%%%%%%%%%%%%%
        % 估计出强目标参数后，用匹配滤波结果减去强目标的响应，以找出弱目标。这里去掉强目标的时候要成估计出来的幅度值
        minus_strong_target_MF_profile = ML_value_refine_set_aver - P_prev * theoretical_echo_unit;
        minus_strong_target_MF_profile(minus_strong_target_MF_profile < 0) = 0.001;
        figure;
        [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
        mesh(X, Y, 10*log10(minus_strong_target_MF_profile));
        ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        zlabel('Normalized average squared MF');
        set(gca, 'FontSize', 10);
        title('接收回波减去强目标响应-剩弱目标的响应');
        %%%%%%%%%%%%%%%%%%%%% 测试徙动条件下消除强目标的可行性 %%%%%%%%%%%%%%%%%%%%%
        tau_new_migration = tau_prev + (0:num_symbol-1).' .* gamma * doppler_prev;
        nor_delay_esti_upSam = tau_new_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
        nor_Doppler_esti_upSam = doppler_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
        % 先建一个徙动移位矩阵，预留速度徙动的位置
        compensation_shift = zeros(2, num_symbol);
        % 真实搜索的多普勒数量
        real_search_doppler = size(all_RM_compensate_bin,1);
        % 每个搜索的多普勒导致的移位都要记录下来
        theoretical_recon_echo_matrix = zeros([size(theoretical_echo_unit),real_search_doppler]);
        % 逐个生成在该多普勒下强目标移位后的具体响应
        for real_dopp_idx = 1:real_search_doppler
            compensation_shift(1,:) = all_RM_compensate_bin(real_dopp_idx,:);
            theoretical_recon_echo_matrix(:,:,real_dopp_idx) = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6( ...
                AmbigFunc_pulsedAFDM, 1, nor_delay_esti_upSam, nor_Doppler_esti_upSam, ...
                echo_rows, echo_cols, compensation_shift, para, cfg);
        end
       
        % 用粗估计得到的功率面组成的三维矩阵减掉理论构造出的强目标的，理论上在所有功率面都会只剩下弱目标的响应
        MF_profile_matrix_residual = ML_value_refine_set_aver_matrix - P_prev * theoretical_recon_echo_matrix;
        
        [~, max_idx_week_target] = max(MF_profile_matrix_residual(:));
        [~, ~, max_page_week_target] = ind2sub(size(MF_profile_matrix_residual), max_idx_week_target);
        MF_profile_week_target = MF_profile_matrix_residual(:, :, max_page_week_target);
        % MF_profile_week_target(MF_profile_week_target < 0) = 0.001;

        figure;
        [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
        MF_profile_week_target(MF_profile_week_target < 0) = 0.001;
        % MF_profile_week_target = abs(MF_profile_week_target);
        % mesh(X, Y, 10 * log10(MF_profile_week_target / max(max(MF_profile_week_target))));
        mesh(X, Y, 10 * log10(MF_profile_week_target));
        % mesh(X, Y, MF_profile_week_target);
        ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        zlabel('Normalized average squared MF');
        set(gca, 'FontSize', 10);
        title('去掉强目标后残差');
        % 去掉强目标后剩下的功率峰值最高的弱目标响应
        ML_value_residual = MF_profile_week_target;
        % this_targ_RM_comp_max_page = max_idx_week_target;
        % 峰值最高的弱目标响应对应的粗估计多普勒位移量
        this_targ_RM_VM_comp_bin = [all_RM_compensate_bin(max_page_week_target, :); zeros(1,num_symbol)];

        
        %{
        %% 2.4 循环精细估计：扣除其他目标后重新估计当前目标
        for num_cyclic = 1:Num_iter_cyclic
            for n = Num_detected_target:-1:1
                % 扣除强目标后的目标回波匹配滤波功率面
                echo_otherTarget_esti = zeros(Len_x, Len_y);

                for k = 1:Num_detected_target
                    if k ~= n
                        % 展开 reconstruct_target_echo：重构第 k 个其他目标。
                        nor_delay_esti = set_nor_parameters_esti(1, k);
                        nor_Doppler_esti = set_nor_parameters_esti(2, k);
                        P_esti = set_nor_parameters_esti(3, k);

                        tau_new_migration = nor_delay_esti + (0:para.Nsym-1).' .* gamma * nor_Doppler_esti;
                        nor_delay_esti_upSam = tau_new_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                        % nor_delay_esti_upSam = nor_delay_esti * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                        nor_Doppler_esti_upSam = nor_Doppler_esti * L_Doppler_aver * ...
                            (L_Doppler_noDelayDop / L_Doppler_aver);

                        echo_target_esti = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v5( ...
                            AmbigFunc_pulsedAFDM_noDelayDop, P_esti, nor_delay_esti_upSam, nor_Doppler_esti_upSam, ...
                            para, echo_rows, echo_cols, cfg);

                        echo_otherTarget_esti = echo_otherTarget_esti + echo_target_esti;
                    end
                end

                % 当前目标观测面 = 原始功率面 - 其他已检测目标的理论响应。
                echo_Target_n_esti = ML_value_refine_set_aver - echo_otherTarget_esti;
                index_delay_n = set_index_delay_set_fracEst(n, :);
                index_Doppler_n = set_index_Doppler_set_fracEst(n, :);
                D_func = echo_Target_n_esti(index_delay_n, index_Doppler_n);

                %% 对第 n 个已检测目标展开单目标 Newton refine
                nor_tau_list = Nor_delay_refineSearch_set(index_delay_n) / L_delay_aver * L_delay_noDelayDop;
                nor_v_list = Nor_Doppler_refineSearch_set(index_Doppler_n) / L_Doppler_aver * L_Doppler_noDelayDop;

                tau_prev = set_nor_parameters_esti(1, n);
                doppler_prev = set_nor_parameters_esti(2, n);
                P_prev = set_nor_parameters_esti(3, n);
                max_newton_iter = max(1, Num_iter_single - 1);

                for iter = 1:max_newton_iter
                    % 梯度函数返回局部模型相对 delay/Doppler 的一阶和二阶信息。
                    [Ja_matrix, He_matrix] = f_grad2DAmbigFunc_dealyDoppler_noParfor_newton_v8( ...
                        tau_prev, doppler_prev, AmbigFunc_pulsedAFDM_noDelayDop, D_func, ...
                        nor_tau_list, nor_v_list, index_delay_set_fracEst, index_Doppler_set_fracEst, ...
                        Ts, delta_f, Delta_tau, Delta_v, N, L, L_delay, L_Doppler, ...
                        L_delay_noDelayDop, L_Doppler_noDelayDop, max_norDelay, ...
                        max_norDoppler, P_prev, para, D_func, cfg);

                    % 使用线性方程求解代替显式矩阵求逆，提高数值稳定性。
                    %%%%%%%%%%%%%%%%%%%% 优化方法一：正常牛顿法 %%%%%%%%%%%%%%%%%%%%%%
                    del_delayDoppler_raw = He_matrix \ Ja_matrix;
                    del_delayDoppler = f_guardNewtonDelayDopplerStep(del_delayDoppler_raw, ...
                        newton_step_guard_threshold, max_guarded_newton_step);

                    %%%%%%%%%%%%%%%%%%%% 优化方法二：Levenberg-Marquardt (LM)​ 方法 %%%%%%%%%%%%%%%%%%%%%%
                    % lambda = 0.001; % 初始阻尼系数
                    % He_lm = He_matrix + lambda * diag(diag(He_matrix)); % 或者 eye(size(He_matrix))
                    % del_delayDoppler = He_lm \ Ja_matrix;

                    tau_new = tau_prev - del_delayDoppler(1);
                    doppler_new = doppler_prev - del_delayDoppler(2);

                    % 估计目标幅度
                    % 根据估计出的时延和多普勒计算时延徙动
                    tau_new_migration = tau_new + (0:para.Nsym-1).' .* gamma * doppler_new;

                    % 展开单位功率目标响应的重构与局部功率更新。
                    % nor_delay_esti_upSam = tau_new * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                    nor_delay_esti_upSam = tau_new_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                    nor_Doppler_esti_upSam = doppler_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);

                    echo_unit = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v5( ...
                        AmbigFunc_pulsedAFDM_noDelayDop, 1, nor_delay_esti_upSam, nor_Doppler_esti_upSam, ...
                        para, echo_rows, echo_cols, cfg);
                    echo_local = echo_unit(index_delay_set_fracEst, index_Doppler_set_fracEst);
                    P_new = sum(sum(D_func .* echo_local)) ./ norm(echo_local, 'fro')^2;

                    del_iter = norm([tau_new, doppler_new, P_new] - [tau_prev, doppler_prev, P_prev]);
                    tau_prev = tau_new;
                    doppler_prev = doppler_new;
                    P_prev = P_new;

                    if mod(iter, 1) == 0
                        fprintf('\n 循环估计过程 \n');
                        fprintf('\n第%d轮迭代:\n', iter);
                        fprintf('真实归一化时延= %.5f \n', cfg.delay_vec(1));
                        fprintf('估计归一化时延= %.5f \n', tau_prev);
                        fprintf('归一化时延估计误差 = %.5f \n', cfg.delay_vec(1) - tau_prev);

                        fprintf('真实归一化多普勒= %.5f \n', cfg.doppler_vec(1));
                        fprintf('估计归一化多普勒= %.5f \n', doppler_prev);
                        fprintf('归一化多普勒估计误差 = %.5f \n', cfg.doppler_vec(1) - doppler_prev);

                        fprintf('估计幅度= %.5f \n', P_prev);
                        fprintf('三个估计误差的范数 = %.13f \n', del_iter);
                        fprintf('损失值 = %.6f \n', cost);
                    end


                    if del_iter < 1e-13
                        break;
                    end
                end

                set_nor_parameters_esti(:, n) = [tau_prev; doppler_prev; P_prev];
            end
        end

        %% 2.5 SIC：重构所有已检测目标并更新残差面
        echo_detectTarget_esti = zeros(Len_x, Len_y);
        for k = 1:Num_detected_target
            % 展开 reconstruct_target_echo：重构第 k 个已检测目标。
            nor_delay_esti = set_nor_parameters_esti(1, k);
            nor_Doppler_esti = set_nor_parameters_esti(2, k);
            P_esti = set_nor_parameters_esti(3, k);

            tau_new_migration = nor_delay_esti + (0:para.Nsym-1).' .* gamma * nor_Doppler_esti;
            nor_delay_esti_upSam = tau_new_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
            % nor_delay_esti_upSam = nor_delay_esti * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
            nor_Doppler_esti_upSam = nor_Doppler_esti * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
            echo_unit = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v5( ...
                AmbigFunc_pulsedAFDM_noDelayDop, P_esti, nor_delay_esti_upSam, nor_Doppler_esti_upSam, ...
                para, echo_rows, echo_cols, cfg);

            echo_target_esti = echo_unit;
            echo_detectTarget_esti = echo_detectTarget_esti + echo_target_esti;
        end
        ML_value_residual = ML_value_refine_set_aver - echo_detectTarget_esti;

        % 若残差中没有超过门限的峰值，则认为没有新的可检测目标。
        max_ML_value_residual = max(ML_value_residual(:));
        if max_ML_value_residual <= Th_noTarget
            break;
        end
        %}
    end
     
    %% 3. 整理输出
    % 裁剪掉预分配但未使用的列，恢复与 v4 一致的输出尺寸。
    if Num_detected_target == 0
        set_nor_parameters_esti = [];
    else
        set_nor_parameters_esti = set_nor_parameters_esti(:, 1:Num_detected_target);
    end

end
