function [Refine_Newton_esti_parameters] = f_paraEstibyGradDesc_newtonOMP_multiTarget_v11(ML_value_refine_set_aver_matrix, ...
    AmbigFunc_pulsedAFDM, Nor_delay_refineSearch_set, Nor_Doppler_refineSearch_set, ...
    L_delay, L_Doppler, max_norDelay, max_norDoppler, N_delay_peak, N_Doppler_peak, ...
    Num_iter_single, Num_iter_cyclic, Th_noTarget, Max_num_target, Migration_non, para, cfg)
%% 版本信息
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Function
% Description：基于理论模糊函数构造，利用牛顿迭代估计的多目标归一化时延、多普勒和功率
% Modification：
%               - 修改内容：用归一化网格步长和观测尺度下的拟合代价联合判断内层循环停止。
%                 版本：v11 修改时间：2026年12月14日 修改人：codex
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
%   Refine_Newton_esti_parameters - 3 x Num_detected_target 估计矩阵
%                             第 1 行：归一化时延
%                             第 2 行：归一化多普勒
%                             第 3 行：目标匹配滤波功率/增益估计
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% 1. 输入检查及反复使用参数的初始化
    % 为了尽量保证代码少改动，先把需要用的参数从结构体中取出来
    fs_up = para.fs_up;                 % 上采样后采样率
    N = para.Nc;                        % AFDM 子载波数
    L = para.L;                         % 过采样倍数
    delta_f = para.delta_f;             % 子载波间隔
    num_symbol = para.Nsym;             % 符号数量
    % 所有真实搜索的多普勒补偿的位移量
    all_migra_compensate_bin = cfg.all_RM_compensate_bin;
    % 此时估计的目标功率最高所在的页，对于估计的第一个目标而言由外部粗估计函数返回，后续不同目标需要更新
    this_targ_migra_comp_max_page = cfg.RM_compensated_max_page;
    % 记录所有目标补偿后对应的最大页
    all_targ_migra_comp_max_page = this_targ_migra_comp_max_page;
    % 功率最高所在的页所对应补偿了多少徙动，对于估计的第一个目标而言由外部粗估计函数返回，后续不同目标需要更新,第一行表示的距离徙动，第二行预留速度徙动
    this_targ_RM_VM_comp_bin = [all_migra_compensate_bin(this_targ_migra_comp_max_page, :); zeros(1,num_symbol)];
    % 记录所有目标的补偿量,先存第一个目标的距离徙动和多普勒徙动
    all_target_RM_VM_comp_bin = this_targ_RM_VM_comp_bin;
    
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
    Newton_esti_parameters = nan(3, Max_num_target);
    set_index_delay_set_fracEst = zeros(Max_num_target, 2 * N_delay_peak + 1);
    set_index_Doppler_set_fracEst = zeros(Max_num_target, 2 * N_Doppler_peak + 1);
    % 保存精估计结果
    Refine_Newton_esti_parameters = nan(size(Newton_esti_parameters));
    
    % 功率面的残差
    ML_value_residual = ML_value_refine_set_aver;
    % 所有功率面的残差
    MF_profile_matrix_residual = ML_value_refine_set_aver_matrix;
    
    % 用于记录检测的是第几个目标
    Num_detected_target = 0;                        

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

    % 时延和多普勒各自的更新量都须小于等于 1e-4 个粗搜索格。
    newton_step_tol_bins = 1e-4;
    % 代价变化量以该目标上一轮的平方残差为基准，阈值为无量纲比例。
    newton_rel_cost_tol = 1e-6;

    % 先对模糊函数做FFT
    AFDM_AF_F = fft(AmbigFunc_pulsedAFDM, [], 1);

    % 根据估计出的时延和多普勒计算时延徙动
    if cfg.flag_delayMigration == 3
        gamma = 0;
    end

    %% 2. OMP 检测、Newton 精估计和循环 SIC
    while Num_detected_target < Max_num_target
        % 将要估计第几个目标
        Num_detected_target = Num_detected_target + 1;
        %% 2.1 在当前残差面中检测最大峰值
        [value_max_coarse, max_idx] = max(ML_value_residual(:));
        [I_row_max_coarse, I_col_max_coarse] = ind2sub(size(ML_value_residual), max_idx);

        % 为了低SNR仿真
        % if value_max_refine <= Th_noTarget
        %     break;
        % end

        %% 2.2 构造峰值附近的局部 refine 窗口
        % 当峰值靠近边界时，只平移局部窗口中心；粗估计仍使用原峰值索引，防止索引越界
        I_row_window_center = min(max(I_row_max_coarse, N_delay_peak + 1), Len_x - N_delay_peak);
        I_col_window_center = min(max(I_col_max_coarse, N_Doppler_peak + 1), Len_y - N_Doppler_peak);
        % 建立索引
        index_delay_set_fracEst = I_row_window_center - N_delay_peak:I_row_window_center + N_delay_peak;
        index_Doppler_set_fracEst = I_col_window_center - N_Doppler_peak:I_col_window_center + N_Doppler_peak;

        nor_delay_est = Nor_delay_refineSearch_set(I_row_max_coarse);
        nor_Doppler_est = Nor_Doppler_refineSearch_set(I_col_max_coarse);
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

        P_prev = value_max_coarse;
        max_newton_iter = max(1, Num_iter_single - 1);
        % 每个目标都重新记录代价。第一轮没有上一轮代价，从第二轮开始判停。
        cost_prev = Inf;
        % 用观测窗口的平方范数确定浮点容差，允许舍入造成的微小代价回升。
        cost_roundoff = 10 * eps(norm(D_func, 'fro')^2);
        
        % fprintf('\n第%d个目标粗估计结果:\n', Num_detected_target);
        % fprintf('粗估计时延= %.4f \n', tau_prev);
        % fprintf('粗估计多普勒= %.4f \n', doppler_prev);
        % fprintf('粗估计幅度= %.4f \n', P_prev);

        for iter = 1:max_newton_iter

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
            
            % 更新时延和多普勒估计值
            tau_new = tau_prev - del_delayDoppler(1);
            doppler_new = doppler_prev - del_delayDoppler(2);

            % 利用最新估计的时延和多普勒计算理论徙动量
            tau_migration = tau_new + (0:num_symbol-1).' .* gamma * doppler_new;
            % 根据上述理论徙动量计算上采样后的时延和多普勒
            delay_migration_remaind_idx = tau_migration * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
            doppler_migration_upSam = doppler_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
            % 根据上上述内容构造理论模糊函数，后续幅值单独估计，所以这里直接设置为1
            theoretical_echo_unit = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6(AmbigFunc_pulsedAFDM, ...
                1, delay_migration_remaind_idx, doppler_migration_upSam, echo_rows, echo_cols, this_targ_RM_VM_comp_bin, para, cfg);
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

            % 固定本轮时延和多普勒，用最小二乘拟合观测功率面的缩放系数。
            P_fit = sum(D_func .* theoretical_echo_local, "all") ./ norm(theoretical_echo_local, 'fro')^2;
            % 除以符号功率权重均值，得到按现有接口输出的目标功率估计。
            P_new = P_fit / cfg.weight_symbol_mean;
            % 拟合代价使用观测尺度下的 P_fit，计算整个局部窗口的平方残差。
            cost = norm(D_func - P_new * theoretical_echo_local, 'fro')^2;

            % 两轴实际更新量分别除以各自的粗网格步长，取较大的格数用于判停。
            step_bins = max(abs([tau_new - tau_prev; doppler_new - doppler_prev]) ./ newton_step_guard_threshold);
            tau_prev = tau_new;
            doppler_prev = doppler_new;
            P_prev = P_new;

            % if mod(iter, 1) == 0
            %     fprintf('\n第%d个目标:', Num_detected_target);
            %     fprintf('\n第%d轮迭代:\n', iter);
            %     fprintf('真实归一化时延= %.5f \n', cfg.delay_vec(Num_detected_target));
            %     fprintf('估计归一化时延= %.5f \n', tau_prev);
            %     fprintf('归一化时延估计误差 = %.5f \n', cfg.delay_vec(Num_detected_target) - tau_prev);
            % 
            %     fprintf('真实归一化多普勒= %.5f \n', cfg.doppler_vec(Num_detected_target));
            %     fprintf('估计归一化多普勒= %.5f \n', doppler_prev);
            %     fprintf('归一化多普勒估计误差 = %.5f \n', cfg.doppler_vec(Num_detected_target) - doppler_prev);
            % 
            %     fprintf('估计幅度= %.5f \n', sqrt(P_prev));
            %     fprintf('真实幅度= %.5f \n', cfg.chan_coef(Num_detected_target));
            %     fprintf('幅度估计误差= %.5f \n', cfg.chan_coef(Num_detected_target)-sqrt(P_prev));
            % 
            %     fprintf('\n时延和多普勒最大更新量（粗格） = %.6g \n', step_bins);
            %     fprintf('损失值 = %.6f \n', cost);
            % end

            % 代价变化为正表示下降，为负表示回升。
            cost_change = cost_prev - cost;
            % 上一轮代价须有效。回升只允许浮点容差，变化幅度须低于相对阈值或浮点容差。
            cost_is_stable = isfinite(cost_prev) && cost_change >= -cost_roundoff && ...
                abs(cost_change) <= max(newton_rel_cost_tol * cost_prev, cost_roundoff);
            % 步长和代价同时稳定则提前退出，否则由原有的迭代上限兜底。
            if step_bins <= newton_step_tol_bins && cost_is_stable
                break;
            end
            % 保存本轮代价，供下一轮比较。
            cost_prev = cost;
        end

        target_para_esti = [tau_prev; doppler_prev; P_prev];
        % 按照随机产生的内容保留规定位数的小数
        target_para_esti = round(target_para_esti, cfg.decimals);
        % 保存新目标参数及其窗口索引，供后续循环 精估计 重复使用。
        Newton_esti_parameters(:, Num_detected_target) = target_para_esti;
        % set_index_delay_set_fracEst(Num_detected_target, :) = index_delay_set_fracEst;
        % set_index_Doppler_set_fracEst(Num_detected_target, :) = index_Doppler_set_fracEst;

        fprintf('\n第%d个目标:', Num_detected_target);
        fprintf('真实归一化时延= %.5f \n', cfg.delay_vec(Num_detected_target));
        fprintf('估计归一化时延= %.5f \n', tau_prev);
        fprintf('归一化时延估计误差 = %.5f \n', cfg.delay_vec(Num_detected_target) - tau_prev);

        fprintf('真实归一化多普勒= %.5f \n', cfg.doppler_vec(Num_detected_target));
        fprintf('估计归一化多普勒= %.5f \n', doppler_prev);
        fprintf('归一化多普勒估计误差 = %.5f \n', cfg.doppler_vec(Num_detected_target) - doppler_prev);
        
        fprintf('真实幅度= %.5f \n', cfg.chan_coef(Num_detected_target));
        fprintf('估计幅度= %.5f \n', sqrt(P_prev));
        fprintf('幅度估计误差= %.5f \n', cfg.chan_coef(Num_detected_target)-sqrt(P_prev));

        %% 2.4 用粗估计的所有多普勒补偿的功率面减去已估计出的强目标相应，然后再在所有功率面中找最大值的以获取弱目标
        %%%%%%%%%%%%%%%%%%%%% 测试徙动条件下消除强目标的可行性 %%%%%%%%%%%%%%%%%%%%%
        % 估计出强目标参数后，用匹配滤波结果减去强目标的响应，以找出弱目标。这里去掉强目标的时候要成估计出来的幅度值
        % minus_strong_target_MF_profile = ML_value_residual - P_prev * theoretical_echo_unit;
        % minus_strong_target_MF_profile(minus_strong_target_MF_profile < 0) = 0.001;
        % figure;
        % [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
        % mesh(X, Y, 10*log10(minus_strong_target_MF_profile));
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % title('接收回波减去强目标响应-剩弱目标的响应');
        %%%%%%%%%%%%%%%%%%%%% 测试徙动条件下消除强目标的可行性 %%%%%%%%%%%%%%%%%%%%%
        tau_migration_remaind_idx = tau_prev + (0:num_symbol-1).' .* gamma * doppler_prev;
        delay_esti_upSam = tau_migration_remaind_idx * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
        Doppler_esti_upSam = doppler_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
        % 先建一个徙动移位矩阵，预留速度徙动的位置
        compensation_shift = zeros(2, num_symbol);
        % 真实搜索的多普勒数量
        real_search_doppler = size(all_migra_compensate_bin,1);
        % 每个搜索的多普勒导致的移位都要记录下来
        theoretical_recon_echo_matrix = zeros([size(theoretical_echo_unit),real_search_doppler]);
        % 逐个生成在该多普勒下强目标移位后的具体响应
        for real_dopp_idx = 1:real_search_doppler
            compensation_shift(1,:) = all_migra_compensate_bin(real_dopp_idx,:);
            theoretical_recon_echo_matrix(:,:,real_dopp_idx) = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6( ...
                AmbigFunc_pulsedAFDM, 1, delay_esti_upSam, Doppler_esti_upSam, ...
                echo_rows, echo_cols, compensation_shift, para, cfg);
        end
       
        % 用粗估计得到的功率面组成的三维矩阵减掉理论构造出的强目标的响应，理论上在所有功率面都会只剩下弱目标的响应
        MF_profile_matrix_residual = MF_profile_matrix_residual - P_prev * theoretical_recon_echo_matrix;

        [~, max_idx_week_target] = max(MF_profile_matrix_residual(:));
        [~, ~, max_page_week_target] = ind2sub(size(MF_profile_matrix_residual), max_idx_week_target);
        MF_profile_week_target = MF_profile_matrix_residual(:, :, max_page_week_target);
        % 保留所有目标最大页所在
        % all_targ_migra_comp_max_page = [all_targ_migra_comp_max_page,max_page_week_target];
        % MF_profile_week_target(MF_profile_week_target < 0) = 0.001;

        % figure;
        % [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
        % MF_profile_week_target(MF_profile_week_target < 0) = 0.001;
        % % MF_profile_week_target = abs(MF_profile_week_target);
        % % mesh(X, Y, 10 * log10(MF_profile_week_target / max(max(MF_profile_week_target))));
        % mesh(X, Y, 10 * log10(MF_profile_week_target));
        % % mesh(X, Y, MF_profile_week_target);
        % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
        % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
        % zlabel('Normalized average squared MF');
        % set(gca, 'FontSize', 10);
        % title('去掉强目标后残差');
        % 去掉强目标后剩下的功率峰值最高的弱目标响应
        ML_value_residual = MF_profile_week_target;
        % 峰值最高的弱目标响应对应的粗估计多普勒位移量
        this_targ_RM_VM_comp_bin = [all_migra_compensate_bin(max_page_week_target, :); zeros(1,num_symbol)];
        % 保留所有目标补偿的徙动
        % all_target_RM_VM_comp_bin = cat(3, all_target_RM_VM_comp_bin, this_targ_RM_VM_comp_bin);

    end

    %% 精炼-在所有粗估计的响应中去掉其他目标的响应后重新估计参数，单目标就不需要走这一步
    if Max_num_target > 1
    
        for refine_target_idx = 1:Num_detected_target
            % 去掉需要重新估计目标的参数，保留剩下目标的参数
            remaind_target_para = Newton_esti_parameters(:, [1:refine_target_idx-1, refine_target_idx+1:end]); 
            % 去掉需要估计的目标参数后，剩下的目标数量
            remaind_target_number = size(remaind_target_para,2);
            % 精炼步需要用
            MF_profile_matrix_residual_refine = ML_value_refine_set_aver_matrix; 
    
            % 逐个从总响应中去掉他们
            for remaind_target_idx = 1:remaind_target_number
                % 逐个取出精估计出的目标参数
                tau_prev_remaind_idx = remaind_target_para(1, remaind_target_idx);
                doppler_prev_remaind_idx = remaind_target_para(2,remaind_target_idx);
                P_prev_remaind_idx = remaind_target_para(3,remaind_target_idx);
                % 根据精估计结果构造徙动移位
                tau_migration_remaind_idx = tau_prev_remaind_idx + (0:num_symbol-1).' .* gamma * doppler_prev_remaind_idx;
                delay_migration_remaind_idx = tau_migration_remaind_idx * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                doppler_esti_remaind_idx = doppler_prev_remaind_idx * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
                % 先建一个徙动移位矩阵，预留速度徙动的位置
                compensation_shift_refine = zeros(2, num_symbol);
                % 真实搜索的多普勒数量
                real_search_doppler = size(all_migra_compensate_bin, 1);
                % 每个搜索的多普勒导致的移位都要记录下来
                theoretical_recon_echo_matrix_refine = zeros([size(theoretical_echo_unit),real_search_doppler]);
                % 逐个生成在该多普勒下强目标移位后的具体响应
                for real_dopp_idx = 1:real_search_doppler
                    compensation_shift_refine(1,:) = all_migra_compensate_bin(real_dopp_idx,:);
                    theoretical_recon_echo_matrix_refine(:,:,real_dopp_idx) = ...
                        f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6( ...
                        AmbigFunc_pulsedAFDM, 1, delay_migration_remaind_idx, doppler_esti_remaind_idx, ...
                        echo_rows, echo_cols, compensation_shift_refine, para, cfg);
                end
                % 用粗估计得到的功率面组成的三维矩阵减掉理论构造出的目标的响应，理论上在所有功率面都会只剩下需要重新估计目标的响应
                MF_profile_matrix_residual_refine = MF_profile_matrix_residual_refine - ...
                    P_prev_remaind_idx * theoretical_recon_echo_matrix_refine;
    
            end
            [~, max_idx_refine_target] = max(MF_profile_matrix_residual_refine(:));
            [~, ~, max_page_refine_target] = ind2sub(size(MF_profile_matrix_residual_refine), max_idx_refine_target);
            MF_profile_refine_target = MF_profile_matrix_residual_refine(:, :, max_page_refine_target);
    
            % figure;
            % [X, Y] = meshgrid(Nor_Doppler_refineSearch_set, Nor_delay_refineSearch_set);
            % MF_profile_refine_target(MF_profile_refine_target < 0) = 0.001;
            % % mesh(X, Y, 10 * log10(abs(MF_profile_matrix_residual_refine(:,:,2))));
            % mesh(X, Y, 10 * log10(MF_profile_refine_target));
            % ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
            % xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
            % zlabel('Normalized average squared MF');
            % set(gca, 'FontSize', 10);
            % title('去掉强目标后残差');
    
            [~, max_refine_idx] = max(MF_profile_refine_target(:));
            [I_row_max_refine, I_col_max_refine] = ind2sub(size(ML_value_residual), max_refine_idx);
    
            %% 2.2 构造峰值附近的局部 refine 窗口
            % 当峰值靠近边界时，只平移局部窗口中心；粗估计仍使用原峰值索引，防止索引越界
            I_row_window_center_refine = min(max(I_row_max_refine, N_delay_peak + 1), Len_x - N_delay_peak);
            I_col_window_center_refine = min(max(I_col_max_refine, N_Doppler_peak + 1), Len_y - N_Doppler_peak);
            % 建立索引
            index_delay_set_fracEst_refine = I_row_window_center_refine - N_delay_peak:I_row_window_center_refine + N_delay_peak;
            index_Doppler_set_fracEst_refine = I_col_window_center_refine - N_Doppler_peak:I_col_window_center_refine + N_Doppler_peak;
            
            % 精炼目标的初始参数
            tau_prev_refine = Newton_esti_parameters(1, refine_target_idx);
            doppler_prev_refine = Newton_esti_parameters(2,refine_target_idx);
            P_prev_refine = Newton_esti_parameters(3,refine_target_idx);
            % 精炼目标功率面
            D_func = MF_profile_refine_target(index_delay_set_fracEst_refine, index_Doppler_set_fracEst_refine);
            % 精炼目标对应的促补偿徙动位移量
            refine_targ_RM_VM_comp_bin = [all_migra_compensate_bin(max_page_refine_target, :); zeros(1,num_symbol)];
            % 每个精炼目标都重新记录代价。第一轮没有上一轮代价，从第二轮开始判停。
            cost_refine_prev = Inf;
            % 用观测窗口的平方范数确定浮点容差，允许舍入造成的微小代价回升。
            cost_roundoff = 10 * eps(norm(D_func, 'fro')^2);
    
            % 精炼牛顿迭代
            for iter = 1:max_newton_iter
                [Ja_matrix_refine, He_matrix_refine] = f_grad2DAmbigFunc_dealyDoppler_noParfor_newton_v9( ...
                    tau_prev_refine, doppler_prev_refine, AFDM_AF_F, index_delay_set_fracEst_refine, index_Doppler_set_fracEst_refine, ...
                    Delta_tau, Delta_v, L_delay, L_Doppler, L_delay_noDelayDop, L_Doppler_noDelayDop, ...
                    P_prev_refine, D_func, refine_targ_RM_VM_comp_bin, para, cfg);
    
                % 使用线性方程求解代替显式矩阵求逆，提高数值稳定性。
                %%%%%%%%%%%%%%%%%%%% 优化方法一：全步长牛顿法 %%%%%%%%%%%%%%%%%%%%%%
                del_delayDoppler_raw_refine = He_matrix_refine \ Ja_matrix_refine;
    
                %%%%%%%%%%%%%%%%%%%% 优化方法二：牛顿法-硬约束步长 %%%%%%%%%%%%%%%%%%%%%%
                % 使用一个函数来判断，如果补偿超过一个时延或者多普勒网格，直接缩放搜索步长，避免发散。
                del_delayDoppler_refine = f_guardNewtonDelayDopplerStep(del_delayDoppler_raw_refine, ...
                    newton_step_guard_threshold, max_guarded_newton_step);
                
                % 更新时延和多普勒估计值
                tau_refine_new = tau_prev_refine - del_delayDoppler_refine(1);
                doppler_refine_new = doppler_prev_refine - del_delayDoppler_refine(2);
    
                % 利用最新估计的时延和多普勒计算理论徙动量
                tau_migration_refine = tau_refine_new + (0:num_symbol-1).' .* gamma * doppler_refine_new;
                % 根据上述理论徙动量计算上采样后的时延和多普勒
                delay_migration_remaind_idx = tau_migration_refine * L_delay_aver * (L_delay_noDelayDop / L_delay_aver);
                doppler_migration_remaind_idx = doppler_refine_new * L_Doppler_aver * (L_Doppler_noDelayDop / L_Doppler_aver);
                % 根据上述内容构造理论模糊函数，后续幅值单独估计，所以这里直接设置为1
                theoretical_echo_unit_refine = f_grad2DAmbigFunc_fracDelayFracDoppler_value_noParfor_v6(AmbigFunc_pulsedAFDM, ...
                    1, delay_migration_remaind_idx, doppler_migration_remaind_idx, echo_rows, echo_cols, refine_targ_RM_VM_comp_bin, para, cfg);
                theoretical_echo_local_refine = theoretical_echo_unit_refine(index_delay_set_fracEst_refine, index_Doppler_set_fracEst_refine);
    
                % 固定本轮时延和多普勒，用最小二乘拟合观测功率面的缩放系数。
                P_fit_refine = sum(D_func .* theoretical_echo_local_refine, "all") ./ norm(theoretical_echo_local_refine, 'fro')^2;
                % 除以符号功率权重均值，得到按现有接口输出的目标功率估计。
                P_refine_new = P_fit_refine / cfg.weight_symbol_mean;
                % 拟合代价使用观测尺度下的 P_fit，计算整个局部窗口的平方残差。
                cost_refine = norm(D_func - P_refine_new * theoretical_echo_local_refine, 'fro')^2;
    
                % 两轴实际更新量分别除以各自的粗网格步长，取较大的格数用于判停。
                step_bins_refine = max(abs([tau_refine_new - tau_prev_refine; doppler_refine_new - doppler_prev_refine])...
                    ./ newton_step_guard_threshold);
                tau_prev_refine = tau_refine_new;
                doppler_prev_refine = doppler_refine_new;
                P_prev_refine = P_refine_new;
    
                % 代价变化为正表示下降，为负表示回升。
                cost_refine_change = cost_refine_prev - cost_refine;
                % 上一轮代价须有效。回升只允许浮点容差，变化幅度须低于相对阈值或浮点容差。
                cost_is_stable = isfinite(cost_refine_prev) && cost_refine_change >= -cost_roundoff && ...
                    abs(cost_refine_change) <= max(newton_rel_cost_tol * cost_refine_prev, cost_roundoff);
                % 步长和代价同时稳定则提前退出，否则由原有的迭代上限兜底。
                if step_bins_refine <= newton_step_tol_bins && cost_is_stable
                    break;
                end
                % 保存本轮代价，供下一轮比较。
                cost_refine_prev = cost_refine;
            end
            target_para_refine = [tau_prev_refine; doppler_prev_refine; P_prev_refine];
            % 按照随机产生的内容保留规定位数的小数
            target_para_refine = round(target_para_refine, cfg.decimals);
            % 保存新目标参数及其窗口索引，供后续循环 精估计 重复使用。
            Refine_Newton_esti_parameters(:, refine_target_idx) = target_para_refine;
            
            fprintf('\n精炼第%d个目标:\n', refine_target_idx);
            fprintf('真实归一化时延= %.5f \n', cfg.delay_vec(refine_target_idx));
            fprintf('精炼归一化时延= %.5f \n', tau_prev_refine);
            fprintf('归一化时延估计误差 = %.5f \n', cfg.delay_vec(refine_target_idx) - tau_prev_refine);
    
            fprintf('真实归一化多普勒= %.5f \n', cfg.doppler_vec(refine_target_idx));
            fprintf('精炼归一化多普勒= %.5f \n', doppler_prev_refine);
            fprintf('归一化多普勒估计误差 = %.5f \n', cfg.doppler_vec(refine_target_idx) - doppler_prev_refine);
            
            fprintf('真实幅度= %.5f \n', cfg.chan_coef(refine_target_idx));
            fprintf('精炼幅度= %.5f \n', sqrt(P_prev_refine));
            fprintf('幅度估计误差= %.5f \n', cfg.chan_coef(refine_target_idx) - sqrt(P_prev_refine));
    
            % fprintf('\n时延和多普勒最大更新量（粗格） = %.6g \n', step_bins_refine);
            fprintf('损失值 = %.6f \n', cost_refine);
    
        end
    else
        % 如果只有一个目标就不需要精炼
        Refine_Newton_esti_parameters = Newton_esti_parameters;
    end


    %% 3. 整理输出
    if Num_detected_target == 0
        Refine_Newton_esti_parameters = [];
    else
        Refine_Newton_esti_parameters = Refine_Newton_esti_parameters(:, 1:Num_detected_target);
    end

end
