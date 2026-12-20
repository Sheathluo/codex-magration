%%%%%%%%%%%%%%%%%%%%%%%%%
% 版本信息：main_20261104_v11_Monte_MagriCom_AFDM_N128
% 函数功能：仿真主函数:1.只跑一次，不仿真多次
% 创建日期：2026年11月4日
% 创建人：LuoTao 
% 版本信息：main_20261129_v13_Miulit_target_MagriCom_AFDM_N128
% 函数功能：仿真主函数:1.只跑一次，不仿真多次 
%                   2. 支持多目标
% 创建日期：2026年11月29日
% 创建人：LuoTao 
%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
close all;

%% ===================== 0. 信号基本参数配置 =====================
para = struct();
% 物理常量
para.c = 3e8;

% 系统基本参数
para.fc = 11.7e9;
para.lambda = para.c/para.fc;
para.fs_up = 10e6;              % 上采样后采样率
% para.fs_up = 240e6;           % 上采样后采样率
para.L = 2;                     % 过采样倍数
para.L_delay = para.L;          % 理论模糊函数的时延维过采样倍数
para.L_doppler = para.L;        % 理论模糊函数/接收搜索的多普勒维过采样倍数
para.fs = para.fs_up / para.L;  % 采样率
para.Ts = 1/para.fs_up;         % 采样间隔
para.B = para.fs;               % 带宽
para.sinc_filter_len = 300;     % 插值滤波器阶数

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
para.Nsym = 500;                % 符号数/帧数
add_noise_flag = false;          % 是否加噪 true  false
para.SNR = -10;
% 随机种子
% rng('shuffle');
% rng(32);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% 脉冲成形参数
para.beta = 0.35;             % RRC/RC 滚降因子
% para.beta = 0.25;               % RRC/RC 滚降因子
para.N_preSuffix = 20;          % 每个 AFDM 符号前后额外保护点长度
para.N_tapFiler = 20;           % 成形滤波器半边抽头参数

% AFDM 基本参数
para.Nc = 128;                 % 子载波数
% para.Nc = 1024;                  % 子载波数
para.c1 = 8 / (2 * para.Nc);    % c1
% para.c1 = 11 / (2 * para.Nc);    % c1
para.c2 = 0;                    % c2
para.Mod = 16;                  % 16-QAM
para.mu_4 = 1.32;               % 16QAM四阶矩
para.N = para.Nc;
para.M = para.Nc;
para.delta_f = para.B / para.Nc;    % 子载波间隔
para.T = 1 / para.delta_f;          % 有效符号持续时间
para.Ncp = 20;                      % 循环前缀点数(上采样前)
para.Tcp = para.Ncp / para.B;       % CP持续时间
para.T_AFDM = para.T + para.Tcp;    % AFDM符号持续时间
para.T_symbol = (para.Nc + para.Ncp + 2 * para.N_preSuffix) * para.L / para.fs_up; % 相邻有效符号起点的实际时间间隔

% 加前后保护间隔的脉冲成形后的AFDM符号长度(采样点)
para.samples_per_symbol = para.Nc + para.Ncp + 2 * para.N_preSuffix;
% 发送信号总长度
para.len_signal = para.samples_per_symbol * para.L * para.Nsym + para.N_preSuffix * para.L;

% fprintf('\n=============== 信号基本参数 ==============\n');
% fprintf('信号带宽 B          = %.1f MHz\n', para.B/1e6);
% fprintf('采样率  fs         = %.1f Msps\n', para.fs/1e6);
% fprintf('符号数  Nsym       = %d \n', para.Nsym);
% fprintf('感知累积时间  T         = %.4f s\n', para.T_symbol*para.Nsym);
% fprintf('完整AFDM符号长(采样点)   = %d \n', para.samples_per_symbol);
% fprintf('完整信号长度(采样点)      = %d \n', para.len_signal);
% fprintf('\n============================================\n');

%% ===================== 1. 感知基本参数配置 ====================
cfg = struct();

% 接收截取与搜索
cfg.index_start = 0;            % 接收信号起始截取点
% cfg.rx_L_delay = 1;           % 接收端时延搜索步进为 1/rx_L_delay

% 感知信道目标信道参数
cfg.Max_num_target_est = 1;         % 接收端 OMP 最多检测目标数，不一定等于真实目标数
cfg.num_target = 1;                 % 目标数
cfg.max_nor_doppler_abs = 15;       % 接收端粗搜索最大归一化多普勒, 实际产生的多普勒是cfg.max_norDoppler-5，累积到雷达图边缘
cfg.max_nor_delay_no_upsample = para.Ncp - 1;
cfg.max_nor_delay = cfg.max_nor_delay_no_upsample * para.L - 1;  % 接收端粗搜索最大归一化时延（过采样后）
cfg.min_nor_delay = 0;                      % 接收端粗搜索最小归一化时延

cfg.min_nor_doppler = -cfg.max_nor_doppler_abs * para.L / 2;
cfg.max_nor_doppler = cfg.max_nor_doppler_abs * para.L / 2 - 1 / para.L_doppler;

cfg.decimals = 4;               % 时延和多普勒保留小数位数
cfg.guard_interval = 2;         % 时延和多普勒的保护间隔
% 归一化时延随机范围
cfg.random_delay_range = [cfg.guard_interval, para.Ncp-cfg.guard_interval];
% 归一化多普勒随机范围
cfg.random_doppler_range = [-cfg.max_nor_doppler+cfg.guard_interval,  cfg.max_nor_doppler-cfg.guard_interval];
cfg.delay_min_gap = 2;             % 多目标时，不同目标归一化时延的最小间隔
cfg.doppler_min_gap = 2;           % 多目标时，不同目标归一化多普勒的最小间隔

cfg.flag_delayMigration = 1;                    % 1: 符号级距离徙动；2: 采样点级距离徙动；3：不徙动
fprintf('\n================ 徙动模式 ===================\n');
fprintf('距离徙动模式 flag_delayMigration       = %s', f_delayMigrationStr(cfg.flag_delayMigration));
fprintf('\n============================================\n');

% 波形理论性能：慢时间采用含 CP 和前后保护区的实际符号间隔 T_symbol。
cfg.delta_tau = para.T / para.Nc;                                % 时延分辨率 1/B，单位 s；不是上采样后的采样间隔
cfg.delta_fd = 1 / (para.T_symbol * para.Nsym);                  % 多普勒分辨率 1/CPI，单位 Hz；CPI 为相干处理时长
cfg.delta_tau_nor = cfg.delta_tau * para.fs_up;                % 归一化时延分辨率，采用 tau*fs_up 坐标；当前 B=fs 时等于 L
cfg.delta_fd_nor = cfg.delta_fd / para.delta_f;                % 归一化多普勒分辨率，采用 nu=fd/delta_f 坐标；不是搜索网格步长
cfg.delta_range_com = cfg.delta_tau * para.c;                   % 单程传播距离分辨率 c/B，单位 m
cfg.delta_velocity_com = cfg.delta_fd / para.fc * para.c;       % 单程多普勒对应的径向速度分辨率，单位 m/s
cfg.delta_range_rad = cfg.delta_tau * para.c / 2;               % 单站雷达双程测距分辨率 c/(2B)，单位 m
cfg.delta_velocity_rad = cfg.delta_fd / para.fc * para.c / 2;   % 单站雷达双程多普勒对应的径向速度分辨率，单位 m/s
cfg.Max_unamb_range = para.c * para.T / 2;                       % 由子载波间隔决定的单站距离模糊周期 c/(2*delta_f)，单位 m
cfg.Max_ISI_free_range = para.c * para.Tcp / 2;                  % CP 时长能覆盖的最大双程距离，单位 m；假定同步且无其他时延余量占用
cfg.Max_unamb_velocity = para.c / (2 * para.fc * para.T_symbol); % 慢时间采样对应的速度模糊周期，单位 m/s；正负对称区间为 ±该值/2
cfg.Max_ICI_free_velocity = para.B * para.c / (20 * para.Nc * para.fc); % 按 |fd|<=0.1*delta_f 估算的单站低 ICI 速度幅值，单位 m/s；
% 不是严格无 ICI 界限

% fprintf('\n========== 雷达波形感知性能参数 ==========\n');
% fprintf('归一化时延分辨率 delta_tau_nor         = %.6g (tau*fs_up)\n', cfg.delta_tau_nor);
% fprintf('归一化多普勒分辨率 delta_fd_nor        = %.6g (fd/delta_f)\n', cfg.delta_fd_nor);
% fprintf('雷达距离分辨率 delta_range_rad          = %.4f m\n', cfg.delta_range_rad);
% fprintf('雷达速度分辨率 delta_velocity_rad      = %.4f m/s\n', cfg.delta_velocity_rad);
% fprintf('最大不模糊距离 Max_unamb_range         = %.4f m\n', cfg.Max_unamb_range);
% fprintf('最大无ISI距离 Max_ISI_free_range       = %.4f m\n', cfg.Max_ISI_free_range);
% fprintf('最大不模糊速度 Max_unamb_velocity      = %.4f m/s\n', cfg.Max_unamb_velocity);
% fprintf('最大ICI-free速度 Max_ICI_free_velocity = %.4f m/s\n', cfg.Max_ICI_free_velocity);
% fprintf('通信单程距离分辨率 delta_range_com      = %.4f m\n', cfg.delta_range_com);
% fprintf('通信单程速度分辨率 delta_velocity_com  = %.4f m/s\n', cfg.delta_velocity_com);
% fprintf('==========================================\n\n');

%% ===================== 2.参数搜索算法参数设置  =====================
algorithm = struct();

algorithm.coarse_delay_search_step = 1;                           % 粗估计中时延搜索步长（过采样前的步长）
algorithm.coarse_doppler_search_step = 1 / para.L_doppler;        % 粗估计中多普勒搜索步长（过采样前的步长）
% 搜索中的时延步长为algorithm.coarse_delay_search_step，由于过采样对应的网格为algorithm.coarse_delay_search_step_grid
% 为了对应归一化1的时延和多普勒需要的步数
algorithm.coarse_delay_search_step_grid = 1/algorithm.coarse_delay_search_step;
algorithm.coarse_doppler_search_step_grid = 1/algorithm.coarse_doppler_search_step;

% 粗估计中归一化时延和多普勒的搜索范围
algorithm.nor_delay_search_set = cfg.min_nor_delay:algorithm.coarse_delay_search_step:cfg.max_nor_delay;
algorithm.nor_doppler_search_set = cfg.min_nor_doppler:algorithm.coarse_doppler_search_step:cfg.max_nor_doppler;

algorithm.N_delay_peak = 4;             %
algorithm.N_doppler_peak = 4;           %
algorithm.Num_iter_single = 10;          % 单目标最大迭代次数
algorithm.Num_iter_cyclic = 1;          % 多目标最大迭代次数
algorithm.Pfa_target = 1e-3;

%% ===================== 3. 预计算 =====================
% 生成发射端脉冲成形滤波器系数
% 成形滤波器的产生有问题，后续理论模糊函数的产生这里都需要改，未做能量归一化
[g_ps, P_rrc] = f_pulse_shaping_filter(para);

% 模糊函数存储位置及名称
% cachePath = './AmbiguFunc/AmbigFunc_pulsedAFDM_th_fracDelayFracDop_N128_2Nc1_8_L2_Ldelay2_Ldoppler2_v6_20251022.mat';
cachePath = './AmbiguFunc/AmbigFunc_pulsedAFDM_N128_2Nc1_8_L2_Ldelay2_Ldoppler2_v1_20261118.mat';
% cachePath = './AmbiguFunc/AmbigFunc_pulsedAFDM_N1024_2Nc1_11_L2_Ldelay2_Ldoppler2_v1_20261118.mat';

ambigData = load(cachePath, 'AmbigFunc_pulsedAFDM_noDelayDop');
AmbigFunc_pulsedAFDM_noDelayDop = ambigData.AmbigFunc_pulsedAFDM_noDelayDop;
AmbigFunc_flip = AmbigFunc_pulsedAFDM_noDelayDop([1, end:-1:2], [1, end:-1:2]);
AmbigFunc_pulsedAFDM_noDelayDop = AmbigFunc_pulsedAFDM_noDelayDop / para.N^2;
AmbigFunc_flip = AmbigFunc_flip / para.N^2;

%% ===================== 4. 感知参数生成 =====================
% 随机生成增益，时延和多普勒
cfg.chan_coef_no_sort = f_generate_random_num_with_gap([0.1,1], cfg.num_target, cfg.decimals, 0.1);
cfg.delay_vec_no_sort = f_generate_random_num_with_gap(cfg.random_delay_range, cfg.num_target, ...
    cfg.decimals, cfg.delay_min_gap);
cfg.doppler_vec_no_sort = f_generate_random_num_with_gap(cfg.random_doppler_range, cfg.num_target, ...
    cfg.decimals, cfg.doppler_min_gap);
% cfg.chan_coef_no_sort = [0.9, 0.25, 0.3];
% cfg.delay_vec_no_sort = [5.0934, 6.5724, 3.9134];
% cfg.doppler_vec_no_sort = [2.8913, 3.8173, 2.032];

[cfg.chan_coef, cfg.delay_vec, cfg.doppler_vec] = sort_by_chan_coef(...
    cfg.chan_coef_no_sort, cfg.delay_vec_no_sort, cfg.doppler_vec_no_sort);
% cfg.delay_vec
% cfg.doppler_vec

%% ===================== 5. 发送信号生成 =====================
% 生成该时延和多普勒条件下的目标运动轨迹
[chan_coef, doppler_i_cal, delay_i_cal, tau_vector, true_range, true_velocity_rad, delay_max] = ...
    f_sensing_delay_doppler_trajectory_v5(cfg, para, cfg.delay_vec, cfg.doppler_vec, cfg.chan_coef);

[Tx_signal, Tx_signal_PS_AFDM_eff, ~, ~, ~] = f_AFDM_TxSignal_v2(para, g_ps, P_rrc);

% 发射端匹配滤波参考矩阵：
% 每列对应一个符号，每列包含 N*L 个采样点
E_symbol = sum(abs(Tx_signal_PS_AFDM_eff).^2, 1) / (para.N * para.L);
% 各符号参考波形的平均模平方，结果为 1 × Nsym
% 在归一化仿真中，将其作为平均功率指标
weight_symbol = E_symbol.^2;
% cfg.weight_symbol_mean = mean(weight_symbol);
cfg.weight_symbol_mean = 1;
% 波形完全匹配、时延和多普勒正确对齐时，按匹配滤波幅度除以 N*L 的归一化约定，
% 相关峰模平方与"回波增益模平方 × E_symbol.^2"成正比
weight_symbol = weight_symbol / mean(weight_symbol);
cfg.symbol_power_weight = weight_symbol;
% cfg.symbol_power_weight = ones(size(weight_symbol));
%% ===================== 6. 过信道 =====================
[Rx_echo_signal, ~, power_signal, power_noise] = f_time_vary_channel_v5(...
    Tx_signal(:), para.Nc, para.L, cfg.num_target, chan_coef, tau_vector, ...
    doppler_i_cal, delay_max, para.sinc_filter_len, para.SNR, add_noise_flag);

% 根据噪声设置门限
P_noise_MF = power_noise ./ para.N;
Th_noTarget = 1 / para.Nsym * gaminv(1 - algorithm.Pfa_target, para.Nsym, P_noise_MF);

%% ===================== 7. 感知信号接收 =====================
Rx_PS_remove_GPS = f_AFDM_Rx_preprocess_v1(Rx_echo_signal, cfg, para);

%%%%%%%%%%%%%%%%%%%%%%%%% 收发信号时域实部 %%%%%%%%%%%%%%%%%%%%%%%%
% figure('Name', ['收发信号实部对比']);
% stem(real(Tx_signal(1:2000)), '-bo');
% hold on;
% stem(real(Rx_echo_signal(1:2000)), '--r');
% legend('Tx','Rx');
% title('收发信号实部对比');
%%%%%%%%%%%%%%%%%%%%%%%%% 收发信号时域实部 %%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%% 收发信号频谱 %%%%%%%%%%%%%%%%%%%%%%%%
% length_rx = length(Rx_echo_signal);
% f_tx = (-para.len_signal/2:(para.len_signal/2-1))*(para.fs/para.len_signal);
% f_rx = (-length_rx/2:(length_rx/2-1))*(para.fs/length_rx);
% 
% Freq_tx_signal = abs(fftshift(fft(Tx_signal)));
% Freq_rx_signal = abs(fftshift(fft(Rx_echo_signal)));
% 
% figure('Name', ['收发信号频谱对比']);
% plot(f_rx, 20*log10(Freq_rx_signal/max(Freq_rx_signal)), '-bo');  hold on;
% plot(f_tx, 20*log10(Freq_tx_signal/max(Freq_tx_signal)), '-ro');
% ylim([-150,5]);
% legend('Rx','Tx');
% title('收发信号频谱对比');
%%%%%%%%%%%%%%%%%%%%%%%%% 收发信号频谱 %%%%%%%%%%%%%%%%%%%%%%%%

%% ===================== 8. 徙动补偿与参数估计算法 =====================

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 1.RFT算法-start %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% RFT 频域基线：包络徙动补偿后做慢时间 FFT，读取候选速度对应的频点。
% delay_search_grid = cfg.min_nor_delay:algorithm.coarse_delay_search_step:cfg.max_nor_delay;
% doppler_search_grid = cfg.min_nor_doppler:algorithm.coarse_doppler_search_step:cfg.max_nor_doppler;

% 理论分辨率不等于估计网格步长；每个距离分辨单元取至少 10 个点。
% rft_delay_step = min(algorithm.coarse_delay_search_step_grid, cfg.delta_tau_nor / 10);
% delay_search_grid = cfg.min_nor_delay:rft_delay_step:cfg.max_nor_delay;
% doppler_search_grid = cfg.min_nor_doppler:cfg.delta_fd:cfg.max_nor_doppler;

% [delay_search_grid, doppler_search_grid] = f_RFT_searchRange_v1(para.SNR, cfg.delay_vec, ...
%     cfg.doppler_vec, para.Nsym, cfg.min_nor_delay, cfg.max_nor_delay, cfg.min_nor_doppler, ...
%     cfg.max_nor_doppler, algorithm.coarse_delay_search_step, algorithm.coarse_doppler_search_step);

% v10 两阶段非相干搜索。粗搜沿用 AFNE 网格，局部网格仅用于 RFT。
delay_search_grid = algorithm.nor_delay_search_set;
doppler_search_grid = algorithm.nor_doppler_search_set;
rft_local_delay_half_width = algorithm.coarse_delay_search_step;      % 局部时延半宽，tau*fs_up。
rft_local_doppler_half_width = algorithm.coarse_doppler_search_step;  % 局部多普勒半宽，fd/delta_f。
rft_local_delay_step = 0.005;                 % 局部时延最大步长，tau*fs_up。
% rft_local_doppler_step = cfg.delta_fd_nor/2;  % 沿用此前的局部多普勒步长，fd/delta_f。
rft_local_doppler_step = 0.001;
% 第一阶段：在非相干粗功率面上找二维局部峰，按原功率选细搜起点。
rft_timer = tic;
[~, RFT_coarse_peaks_v10, ~, RFT_map_no, rft_missing_coarse] = f_AFDM_RFT_v10( ...
    Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, delay_search_grid, doppler_search_grid, ...
    para, cfg.Max_num_target_est);
rft_coarse_time_v10 = toc(rft_timer);

% 第二阶段：逐个细搜，在每个局部窗口保留最高的非相干局部峰。
rft_timer = tic;
RFT_no_paramenter_esti_v10 = zeros(0, 3);  % 时延、多普勒、非相干峰值功率。
rft_missing_local = 0;
for target_idx = 1:size(RFT_coarse_peaks_v10, 1)
    coarse_delay = RFT_coarse_peaks_v10(target_idx, 1);
    coarse_doppler = RFT_coarse_peaks_v10(target_idx, 2);
    delay_low = max(delay_search_grid(1), coarse_delay - rft_local_delay_half_width);
    delay_high = min(delay_search_grid(end), coarse_delay + rft_local_delay_half_width);
    doppler_low = max(doppler_search_grid(1), coarse_doppler - rft_local_doppler_half_width);
    doppler_high = min(doppler_search_grid(end), coarse_doppler + rft_local_doppler_half_width);

    % 用等间隔网格保留两端点，实际步长不超过设定值。
    local_delay_grid = linspace(delay_low, delay_high, ceil((delay_high - delay_low)/rft_local_delay_step) + 1);
    local_doppler_grid = linspace(doppler_low, doppler_high, ceil((doppler_high - doppler_low)/rft_local_doppler_step) + 1);
    [~, local_peak, ~, ~, local_missing] = f_AFDM_RFT_v10( ...
        Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, local_delay_grid, local_doppler_grid, para, 1);
    RFT_no_paramenter_esti_v10 = [RFT_no_paramenter_esti_v10; local_peak];
    rft_missing_local = rft_missing_local + local_missing(2);
end
rft_local_time_v10 = toc(rft_timer);
rft_time_v10 = rft_coarse_time_v10 + rft_local_time_v10;

figure;
[X, Y] = meshgrid(doppler_search_grid, delay_search_grid);
mesh(X, Y, 10 * log10(RFT_map_no / max(max(RFT_map_no))));
ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
zlabel('Normalized average squared MF');
set(gca, 'FontSize', 10);
title('RFT-补偿徙动后-非相干累积-粗估计函数');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 1.RFT算法-end %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 2.AFNE算法-start %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%% （1）粗搜索 %%%%%
% [ML_value_refine_set_aver_v12, ~, Migration_non_v12, migration_compensate_bin_v12] = f_AFDM_coarseRM_MF_v12( ...
%     Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, para, algorithm, cfg);

afne_coarse_timer = tic;
[ML_value_refine_set_aver_matrix, RM_compensated_max_page, all_RM_compensate_bin, ~, Migration_non] = ...
    f_AFDM_coarseRM_MF_v13(Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, para, algorithm, cfg);
afne_coarse_time = toc(afne_coarse_timer);

% max_num_peaks = 3;
% [coarse_RM_map, peaks, peak_delay_shift_bins, Migration_non_v14] = f_AFDM_coarseRM_MF_v14( ...
%     Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, para, algorithm, cfg, max_num_peaks);

% [RFT_power_map, peaks, RFT_peak_delay_shift_bins, RFT_refine_power_map, Migration_non] = f_AFDM_RFT_coarse_v16( ...
%     Rx_PS_remove_GPS, Tx_signal_PS_AFDM_eff, algorithm.nor_delay_search_set, algorithm.nor_doppler_search_set, ...
%     cfg, para, max_num_peaks);

figure;
[X, Y] = meshgrid(algorithm.nor_doppler_search_set, algorithm.nor_delay_search_set);
mesh(X, Y, 10 * log10(ML_value_refine_set_aver_matrix(:,:,RM_compensated_max_page) / ...
    max(max(ML_value_refine_set_aver_matrix(:,:,RM_compensated_max_page)))));
% mesh(X, Y, 10 * log10(RFT_refine_power_map / max(max(RFT_refine_power_map))));
ylabel('Normalized delay $\tau$', 'Interpreter', 'latex');
xlabel('Normalized Doppler $\nu$', 'Interpreter', 'latex');
zlabel('Normalized average squared MF');
set(gca, 'FontSize', 10);
title('AFNE-补偿徙动后-非相干累积-粗估计函数');

% fprintf('\nf_AFDM_coarseRM_MF_v13 粗估计\n');
cfg.RM_compensated_max_page = RM_compensated_max_page;
cfg.migration_compensate_bin = [all_RM_compensate_bin(RM_compensated_max_page, :); zeros(1,para.Nsym)];
cfg.all_RM_compensate_bin = all_RM_compensate_bin;

% 分别记录三版精估计函数的完整调用耗时，单位为秒。
afne_timer = tic;
AFNE_parameters_esti_v11 = f_paraEstibyGradDesc_newtonOMP_multiTarget_v11( ...
    ML_value_refine_set_aver_matrix, AmbigFunc_flip, algorithm.nor_delay_search_set, algorithm.nor_doppler_search_set, ...
    algorithm.coarse_delay_search_step_grid, algorithm.coarse_doppler_search_step_grid, ...
    cfg.max_nor_delay_no_upsample, cfg.max_nor_doppler_abs, algorithm.N_delay_peak, algorithm.N_doppler_peak, ...
    algorithm.Num_iter_single, algorithm.Num_iter_cyclic, ...
    Th_noTarget, cfg.Max_num_target_est, Migration_non, para, cfg);
afne_time_v11 = toc(afne_timer);

afne_timer = tic;
AFNE_parameters_esti_v12 = f_paraEstibyGradDesc_newtonOMP_multiTarget_v12( ...
    ML_value_refine_set_aver_matrix, AmbigFunc_flip, algorithm.nor_delay_search_set, algorithm.nor_doppler_search_set, ...
    algorithm.coarse_delay_search_step_grid, algorithm.coarse_doppler_search_step_grid, ...
    cfg.max_nor_delay_no_upsample, cfg.max_nor_doppler_abs, algorithm.N_delay_peak, algorithm.N_doppler_peak, ...
    algorithm.Num_iter_single, algorithm.Num_iter_cyclic, ...
    Th_noTarget, cfg.Max_num_target_est, Migration_non, para, cfg,...
    Rx_PS_remove_GPS, Tx_signal, Tx_signal_PS_AFDM_eff);
afne_time_v12 = toc(afne_timer);

afne_timer = tic;
AFNE_parameters_esti_v13 = f_paraEstibyGradDesc_newtonOMP_multiTarget_v13( ...
    ML_value_refine_set_aver_matrix, AmbigFunc_flip, algorithm.nor_delay_search_set, algorithm.nor_doppler_search_set, ...
    algorithm.coarse_delay_search_step_grid, algorithm.coarse_doppler_search_step_grid, ...
    cfg.max_nor_delay_no_upsample, cfg.max_nor_doppler_abs, algorithm.N_delay_peak, algorithm.N_doppler_peak, ...
    algorithm.Num_iter_single, algorithm.Num_iter_cyclic, ...
    Th_noTarget, cfg.Max_num_target_est, Migration_non, para, cfg);
afne_time_v13 = toc(afne_timer);

% 粗估计只运行一次，三版的总耗时分别加上同一笔粗估计耗时。
afne_total_times = afne_coarse_time + [afne_time_v11, afne_time_v12, afne_time_v13];
fprintf('\n=========== RFT 和 AFNE 函数耗时（秒） ===========\n');
fprintf('RFT v10 总计 %.4f 秒（非相干粗搜 %.4f 秒，非相干细搜 %.4f 秒）\n', ...
    rft_time_v10, rft_coarse_time_v10, rft_local_time_v10);
fprintf('RFT v10 少报 %d 个（粗搜 %d 个，细搜 %d 个）\n', ...
    rft_missing_coarse(2) + rft_missing_local, rft_missing_coarse(2), rft_missing_local);
fprintf('AFNE 共用粗估计 %.4f 秒\n', afne_coarse_time);
fprintf('AFNE v11（粗估计 + 精估计） %.4f 秒\nAFNE v12（粗估计 + 精估计） %.4f 秒\nAFNE v13（粗估计 + 精估计） %.4f 秒\n', ...
    afne_total_times);

%%%%% （2）三版精估计误差汇总 %%%%%
% 真值和估计值均按目标幅度从大到小排列，按列计算误差。
target_truth = [cfg.delay_vec(:).'; cfg.doppler_vec(:).'; abs(cfg.chan_coef(:)).'];
num_truth_targets = size(target_truth, 2);
esti_versions = {'v11', 'v12', 'v13'};
esti_by_version = {AFNE_parameters_esti_v11, AFNE_parameters_esti_v12, AFNE_parameters_esti_v13};
esti_errors = nan(3, num_truth_targets, numel(esti_versions));
num_reported_targets = zeros(1, numel(esti_versions));

for version_idx = 1:numel(esti_versions)
    estimate = esti_by_version{version_idx};
    num_reported_targets(version_idx) = min(num_truth_targets, size(estimate, 2));
    target_cols = 1:num_reported_targets(version_idx);
    if isempty(target_cols)
        continue;
    end

    estimate = estimate(:, target_cols);
    % 第三行输出是功率，开平方后与真实幅度比较。无效功率对应 NaN 幅度误差。
    invalid_power = ~isfinite(estimate(3, :)) | estimate(3, :) < 0;
    estimate(3, invalid_power) = NaN;
    estimate(3, :) = sqrt(estimate(3, :));
    esti_errors(:, target_cols, version_idx) = target_truth(:, target_cols) - estimate;
end

fprintf('\n=========== 三版 AFNE 精估计误差（真值减估计值） ===========\n');
fprintf('目标\t版本\t归一化时延误差\t归一化多普勒误差\t幅度误差\n');
for target_idx = 1:num_truth_targets
    for version_idx = 1:numel(esti_versions)
        if target_idx <= num_reported_targets(version_idx)
            fprintf('%d\t%s\t%+.8f\t%+.8f\t%+.8f\n', ...
                target_idx, esti_versions{version_idx}, esti_errors(:, target_idx, version_idx));
        else
            fprintf('%d\t%s\t未输出估计\n', target_idx, esti_versions{version_idx});
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 2.AFNE算法-end %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%% （3）两阶段 RFT 与 AFNE 精估计对照 %%%%%
% RFT 精估计沿用粗峰功率顺序。仅在误差统计时按两轴格距将估计与真值一对一对应。
rft_errors = nan(3, num_truth_targets);
rft_amplitude = nan(1, num_truth_targets);
if ~isempty(RFT_no_paramenter_esti_v10)
    rft_delay_diff = target_truth(1, :).' - RFT_no_paramenter_esti_v10(:, 1).';
    rft_doppler_diff = target_truth(2, :).' - RFT_no_paramenter_esti_v10(:, 2).';
    rft_match_cost = (rft_delay_diff / algorithm.coarse_delay_search_step).^2 + ...
        (rft_doppler_diff / algorithm.coarse_doppler_search_step).^2;
    rft_pairs = matchpairs(rft_match_cost, 1 + num_truth_targets * max(rft_match_cost, [], 'all'));
    rft_truth_cols = rft_pairs(:, 1);
    rft_matched = RFT_no_paramenter_esti_v10(rft_pairs(:, 2), :).';
    % 匹配时非相干峰功率约为 |增益|^2 * mean(E_symbol.^2)，先除以参考功率因子再开平方。
    % rft_matched(3, :) = sqrt(rft_matched(3, :) / mean(E_symbol.^2));
    rft_matched(3, :) = sqrt(rft_matched(3, :));
    rft_amplitude(rft_truth_cols) = rft_matched(3, :);
    rft_errors(:, rft_truth_cols) = target_truth(:, rft_truth_cols) - rft_matched;
end

fprintf('\n=========== 同一回波的 RFT / AFNE 误差对照（真值减估计值） ===========\n');
fprintf('目标\t算法\t\t归一化时延误差\t归一化多普勒误差\t幅度估计\t\t幅度误差\n');
for target_idx = 1:num_truth_targets
    if all(isfinite(rft_errors(1:2, target_idx)))
        fprintf('%d\tRFT v10 估计\t%+.8f\t%+.8f\t%.8f\t%+.8f\n', ...
            target_idx, rft_errors(1:2, target_idx), rft_amplitude(target_idx), rft_errors(3, target_idx));
    else
        fprintf('%d\tRFT v10 估计\t少报\n', target_idx);
    end
    for version_idx = 1:numel(esti_versions)
        if target_idx <= num_reported_targets(version_idx)
            afne_amplitude = target_truth(3, target_idx) - esti_errors(3, target_idx, version_idx);
            fprintf('%d\tAFNE %s 精估计\t%+.8f\t%+.8f\t%.8f\t%+.8f\n', ...
                target_idx, esti_versions{version_idx}, esti_errors(1:2, target_idx, version_idx), ...
                afne_amplitude, esti_errors(3, target_idx, version_idx));
        else
            fprintf('%d\tAFNE %s 精估计\t未输出估计\n', target_idx, esti_versions{version_idx});
        end
    end
end
