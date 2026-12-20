function [delay_grid, doppler_grid, steps, SNR_metric_dB, is_global] = f_RFT_searchRange_v3( ...
    SNR_dB, true_delay, true_nor_doppler, Nsym, min_delay, max_delay, ...
    min_doppler, max_doppler, full_delay_step, full_doppler_step, num_target)
% V3.1  RFT v10 非相干仿真网格，前 11 个输入顺序与 v2 一致。
% 输入：接收 SNR (dB)、真值 d=tau*fs_up 和 nu=fd/delta_f、符号数、
%       两维全局上下界、全局搜索步长、目标数（默认按时延个数）。
% 输出：每行一个目标的时延和多普勒网格、步长 [Delta_d, Delta_nu]、
%       折算到 500 符号的 SNR (dB)、是否共用全局搜索。
% 局部搜索使用真值先验，仅用于仿真。全局模式各行相同，只需搜一次。

    if nargin < 11
        num_target = numel(true_delay);
    end
    SNR_metric_dB = SNR_dB + 10*log10(Nsym/500);
    is_global = SNR_metric_dB <= -30;
    if is_global
        steps = [full_delay_step, full_doppler_step];
        delay_grid = repmat(min_delay:steps(1):max_delay, num_target, 1);
        doppler_grid = repmat(min_doppler:steps(2):max_doppler, num_target, 1);
        return;
    end

    % 每行：[折算 SNR 上界(dB)，归一化时延步长，归一化多普勒步长]。
    search_table = [
       -25   0.0125   0.00625
       -20   0.00625  0.004
       -15   0.004    0.002
       -10   0.002    0.001
        -4   0.0008   0.0005
        -2   0.0005   0.0004
         0   0.0005   0.00025
         2   0.0004   0.00025
         4   0.00025  0.0002
         6   0.00025  0.000125
         8   0.0002   0.0001
        10   0.000125 0.0001
       inf   0.000125 0.00005];
    idx = find(SNR_metric_dB <= search_table(:,1), 1);

    steps = search_table(idx,2:3);
    if numel(true_delay) ~= num_target || numel(true_nor_doppler) ~= num_target
        error('局部搜索需要每个目标的真实时延和多普勒。');
    end

    % 在固定格点上取离真值最近的中心，越界时整体平移，保留 101 点。
    lo = ceil([min_delay,min_doppler] ./ steps);
    hi = floor([max_delay,max_doppler] ./ steps);
    if any(hi-lo < 100)
        error('全局范围不足以容纳当前步长的 101 点网格。');
    end
    center = round([true_delay(:),true_nor_doppler(:)] ./ steps);
    center = min(max(center,lo+50),hi-50);
    delay_grid = (center(:,1) + (-50:50)) * steps(1);
    doppler_grid = (center(:,2) + (-50:50)) * steps(2);
end
