function theoretical_AF_migration = f_AFDM_theoretical_AF_migration_accumu_v2(AFDM_ambiguty_func, ...
    esti_power, esti_norm_delay, esti_norm_doppler, num_symbols, delay_migration_bins, doppler_migration_bins)
% 版本信息
%   V2.0（2026-12-13）用零时延、零多普勒的理论模糊函数生成基准面，再施加逐符号整数徙动。
%
% 输入
%   AFDM_ambiguty_func     零时延、零多普勒的实值理论模糊函数功率矩阵，行对应时延，列对应多普勒。
%   esti_power             目标功率，非负标量，直接乘到基准功率面上。
%   esti_norm_delay        参考符号的真实时延，单位为完整理论网格的时延格，可为分数。
%   esti_norm_doppler      参考符号的真实多普勒，单位为完整理论网格的多普勒格，可为分数。
%   delay_migration_bins   各符号相对参考符号的时延位移，单位为完整理论网格的整数格。
%   num_symbols            参与平均的符号数，正整数。
%   doppler_migration_bins 各符号相对参考符号的多普勒位移，单位为完整理论网格的整数格。
%                          可省略或传入 []，此时所有符号的多普勒位移为零。
%
% 两个位移向量均可为行向量或列向量，长度为 num_symbols。正值沿索引增大方向移动。
% 以第一个符号为参考时，两个位移向量的首项均为零。
%
% 输出
%   theoretical_AF_migration           在完整网格上循环移位后，按符号等权平均得到的二维功率面，尺寸与 X 相同。

    %% 1. 整理每个符号的时延和多普勒位移
    num_symbols = double(num_symbols);
    % 仅考虑距离徙动时，多普勒列保持在基准位置。
    if nargin < 7 || isempty(doppler_migration_bins)
        doppler_migration_bins = zeros(num_symbols, 1);
    end
    % 每行对应一个符号，两列依次存放时延和多普勒位移。
    migration_shifts = [double(delay_migration_bins(:)), double(doppler_migration_bins(:))];

    %% 2. 按参考符号的真实时延和多普勒生成基准功率面
    [num_delay, num_doppler] = size(AFDM_ambiguty_func);
    doppler_freq_bins = (0:num_doppler - 1) - floor(num_doppler / 2); % 第二维居中的频率索引
    % 沿第二维乘线性相位，使功率面移动 doppler_bin 列。
    doppler_phase = exp((-1i * 2 * pi * double(esti_norm_doppler) / num_doppler) * doppler_freq_bins);
    doppler_spectrum = fftshift(fft(AFDM_ambiguty_func, [], 2), 2); % 沿第二维变换并将零频移到中间
    doppler_shifted = ifft(ifftshift(doppler_spectrum .* doppler_phase, 2), [], 2); % 恢复频率顺序再逆变换

    delay_freq_bins = ((0:num_delay - 1) - floor(num_delay / 2)).'; % 第一维居中的频率索引，取列向量
    % 沿第一维乘线性相位，使功率面移动 delay_bin 行。
    delay_phase = exp((-1i * 2 * pi * double(esti_norm_delay) / num_delay) * delay_freq_bins);
    delay_spectrum = fftshift(fft(doppler_shifted, [], 1), 1); % 在多普勒移位结果上沿第一维变换
    % 时延逆变换后取实部，并缩放为目标功率。
    reference_response = double(esti_power) .* real(ifft(ifftshift(delay_spectrum .* delay_phase, 1), [], 1));

    %% 3. 按整数位移分组，再按符号等权平均
    [unique_shifts, ~, group_index] = unique(migration_shifts, 'rows'); % 相同二维位移归为一组
    group_counts = accumarray(group_index, ones(size(group_index))); % 统计每组的符号数
    theoretical_AF_migration = zeros(size(AFDM_ambiguty_func), 'like', reference_response);
    for group_idx = 1:size(unique_shifts, 1)
        % 每组从基准面出发移动一次，越界的元素循环回到另一侧。
        shifted_response = circshift(reference_response, unique_shifts(group_idx, :));
        % 乘该组的符号占比，等价于逐符号移位后取平均。
        theoretical_AF_migration = theoretical_AF_migration + (group_counts(group_idx) / num_symbols) .* shifted_response;
    end
end
