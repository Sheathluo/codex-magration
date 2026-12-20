function [chan_coef_sorted, delay_vec_sorted, doppler_vec_sorted] = sort_by_chan_coef(chan_coef, delay_vec, doppler_vec)
%SORT_BY_CHAN_COEF 按 chan_coef 从大到小排序，delay_vec 和 doppler_vec 同步重排
%
% 输入:
%   chan_coef   - 信道系数（实数或复数均可，按 abs 比较大小）
%   delay_vec   - 时延向量，长度须与 chan_coef 一致
%   doppler_vec - 多普勒向量，长度须与 chan_coef 一致
%
% 输出:
%   chan_coef_sorted, delay_vec_sorted, doppler_vec_sorted - 排序后的结果

    % 统一成列向量，避免行列不一致导致索引错位
    chan_coef   = chan_coef(:);
    delay_vec   = delay_vec(:);
    doppler_vec = doppler_vec(:);
    
    % 长度校验
    n = numel(chan_coef);
    assert(numel(delay_vec)   == n, 'delay_vec 长度必须与 chan_coef 一致');
    assert(numel(doppler_vec) == n, 'doppler_vec 长度必须与 chan_coef 一致');
    
    % 按幅值降序排序，拿到排序索引
    [~, idx] = sort(abs(chan_coef), 'descend');
    
    % 用同一索引同步重排
    chan_coef_sorted   = chan_coef(idx);
    delay_vec_sorted   = delay_vec(idx);
    doppler_vec_sorted = doppler_vec(idx);
end