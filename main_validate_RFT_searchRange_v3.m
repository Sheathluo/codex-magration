%% V3.1  验证单目标 RFT 的 101 点窗口，和同一步长的 201 点窗口逐次对照
% d=tau*fs_up，nu=fd/delta_f。局部窗口用真值先验，全局档不参与窗口比较。
% 每次试验各 SNR 共用目标和发射信号，噪声独立。触边样本保留在 RMSE 中。
clear;
seed = 20261223;
rng(seed);
snr_list = -40:5:10;              % 输入 SNR，dB
num_trials = 24;                  % 每档独立场景数
p.Nsym = 500;                     % 累积符号数
bounds = [0 37 -15 14.5];         % 时延、多普勒上下界
full_step = [1 0.5];              % v13 全局粗网格
out = fullfile('result',['RFT_101_vs_201_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);

%% 检查多目标、靠边平移、折算 SNR 和切换条件
[x,y,~,~,full] = f_RFT_searchRange_v3(-30,[0 37],[-15;14.5],1000,0,37,-15,14.5,1,0.5,2);
assert(~full && isequal(size(x),[2 101]) && isequal(size(y),[2 101]));
assert(all(x(:)>=0 & x(:)<=37) && all(y(:)>=-15 & y(:)<=14.5));
[x,y,~,~,full] = f_RFT_searchRange_v3(-30,8,2,500,0,37,-15,14.5,1,0.5,1);
assert(full && isequal(x,0:37) && isequal(y,-15:0.5:14.5));

%% 和 v13 相同的波形及符号级徙动
p.c = 3e8; p.fc = 11.7e9; p.fs_up = 10e6; p.L = 2;
p.Nc = 128; p.M = p.Nc; p.N = p.Nc; p.Mod = 16;
p.c1 = 8/(2*p.Nc); p.c2 = 0; p.beta = 0.35;
p.N_preSuffix = 20; p.Ncp = 20; p.N_tapFiler = 20;
p.delta_f = p.fs_up/p.L/p.Nc;
p.samples_per_symbol = p.Nc+p.Ncp+2*p.N_preSuffix;
cfg.index_start = 0; cfg.flag_delayMigration = 1;
[g, P] = f_pulse_shaping_filter(p);
p.len_signal = p.samples_per_symbol*p.L*p.Nsym + p.N_preSuffix*p.L;
records = nan(num_trials*numel(snr_list),19);
k = 0;
for trial = 1:num_trials
    truth = round([2+16*rand, -12.5+25*rand],4);
    [tx, ref] = f_AFDM_TxSignal_v2(p,g,P);
    [~,nu,~,tau,~,~,dmax] = f_sensing_delay_doppler_trajectory_v5(cfg,p,truth(1),truth(2),1);
    [clean,~,power] = f_time_vary_channel_v5(tx(:),p.Nc,p.L,1,1,tau,nu,dmax,300,0,false);
    for snr = snr_list
        noise = sqrt(power*10^(-snr/10)/2)*(randn(size(clean))+1j*randn(size(clean)));
        rx = f_AFDM_Rx_preprocess_v1(clean+noise,cfg,p);
        [d,v,h,metric,full] = f_RFT_searchRange_v3(snr,truth(1),truth(2),p.Nsym, ...
            bounds(1),bounds(2),bounds(3),bounds(4),full_step(1),full_step(2),1);
        wide = [NaN NaN];
        wide_edge = [NaN NaN];
        outside = NaN;
        if full
            [~,~,~,map] = f_AFDM_RFT_v10(rx,ref,d,v,p,0);
        else
            % 扩展时保持原格点。整个 201×201 面只算一次，两个窗口独立找峰。
            [D,ii] = expand_grid(d,h(1),bounds(1:2));
            [V,jj] = expand_grid(v,h(2),bounds(3:4));
            [~,~,~,wide_map] = f_AFDM_RFT_v10(rx,ref,D,V,p,0);
            [wide,wide_edge] = peak_info(wide_map,D,V);
            outside = any(wide<[d(1),v(1)] | wide>[d(end),v(end)]);
            map = wide_map(ii,jj);
        end
        [est,edge] = peak_info(map,d,v);
        k = k+1;
        records(k,:) = [trial snr metric full h truth est edge wide wide_edge outside numel(d) numel(v)];
    end
    fprintf('trial %d/%d，累计 %d 组观测\n',trial,num_trials,k);
    save([out '.mat'],'records','k','p','cfg','seed','snr_list','num_trials','bounds','full_step');
end

%% 逐档统计，触边率按全部试次计算。全局档的宽窗指标保留 NaN。
summary = [];
for snr = snr_list
    a = records(records(:,2)==snr,:);
    rmse = sqrt(mean((a(:,9:10)-a(:,7:8)).^2,1));
    wide_rmse = sqrt(mean((a(:,13:14)-a(:,7:8)).^2,1));
    changed = NaN;
    if ~a(1,4)
        changed = sum(any(a(:,9:10)~=a(:,13:14),2));
    end
    summary(end+1,:) = [snr a(1,3:6) a(1,18:19) size(a,1) mean(a(:,11:12),1) ...
        mean(any(a(:,11:12),2)) rmse mean(a(:,15:16),1) wide_rmse sum(a(:,17)) changed]; %#ok<SAGROW>
end
results = array2table(summary,'VariableNames',{'SNR','equiv_dB','global_grid','step_d','step_nu',...
    'Nd','Nnu','trials','edge_d','edge_nu','edge_any','RMSE_d','RMSE_nu','edge201_d','edge201_nu',...
    'RMSE201_d','RMSE201_nu','outside_count','changed_count'});
detail = array2table(records,'VariableNames',{'trial','SNR','equiv_dB','global_grid','step_d','step_nu',...
    'true_d','true_nu','est_d','est_nu','edge_d','edge_nu','est201_d','est201_nu','edge201_d',...
    'edge201_nu','outside','Nd','Nnu'});
save([out '.mat'],'results','detail','-append');
writetable(results,[out '.csv']);
disp(results);
disp(out);

function [grid,idx] = expand_grid(x,h,bounds)
    start = max(ceil(bounds(1)/h),min(round(x(1)/h)-50,floor(bounds(2)/h)-200));
    grid = (start+(0:200))*h;
    idx = round(x(1)/h)-start+(1:101);
    assert(isequal(grid(idx),x) && grid(1)>=bounds(1) && grid(end)<=bounds(2));
end

function [xy,edge] = peak_info(map,d,v)
    % 取非相干面最大值，避免边界被局部峰筛选排除。核对 v10 的首峰功率。
    peaks = find(islocalmax2(map,FlatSelection="first"));
    [val,t] = max(map(:));
    if isempty(peaks) || max(map(peaks))~=val
        warning('v10 局部峰与窗口最大值不一致，统计采用窗口最大值');
    end
    [i,j] = ind2sub(size(map),t);
    xy = [d(i),v(j)];
    edge = [i==1 || i==numel(d), j==1 || j==numel(v)];
end
