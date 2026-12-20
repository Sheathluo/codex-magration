function [result,fig] = f_AFNE_power_CRB(para,cfg,algorithm,Tx_signal,Tx_signal_PS_AFDM_eff,SNR)
% 单目标 AFNE 功率面的根 CRB 随 SNR 变化。沿用 main_20261129_v13 的变量。
% 在生成发射波形后调用，最后一个参数省略时采用 para.SNR (dB)。
% [result,fig] = f_AFNE_power_CRB(para,cfg,algorithm,Tx_signal,Tx_signal_PS_AFDM_eff,-30:5:10);
% 仅使用给定帧和真值，固定无噪声峰页和窗口。未计入随机选页及模板失配。
% result.CRB 和 result.rootCRB 每行对应一个 SNR，列顺序见 result.names。
    if nargin<6 || isempty(SNR)
        SNR = para.SNR;
    end
    validateattributes(SNR,{'numeric'},{'real','finite','nonempty','vector'});
    assert(cfg.num_target==1 && isscalar(cfg.delay_vec) && isscalar(cfg.doppler_vec), ...
        '仅适用于单目标，请使用单目标的 cfg。');
    assert(ismember(cfg.flag_delayMigration,[1 3]),'仅支持符号级徙动或无徙动。');
    assert(numel(algorithm.nor_delay_search_set)>=2*algorithm.N_delay_peak+1 && ...
        numel(algorithm.nor_doppler_search_set)>=2*algorithm.N_doppler_peak+1, ...
        '粗搜索区域小于拟合窗口。');
    result.SNR = SNR(:);
    result.names = ["delay","doppler","amplitude","power"];
    [result.CRB,result.info] = localBounds(Tx_signal,Tx_signal_PS_AFDM_eff, ...
        para,cfg,algorithm,result.SNR);
    result.rootCRB = sqrt(result.CRB);
    result.delay_CRB = result.CRB(:,1);
    result.doppler_CRB = result.CRB(:,2);
    result.channel_coef_CRB = result.CRB(:,3);
    result.power_CRB = result.CRB(:,4);

    fig = figure('Name','AFNE 单目标功率面 CRB','Color','w','Position',[100 150 1150 390]);
    layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
    title(layout,sprintf('AFNE 固定补偿页与局部窗口 · 高斯近似 · N = %d, K = %d',para.Nc,para.Nsym));
    labels = {'归一化时延','归一化多普勒','目标幅度增益'};
    units = {'根 CRB（采样点）','根 CRB（f_d / Δf）','根 CRB（幅度）'};
    for i = 1:3
        ax = nexttile(layout);
        semilogy(ax,result.SNR,result.rootCRB(:,i),'-o','LineWidth',1.6, ...
            'MarkerSize',5,'Color',[0.04 0.36 0.58],'MarkerFaceColor','w');
        grid(ax,'on');
        xlabel(ax,'SNR (dB)');
        ylabel(ax,units{i});
        title(ax,labels{i});
    end
end

function [crb,info] = localBounds(tx,ref,para,cfg,alg,SNR)
% 单目标局部功率面高斯近似。每行对应一个复采样点噪声功率。
% crb 列为时延(采样点)、Doppler(fd/Δf)、幅度、功率的方差下界。
% 仅在无噪声回波上选一次补偿页与峰窗，求导时固定，不含选峰概率。
% 使用 v5 信道实际波形，k 间噪声独立，参数扰动时保持噪声方差不变。
    K = para.Nsym;
    P = para.Nc*para.L;
    p = abs(cfg.chan_coef)^2;
    assert(isscalar(p) && p>0 && isfinite(p));
    assert(ismember(cfg.flag_delayMigration,[1 3]) && isequal(size(ref),[P K]));
    [~,nu,~,tau,~,~,pad] = f_sensing_delay_doppler_trajectory_v5( ...
        cfg,para,cfg.delay_vec,cfg.doppler_vec,1);
    clean = f_time_vary_channel_v5(tx(:),para.Nc,para.L,1,1,tau,nu,pad,para.sinc_filter_len,0,false);
    rx = f_AFDM_Rx_preprocess_v1(clean,cfg,para);
    info.power_signal = p*mean(abs(clean).^2);
    noisePower = info.power_signal./10.^(SNR/10);
    info.power_noise = noisePower;
    [maps,page,allBins] = f_AFDM_coarseRM_MF_v13(rx,ref,para,alg,cfg);
    info.page = page;
    map = maps(:,:,page);
    bins = [allBins(page,:);zeros(1,K)];
    [~,peak] = max(map(:));
    [i,j] = ind2sub(size(map),peak);
    rows = window(i,alg.N_delay_peak,size(map,1));
    cols = window(j,alg.N_doppler_peak,size(map,2));
    info.rows = rows; info.cols = cols; info.bins = bins;
    M = numel(rows)*numel(cols);
    A = zeros(M,1); dA = zeros(M,2);
    V = zeros(M,M,4); % 纯噪声、信号交叉项、交叉项的时延和 Doppler 导数
    n = (0:P-1).';
    phase = exp(-2i*pi/P*n*alg.nor_doppler_search_set(cols))/P;
    stride = para.samples_per_symbol*para.L;
    gamma = stride*para.delta_f/para.fc*(cfg.flag_delayMigration==1);
    % v5 先整体循环移位，再按 v4 的归一化 sinc 核插值。固定整数支撑求局部导数。
    d0 = floor(tau(1));
    x = circshift([tx(:);zeros(pad,1)],d0);
    idx = f_AFDM_Rx_preprocess_v1((1:numel(x)).',cfg,para);
    taps = (-para.sinc_filter_len:para.sinc_filter_len).';
    for k = 1:K
        t = idx(:,k);
        first = para.N_preSuffix+(k-1)*stride+1;
        assert(t(1)-d0>=first && t(end)-d0<first+stride, ...
            '有效采样跨越徙动分段，需逐点求导。');
        delay = tau(t(1)-d0)-d0;
        D = round(delay);
        u = taps-(delay-D);
        h = sinc(u);
        dh = zeros(size(u));
        nz = abs(u)>1e-5;
        dh(nz) = (h(nz)-cos(pi*u(nz)))./u(nz);
        dh(~nz) = pi^2*u(~nz)/3;
        dh = (dh-h*(h.'*dh)/(h.'*h))/norm(h);
        pos = t-D-taps.';
        valid = pos>=1 & pos<=numel(x);
        pos(~valid) = 1;
        rt = ((x(pos).*valid)*dh).*exp(2i*pi*nu/P*(t-1));
        % 去除整符号公共相位导数，对功率均值及协方差均无影响。
        rv = (k-1)*gamma*rt + (2i*pi/P)*(t-t(1)).*rx(:,k);
        % circshift(-bin) 的输出第 r 行取原面 r+bin 行。
        src = mod(rows-1+bins(1,k),size(map,1))+1;
        delays = alg.nor_delay_search_set(src);
        B = zeros(M,size(rx,1));
        for r = 1:numel(rows)
            B(r:numel(rows):end,delays(r)+(1:P)) = (conj(ref(:,k)).*phase).';
        end
        response = B*[rx(:,k),rt,rv];
        g = response(:,1);
        R = B*B';
        A = A+abs(g).^2;
        dA = dA+2*real(conj(g).*response(:,2:3));
        V(:,:,1) = V(:,:,1)+abs(R).^2;
        V(:,:,2) = V(:,:,2)+2*real((conj(g)*g.').*R);
        for q = 1:2
            dg = response(:,q+1);
            V(:,:,q+2) = V(:,:,q+2)+2*real((conj(dg)*g.'+conj(g)*dg.').*R);
        end
    end
    A = A/K; dA = dA/K; V = V/K^2;
    assert(norm(A-reshape(map(rows,cols),[],1)) < 1e-9*max(1,norm(A)), ...
        '局部匹配滤波与 v13 补偿页不一致。');
    J = [p*dA,A];
    crb = zeros(numel(noisePower),4);
    for s = 1:numel(noisePower)
        w = noisePower(s);
        C = w^2*V(:,:,1)+w*p*V(:,:,2);
        dC = w*cat(3,p*V(:,:,3:4),V(:,:,2));
        F = chol((C+C.')/2,'lower');
        Z = F\J;
        U = zeros(M*M,3);
        for q = 1:3
            H = F\dC(:,:,q)/F.';
            U(:,q) = H(:);
        end
        fim = Z.'*Z+0.5*(U.'*U);
        assert(rcond(fim)>1e-13,'Fisher 信息矩阵病态，无法辨识。');
        bounds = diag(fim\eye(3));
        crb(s,:) = [bounds(1:2).',bounds(3)/(4*p),bounds(3)];
        info.fim(:,:,s) = fim;
        info.rcond(s) = rcond(C);
    end
    info.unitPower = A;
    info.derivatives = dA;
end

function ids = window(i,half,len)
    center = min(max(i,half+1),len-half);
    ids = center+(-half:half);
end
