close all
clear

load("RMSE_result_20261220_225828.mat");

figure;
semilogy(para.SNR, AFNE_delay_esti_RMSE, 'b+-', 'LineWidth', 1.5);
hold on;
semilogy(para.SNR, RFT_delay_esti_RMSE, 'r-o', 'LineWidth', 1.5);
grid on;
legend('AFNE', 'RFT');
xlabel('SNR (dB)');
ylabel('Normalized Delay RMSE');
title('Normalized Delay Estimation RMSE vs SNR');

figure;
semilogy(para.SNR, AFNE_doppler_esti_RMSE, 'b+-', 'LineWidth', 1.5);
hold on;
semilogy(para.SNR, RFT_doppler_esti_RMSE, 'r-o', 'LineWidth', 1.5);
grid on;
legend('AFNE', 'RFT');
xlabel('SNR (dB)');
ylabel('Normalized Doppler RMSE');
title('Normalized Doppler Estimation RMSE vs SNR');

figure;
semilogy(para.SNR, AFNE_channel_coef_esti_RMSE, 'b+-', 'LineWidth', 1.5);
hold on;
semilogy(para.SNR, RFT_channel_coef_esti_RMSE, 'r-o', 'LineWidth', 1.5);
grid on;
legend('AFNE', 'RFT');
xlabel('SNR (dB)');
ylabel('Amplitude');
title('Amplitude RMSE vs SNR');
