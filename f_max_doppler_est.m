clear

c  = 3e8;           % 光速，m/s
f  = 11.7e9;          % 载频，单位 Hz（示例：10 GHz）
VX = 680;           % m/s
VS = 7262;           % m/s
VR = 30;           % m/s

lambda = c / f;                                   % 波长，m
fd_sup = (2 / lambda) * (VX + sqrt(VS^2 + VR^2)) / 1e3% 上界，Hz

theta = atand(VS/VR)*2