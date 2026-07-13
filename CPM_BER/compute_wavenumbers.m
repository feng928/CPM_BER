function [k0, k1] = compute_wavenumbers(f, sigma1)
% COMPUTE_WAVENUMBERS 计算空气和海水中的电磁波波数
%   [k0, k1] = compute_wavenumbers(f, sigma1)
%
% 输入:
%   f:      频率 [Hz]，标量或列向量 [Nf x 1]
%   sigma1: 海水电导率 [S/m]，标量
%
% 输出:
%   k0: 空气中波数 [rad/m]，实数，与 f 同尺寸
%   k1: 海水中波数 [rad/m]，复数，与 f 同尺寸
%       k1 = sqrt(i*omega*mu0*sigma1) = sqrt(omega*mu0*sigma1/2)*(1+i)
%
% 公式:
%   k0 = omega*sqrt(mu0*epsilon0) = omega/c
%   k1 = sqrt(i*omega*mu0*sigma1)
%       = sqrt(omega*mu0*sigma1/2) * (1 + i)
%       实部和虚部相等，虚部导致指数衰减

C = constants();
mu0 = C.mu0;
epsilon0 = C.epsilon0;
c = C.c;

omega = 2 * pi * f;          % 角频率 [rad/s]

% 空气波数（实数）
k0 = omega / c;

% 海水波数（复数）
% sqrt(i) = (1+i)/sqrt(2)，因此:
% k1 = sqrt(i*omega*mu0*sigma1) = sqrt(omega*mu0*sigma1)*(1+i)/sqrt(2)
%    = sqrt(omega*mu0*sigma1/2)*(1+i)
alpha = sqrt(omega .* mu0 .* sigma1 ./ 2);  % 衰减常数 = 相位常数
k1 = alpha .* (1 + 1i);

end
