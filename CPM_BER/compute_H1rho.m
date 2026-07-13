function H = compute_H1rho(f, rho, z, d, sigma1)
% COMPUTE_H1RHO 计算跨介质EM信道传递函数 H₁ᵨ(ρ,z)
%   H = compute_H1rho(f, rho, z, d, sigma1)
%
% 输入:
%   f:      频率 [Hz]，列向量 [Nf x 1]
%   rho:    水平距离 [m]，行向量 [1 x Nr]
%   z:      接收端深度 [m]，标量或向量
%   d:      发射端距海面高度 [m]，标量
%   sigma1: 海水电导率 [S/m]，标量（默认 4.0）
%
% 输出:
%   H: 复数传递函数矩阵 [Nf x Nr]
%
% 公式:
%   H₁ᵨ(ρ,z) = (iωμ₀)/(2πk₁) * [ Term1 - Term2 ]
%
%   Term1 = exp(-i·k₁·z) · exp(i·k₀·r_d) · (k₀/r_d + i/r_d²) · (ρ/r_d)
%   Term2 = exp(-k₁·d) · exp(i·k₁·r₀) · (1/ρ² + 3i/(2·k₁·ρ³))
%
%   其中 r_d = sqrt(d²+ρ²), r₀ = sqrt(z²+ρ²)
%
% 数值处理:
%   - 使用MATLAB隐式广播: f为Nf×1列向量, rho为1×Nr行向量 → H为Nf×Nr
%   - Term2在高频时因exp(-k₁·d)下溢自动消失
%   - ρ最小值限制在0.1m以避免1/ρ³溢出

if nargin < 5 || isempty(sigma1)
    C = constants();
    sigma1 = C.sigma1;
end

C = constants();
mu0 = C.mu0;

% 检查输入尺寸
if size(f, 2) ~= 1
    f = f(:);  % 确保f为列向量
end
if size(rho, 1) ~= 1
    rho = rho(:).';  % 确保rho为行向量
end

% ρ最小值保护
rho_min = 0.1;
if any(rho < rho_min)
    warning('COMPUTE_H1RHO:rho_too_small', ...
        '水平距离ρ < %.1f m，模型精度下降。已钳位到 %.1f m。', rho_min, rho_min);
    rho = max(rho, rho_min);
end

% 计算波数
[k0, k1] = compute_wavenumbers(f, sigma1);
% k0: [Nf x 1], k1: [Nf x 1]

% 计算距离
omega = 2 * pi * f;          % [Nf x 1]
rd = sqrt(d.^2 + rho.^2);     % 空气斜距（d为标量, .^兼容向量情况）
r0 = sqrt(z.^2 + rho.^2);     % 水中斜距（z可为标量或向量, .^逐元素运算）

% === Term 1: 空气路径/侧面波 ===
% T1 = exp(-i·k1·z) · exp(i·k0·rd) · (k0/rd + i/rd²) · (ρ/rd)
%
% exp(-i·k1·z): k1 为 [Nf×1], z 为标量/行向量 → 广播得 [Nf×Nz] 或 [Nf×1]
% exp(i·k0·rd): k0 为 [Nf×1], rd 为 [1×Nr] → 广播得 [Nf×Nr]
% (k0/rd + i/rd²): 同上广播
% (ρ/rd): [1×Nr]

k1_z_factor = exp(-1i * k1 .* z);          % [Nf x 1]
k0_rd_phase  = exp(1i * k0 .* rd);          % [Nf x Nr] (广播)
far_near_1   = k0 ./ rd + 1i ./ (rd.^2);    % [Nf x Nr] (广播)
geo_factor_1 = rho ./ rd;                   % [1 x Nr]

Term1 = k1_z_factor .* k0_rd_phase .* far_near_1 .* geo_factor_1;

% === Term 2: 水中直接路径 ===
% T2 = exp(-k1·d) · exp(i·k1·r0) · (1/ρ² + 3i/(2·k1·ρ³))
%
% exp(-k1·d): k1 为 [Nf×1], d 为标量 → [Nf×1]
%   高频时可能下溢，显式处理
% exp(i·k1·r0): k1 为 [Nf×1], r0 为 [1×Nr] → [Nf×Nr]

k1_d_decay = exp(-k1 .* d);                 % [Nf x 1]
k1_d_decay(abs(k1_d_decay) < 1e-300) = 0;   % 下溢保护

k1_r0_factor = exp(1i * k1 .* r0);          % [Nf x Nr] (广播)

far_near_2 = 1./(rho.^2) + 3i./(2 * k1 .* rho.^3);  % [Nf x Nr] (广播)

Term2 = k1_d_decay .* k1_r0_factor .* far_near_2;

% === 合成传递函数 ===
% H = (i·ω·μ₀)/(2π·k₁) * (Term1 - Term2)
prefactor = (1i * omega .* mu0) ./ (2 * pi * k1);  % [Nf x 1]
H = prefactor .* (Term1 - Term2);                   % [Nf x Nr]

end
