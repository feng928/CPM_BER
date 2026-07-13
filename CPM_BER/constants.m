function C = constants()
% CONSTANTS 返回物理常数结构体
%   C = constants() 返回包含所有物理常数的结构体，所有值使用SI单位制

% 真空/空气电磁常数
C.mu0      = 4 * pi * 1e-7;           % [H/m]  真空磁导率
C.epsilon0 = 8.8541878128e-12;        % [F/m]  真空介电常数
C.c        = 1 / sqrt(C.mu0 * C.epsilon0);  % [m/s]  真空中光速

% 海水参数（标称值）
C.sigma1   = 3.5;                     % [S/m]  海水电导率（典型值）

% 热噪声参数
C.kB       = 1.380649e-23;            % [J/K]  玻尔兹曼常数
C.T0       = 290;                     % [K]    参考噪声温度

% 几何参数（标称值）
C.d_nominal    = 10;                  % [m]    发射端距海面高度
C.z_nominal    = 20;                  % [m]    接收端深度
C.rho_nominal  = 100;                 % [m]    水平距离

end
