clc
clear
close all
%% Pulse shape & Variable initialization
MAIN             = MainFunctions;
% pulse            = 2;      % 1 -> lorentzian pulse
                           % 2 -> GMSK pulse BT = 0.3
                           % 3 -> LRC pulse
                           % 4 -> LREC pulse
pulse_length     = 1;      % 1  -> Full response
                           % >1 -> Partial response
os               = 2^2;    % 过采样因子
Ts               = 1/os;   % 采样间隔
M_ary            = 2^1;    % 调制阶数
modulation_index = 0.5;    % 调整指数h
width            = 0.7;    % 仅用于洛伦兹脉冲的宽度参数（当pulse=1时使用，其他情况忽略）
dmin             = 1.78;   % 最小距离，用于理论误码率计算（此处为GMSK BT=0.3的值）
decision_delay   = 50;     %维特比译码的判决延迟，即观察多少个符号后才对最早的那个符号做出判决

%-------------- Modulated data ----------------------
snr           = 0:10;%信噪比范围（dB）
%BER_all       = zeros(1,length(snr));%初始化存储仿真误码率的向量
BER_all_pulses   = zeros(length(snr), 3); 
pulse_names      = {'GMSK BT=0.3', 'LRC', 'LREC'};

% ---- 信道参数 ----
f      = 30;         % 工作频率 [Hz]
rho    = 600000;     % 水平距离 [m]
z_rx   = 100;        % 接收点高度 [m]
d_src  = 1;          % 源埋深 [m]
sigma1 = 3.5;        % 地层电导率 [S/m]

% 使用 compute_H1rho 信道模型
h_channel = compute_H1rho(f, rho, z_rx, d_src, sigma1);

%% frequency pulse
for pulse = 2:4
[g_t,q_t]     = MAIN.CREATECPMPULSE(pulse,pulse_length,width,os,0);% 函数返回CPM的脉冲形状g_t和相位脉冲q_t（g_t的积分）
% g_t是频率脉冲，q_t是相位脉冲    
m  = 1:M_ary;
if(pulse~=1)
    A_m    = 2*m-1-M_ary;       % Different modulation level
else
    modulation_index      = 2*modulation_index;
    A_m    =  0:M_ary-1;        % Different modulation level
end
%-------------------------------------------------------------------------------------------------------------

%% ---------------------------------------------- Receiver------------------------------------------------------
%---------------------------- states -- Branches -----------------------------------
[States_Number,Branche_Number,phase_states] = MAIN.states_Branches(modulation_index,pulse_length,M_ary);
[Branches,states_sort] = MAIN.states_transition(States_Number,Branche_Number,phase_states,pulse_length,M_ary,A_m,modulation_index);
%------------------------------- Branche_metric ----------------------------------
if(pulse_length>1)
    Branche_metrics = zeros(Branche_Number,length(((pulse_length-1)*os:pulse_length*os)));
else
    Branche_metrics = zeros(Branche_Number,length(1:pulse_length*os+1));
end
for i = 1:Branche_Number
    alpha                = Branches(i,2:end);
    Branche_metrics(i,:) = MAIN.compute_Branche_metric(os, modulation_index, pulse_length, alpha, g_t);
end

    
%-------------theoretical BER calculation-----------------------
EbNodB_vect_lin = 10.^(snr/10);
x               = sqrt(dmin.*EbNodB_vect_lin);
Q               = 0.5.*erfc(x/sqrt(2));
Pe              = Q;
frame_max_length = 300./Pe*log2(M_ary);
BER_all    = zeros(1,length(snr));
tic
NBits_limit = [10^4,10^5]; % min, max of number of bits in the whole frame
% Itterate over all the snr



for snr_no = 1:length(snr)
    NBits      = frame_max_length(snr_no); % Number of bits (number of bits the whole frame)
    if(NBits>NBits_limit(2))
        NBits = NBits_limit(2);
    end
    if(NBits<NBits_limit(1))
        NBits = NBits_limit(1);
    end
    pack       = 10^4;                    
    Nbits_div  = round(NBits/pack); % 帧中的包数量（每个包=10^4） 
    % 对于每次信噪比（snr）迭代，遍历所有Nbits_div，其中 
    % Nbits_div是包的数量。
    for I = 1:Nbits_div
        Nbits       = log2(M_ary)*floor(round(NBits/Nbits_div)/log2(M_ary));
        rand('seed', 16);
        bits   = randi([0 1],Nbits,1).';
        bits_m = MAIN.Mapp(bits, M_ary, pulse);
        Nbits  = length(bits_m);               % Number of bits change after applying the mapping (only for M-ary>2).
        %% --------------------------- Modualtion -----------------------------------
        %----------------- Modulated signal (information dependent)------------------
        bits_s        = upsample(bits_m,os);
        t_seq         = 0:Ts:Nbits-Ts;
        S_N           = conv(bits_s,g_t);
        S_N           = S_N(1:length(t_seq));
        Phi_N         = cumsum(S_N)*Ts;
        mod_signal    = exp(1i*2*pi*modulation_index*Phi_N);
        %----------------------------------------------------------------------------
        %received_signal      = awgn(mod_signal((pulse_length-1)*os+1:end), snr(snr_no)-10*log10(os/log2(M_ary)), 'measured');
        % 新代码（先过信道 h，再加 AWGN 噪声）
%         singal = fft(mod_signal((pulse_length-1)*os+1:end));
%         H = fft(h_channel);
%         Y = singal * H;
        channel_output  = h_channel * mod_signal((pulse_length-1)*os+1:end);
%         channel_output = ifft(Y);
        % ---- 计算参数 ----
%         snr_eff = snr(snr_no) - 10*log10(os/log2(M_ary));
%         SNR_lin = 10^(snr_eff / 10);
%         P_s     = mean(abs(channel_output).^2);
% 
%         alpha_s = 1.3;   % 可调，控制脉冲强度
%         gamma_s = sqrt(P_s / (2 * SNR_lin));
%         delta_s = 0;
%         N_s   = length(channel_output);
% 
%         % ---- 生成 SαS 噪声并叠加 ----

        received_signal = awgn(channel_output, ...
                       snr(snr_no)-10*log10(os/log2(M_ary)), 'measured');
        %------------------ Viterbi Decoding ------------------------------ 
        DetectedBits         = zeros(1,Nbits-decision_delay);
        DBits_idx            = 1; % index of the detected bit;
        pathmetric           = zeros(States_Number,1);
        pathmetric_n         = zeros(States_Number,1);
        SurvivorPath         = zeros(States_Number,decision_delay);
        for n = 1:Nbits-pulse_length
                Branche_metrics_cum   = zeros(Branche_Number,1);
                for i = 1:Branche_Number
                    if(n~=1)
                        %                         z = conv(r((n-1)*os:n*os), conj(flip(Branche_metrics(i,:))));
                        %                         Branche_metrics_cum(i) = real(z(os)*exp(-1i*Branches(i,1)));
                        % Check equation 3.14 p.22 from "Comparison of Noncoherent detectors for SOQPSK and GMSK in Phase Noise Channels"
                        z = real(exp(-1i*Branches(i,1))*trapz(received_signal((n-1)*os:n*os).*conj(Branche_metrics(i,:)))*Ts);
                        Branche_metrics_cum(i) = z;
                    else
                        %                         z = conv(r(1:1*os), conj(flip(Branche_metrics(i,:))));
                        %                         Branche_metrics_cum(i) = real(z(os)*exp(-1i*Branches(i,1)));
                        % Check equation 3.14 p.22 from "Comparison of Noncoherent detectors for SOQPSK and GMSK in Phase Noise Channels"
                        z = real(exp(-1i*Branches(i,1))*trapz(received_signal(1:1*os+1).*conj(Branche_metrics(i,:)))*Ts);
                        Branche_metrics_cum(i) = z;
                    end
                end
                j = 1;
                Branche_compare = zeros(1,M_ary);
               % 1- 遍历所有进入同一节点的分支，并选择指标最高的分支。（'Branche_compare'） 
               % 2- 接下来，保存最佳分支的路径指标，以用于计算下一分支的转换。（'pathmetric_n', 'pathmetric'） 
               % 3- 将状态保存在'SurvivorPath'表中，以供后续检测。'SurvivorPath'表中的每个值表示先前状态及其索引， 
               % 表示当前状态（新状态）。
                for i=1:M_ary:size(Branches,1)
                    for k = 0:M_ary-1
                        Branche_compare(k+1) = Branche_metrics_cum(states_sort(i+k,3)) + pathmetric(states_sort(i+k,1));
                    end
                    [pathmetric_n(j,1),idx] = max(Branche_compare);
                    idx = idx-1;
                    if(n<=decision_delay)
                        SurvivorPath(states_sort(i+idx,2),n) = states_sort(i+idx,1); % value = previous state (i+idx), index = new state of the survived path
                    else
                        if(i==1)
                            SurvivorPath(:,1:end-1) =  SurvivorPath(:,2:end); % shift one colum to the left.
                        end
                        SurvivorPath(states_sort(i+idx,2),end) = states_sort(i+idx,1);
                    end
                    j=j+1;
                end
                pathmetric = pathmetric_n;
            if(n>decision_delay)
                %-------------------- trace back unit----------------------------
                [maxPath idxpath] = max(pathmetric);
                currState         = idxpath;
                
                for jj = decision_delay:-1:1
                    prevState         = SurvivorPath(currState,jj);
                    if(jj>1)
                        currState         = prevState;
                    end
                end
                DetectedBits(DBits_idx) = Branches(states_sort(find(ismember(states_sort(:,1:2),[prevState currState],'rows')),3),2);
                DBits_idx = DBits_idx+1;
            end
            
        end
        if(M_ary==2)
            BER(snr_no)       = nnz(bits_m(2+pulse_length:end-decision_delay-2-pulse_length)-DetectedBits(1+pulse_length:end-3-pulse_length));
        elseif(M_ary==4)
            BER(snr_no)       = nnz(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length)-DetectedBits(1+3*pulse_length:end-4-3*pulse_length));
        elseif(M_ary==8)
            BER(snr_no)       = nnz(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length)-DetectedBits(1+3*pulse_length:end-4-3*pulse_length));
        end
        
        BER_all(snr_no) = BER_all(snr_no)  + BER(snr_no);
        sprintf('BER_all for division number : %d / %d for the snr %d',I,Nbits_div,snr(snr_no))
        if(I==Nbits_div) % at the last frame
            if(M_ary==2)
                BER_all(snr_no) = BER_all(snr_no)/(length(bits_m(2+pulse_length:end-decision_delay-2-pulse_length))*Nbits_div);
            elseif (M_ary==4)
                BER_all(snr_no) = BER_all(snr_no)/(length(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length))*Nbits_div);
            elseif (M_ary==8)
                BER_all(snr_no) = BER_all(snr_no)/(length(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length))*Nbits_div);
            end
            sprintf('BER is %f',BER_all(snr_no))
        end
        
    end
end
BER_all_pulses(:, (pulse-1)) = BER_all;
end

%% ============================================================
%  BPSK 仿真
%  调制：s = ±1，单位功率，1 bit/symbol
%  信道：同一 h_channel（复标量）
%  噪声：awgn 'measured'，SNR参数 = Eb/N0（无需修正）
%  检测：相干 MF → sign(real(r · conj(h)))
%% ============================================================

BER_BPSK  = zeros(1, length(snr));

for snr_no = 1:length(snr)
    % 在 BPSK/QPSK 的 snr_no 循环内替换固定值
    Nbits_PSK = max(NBits_limit(1), min(NBits_limit(2), round(frame_max_length(snr_no))));
    bits_b = randi([0 1], 1, Nbits_PSK);
    s      = 2*bits_b - 1;                          % ±1

    r      = h_channel * s;                          % 过信道
    r      = awgn(r, snr(snr_no), 'measured');       % 加 AWGN（SNR = Eb/N0）

    % 相干检测：乘以 conj(h) 补偿相位，取实部判决
    y      = real(r);
    bits_hat = double(y > 0);
    BER_BPSK(snr_no) = mean(bits_hat ~= bits_b);
end

%% ============================================================
%  QPSK 仿真
%  调制：Gray编码，s = (±1 ± j)/√2，单位功率，2 bits/symbol
%  信道：同一 h_channel
%  噪声：awgn 'measured'，SNR参数 = Eb/N0 + 3dB（= Es/N0）
%        原因：QPSK 每符号含 2 bit，Es = 2·Eb，
%              awgn 以 Es/N0 衡量功率，需将 Eb/N0 折算为 Es/N0
%  检测：相干 MF → I路 sign(real)，Q路 sign(imag)
%% ============================================================
BER_QPSK = zeros(1, length(snr));

for snr_no = 1:length(snr)
    % 在 BPSK/QPSK 的 snr_no 循环内替换固定值
    Nbits_PSK = max(NBits_limit(1), min(NBits_limit(2), round(frame_max_length(snr_no))));
    Nbits_q = floor(Nbits_PSK/2)*2;       % 保证偶数
    bits_q  = randi([0 1], 1, Nbits_q);

    b1 = bits_q(1:2:end);                  % I 路比特 → 奇位
    b2 = bits_q(2:2:end);                  % Q 路比特 → 偶位

    % Gray 编码映射，保持单位符号功率 |s|² = 1
    s = ((2*b1 - 1) + 1j*(2*b2 - 1)) / sqrt(2);

    r = h_channel * s;                                              % 过信道
    r = awgn(r, snr(snr_no) + 10*log10(2), 'measured');            % 加 AWGN

    % 相干检测
    %y      = r * h_channel;          % 补偿信道相位（标量乘法）
    b1_hat = double(real(r) > 0);          % I 路判决
    b2_hat = double(imag(r) > 0);          % Q 路判决

    bits_hat_q          = zeros(1, Nbits_q);
    bits_hat_q(1:2:end) = b1_hat;
    bits_hat_q(2:2:end) = b2_hat;

    BER_QPSK(snr_no) = mean(bits_hat_q ~= bits_q);
end

%----------------------------------Plots----------------------------------------------

figure(1)

%semilogy(snr, BER_all, '--gv','MarkerFaceColor', 'g','linewidth', 1.2);
%hold on;
colors = {'g', 'b', 'm'};
markers = {'s', 'd', '^'};
for p = 1:3
    semilogy(snr, BER_all_pulses(:, p), ['--' markers{p}], ...
             'Color', colors{p}, 'MarkerFaceColor', colors{p}, ...
             'LineWidth', 1.2, 'DisplayName', pulse_names{p});
    hold on;
end

% ---- BPSK 仿真曲线 ----
semilogy(snr, BER_BPSK, '--ro', ...
    'MarkerFaceColor','r','LineWidth',1.2,'DisplayName','BPSK (仿真)');

% ---- QPSK 仿真曲线 ----
semilogy(snr, BER_QPSK, '--cv', ...
    'MarkerFaceColor','c','LineWidth',1.2,'DisplayName','QPSK (仿真)');


semilogy(snr,Pe,'--ko','linewidth', 1.2);
xlabel('E_b/N_0 (dB)'); 
ylabel('BER');
legend('Simulation', 'Bound');
grid on;
grid minor;    % 显示细网格 → 形成点状背景

% 可选：让网格更像图里的点线样式
set(gca, 'GridAlpha', 0.3);       % 网格透明度（让点更淡）
set(gca, 'GridLineStyle', ':');   % 网格线型改为点线