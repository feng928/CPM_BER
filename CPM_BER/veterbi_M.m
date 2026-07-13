clc
clear
close all
%% Pulse shape & Variable initialization
MAIN             = MainFunctions;
pulse_length     = 1;
os               = 2^2;
Ts               = 1/os;
width            = 0.7;
dmin             = 1.78;
decision_delay   = 50;

modulation_index = 0.7;              % ← 固定调制指数 h = 0.7

%-------------- Modulated data ----------------------
snr              = 0:10;
M_ary_values     = [2, 4, 8];                     % ← 二 / 四 / 八进制
pulse_names      = {'GMSK BT=0.3', 'LRC', 'LREC'};
Mary_labels      = {'M=2', 'M=4', 'M=8'};
BER_all_pulses   = zeros(length(snr), 3, 3);      % snr × 脉冲类型(3) × M进制(3)

% ---- 信道参数 ----
f      = 30;         % 工作频率 [Hz]
rho    = 600000;     % 水平距离 [m]
z_rx   = 100;        % 接收点高度 [m]
d_src  = 1;          % 源埋深 [m]
sigma1 = 3.5;        % 地层电导率 [S/m]

% 使用 compute_H1rho 信道模型
h_channel = compute_H1rho(f, rho, z_rx, d_src, sigma1);

%% ── 外层：遍历 M 进制 ──────────────────────────────────────────
for m_idx = 1:length(M_ary_values)
    M_ary = M_ary_values(m_idx);       % ← 当前 M 进制

    %% ── 内层：遍历脉冲类型 ───────────────────────────────────
    for pulse = 2:4
        [g_t, q_t] = MAIN.CREATECPMPULSE(pulse, pulse_length, width, os, 0);

        m   = 1:M_ary;
        A_m = 2*m - 1 - M_ary;

        %% Receiver setup
        [States_Number, Branche_Number, phase_states] = ...
            MAIN.states_Branches(modulation_index, pulse_length, M_ary);
        [Branches, states_sort] = ...
            MAIN.states_transition(States_Number, Branche_Number, phase_states, ...
                                   pulse_length, M_ary, A_m, modulation_index);

        if pulse_length > 1
            Branche_metrics = zeros(Branche_Number, length((pulse_length-1)*os : pulse_length*os));
        else
            Branche_metrics = zeros(Branche_Number, length(1 : pulse_length*os+1));
        end
        for i = 1:Branche_Number
            alpha = Branches(i, 2:end);
            Branche_metrics(i,:) = MAIN.compute_Branche_metric(os, modulation_index, pulse_length, alpha, g_t);
        end

        %% Theoretical BER
        EbNodB_vect_lin  = 10.^(snr/10);
        x                = sqrt(dmin .* EbNodB_vect_lin);
        Q                = 0.5 .* erfc(x/sqrt(2));
        Pe               = Q;
        frame_max_length = 300 ./ Pe * log2(M_ary);
        BER_all          = zeros(1, length(snr));
        NBits_limit      = [10^4, 10^5];

        %% SNR loop
        for snr_no = 1:length(snr)
            NBits = frame_max_length(snr_no);
            if NBits > NBits_limit(2), NBits = NBits_limit(2); end
            if NBits < NBits_limit(1), NBits = NBits_limit(1); end

            pack      = 10^4;
            Nbits_div = round(NBits / pack);

            for I = 1:Nbits_div
                Nbits  = log2(M_ary) * floor(round(NBits/Nbits_div) / log2(M_ary));
                rand('seed', 16);
                bits   = randi([0 1], Nbits, 1).';
                bits_m = MAIN.Mapp(bits, M_ary, pulse);
                Nbits  = length(bits_m);

                bits_s     = upsample(bits_m, os);
                t_seq      = 0:Ts:Nbits-Ts;
                S_N        = conv(bits_s, g_t);
                S_N        = S_N(1:length(t_seq));
                Phi_N      = cumsum(S_N) * Ts;
                mod_signal = exp(1i*2*pi*modulation_index*Phi_N);

                channel_output  = h_channel * mod_signal((pulse_length-1)*os+1:end);
                received_signal = awgn(channel_output, ...
                    snr(snr_no) - 10*log10(os/log2(M_ary)), 'measured');
%                 snr_eff         = snr(snr_no) - 10*log10(os / log2(M_ary));
%                 received_signal = add_sas_noise(channel_output, snr_eff, alpha_sas, delta_sas);

                %% Viterbi Decoding
                DetectedBits = zeros(1, Nbits-decision_delay);
                DBits_idx    = 1;
                pathmetric   = zeros(States_Number, 1);
                pathmetric_n = zeros(States_Number, 1);
                SurvivorPath = zeros(States_Number, decision_delay);

                for n = 1:Nbits-pulse_length
                    Branche_metrics_cum = zeros(Branche_Number, 1);
                    for i = 1:Branche_Number
                        if n ~= 1
                            z = real(exp(-1i*Branches(i,1)) * ...
                                trapz(received_signal((n-1)*os:n*os) .* conj(Branche_metrics(i,:))) * Ts);
                        else
                            z = real(exp(-1i*Branches(i,1)) * ...
                                trapz(received_signal(1:1*os+1) .* conj(Branche_metrics(i,:))) * Ts);
                        end
                        Branche_metrics_cum(i) = z;
                    end

                    j = 1;
                    Branche_compare = zeros(1, M_ary);
                    for i = 1:M_ary:size(Branches,1)
                        for k = 0:M_ary-1
                            Branche_compare(k+1) = Branche_metrics_cum(states_sort(i+k,3)) + pathmetric(states_sort(i+k,1));
                        end
                        [pathmetric_n(j,1), idx] = max(Branche_compare);
                        idx = idx - 1;
                        if n <= decision_delay
                            SurvivorPath(states_sort(i+idx,2), n) = states_sort(i+idx,1);
                        else
                            if i == 1
                                SurvivorPath(:,1:end-1) = SurvivorPath(:,2:end);
                            end
                            SurvivorPath(states_sort(i+idx,2), end) = states_sort(i+idx,1);
                        end
                        j = j + 1;
                    end
                    pathmetric = pathmetric_n;

                    if n > decision_delay
                        [~, idxpath] = max(pathmetric);
                        currState    = idxpath;
                        for jj = decision_delay:-1:1
                            prevState = SurvivorPath(currState, jj);
                            if jj > 1, currState = prevState; end
                        end
                        DetectedBits(DBits_idx) = Branches(states_sort( ...
                            find(ismember(states_sort(:,1:2), [prevState currState], 'rows')), 3), 2);
                        DBits_idx = DBits_idx + 1;
                    end
                end

                if M_ary == 2
                    BER(snr_no) = nnz(bits_m(2+pulse_length:end-decision_delay-2-pulse_length) - ...
                                      DetectedBits(1+pulse_length:end-3-pulse_length));
                elseif M_ary == 4
                    BER(snr_no) = nnz(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length) - ...
                                      DetectedBits(1+3*pulse_length:end-4-3*pulse_length));
                elseif M_ary == 8
                    BER(snr_no) = nnz(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length) - ...
                                      DetectedBits(1+3*pulse_length:end-4-3*pulse_length));
                end

                BER_all(snr_no) = BER_all(snr_no) + BER(snr_no);

                if I == Nbits_div
                    if M_ary == 2
                        BER_all(snr_no) = BER_all(snr_no) / ...
                            (length(bits_m(2+pulse_length:end-decision_delay-2-pulse_length)) * Nbits_div);
                    elseif M_ary == 4 || M_ary == 8
                        BER_all(snr_no) = BER_all(snr_no) / ...
                            (length(bits_m(2+3*pulse_length:end-decision_delay-3-3*pulse_length)) * Nbits_div);
                    end
                end
            end % I loop
        end % snr loop

        BER_all_pulses(:, pulse-1, m_idx) = BER_all(:);  % ← 存入三维数组

    end % pulse loop
end % m_idx loop

%% ============================================================
%  BPSK 仿真（经过 h_channel 信道）
%% ============================================================
BER_BPSK = zeros(1, length(snr));

for snr_no = 1:length(snr)
    Nbits_PSK = max(NBits_limit(1), min(NBits_limit(2), round(frame_max_length(snr_no))));
    bits_b    = randi([0 1], 1, Nbits_PSK);
    s         = 2*bits_b - 1;

    r         = h_channel * s;
    r         = awgn(r, snr(snr_no), 'measured');

    y                = real(r);
    bits_hat         = double(y > 0);
    BER_BPSK(snr_no) = mean(bits_hat ~= bits_b);
end

%% ============================================================
%  QPSK 仿真（经过 h_channel 信道）
%% ============================================================
BER_QPSK = zeros(1, length(snr));

for snr_no = 1:length(snr)
    Nbits_PSK = max(NBits_limit(1), min(NBits_limit(2), round(frame_max_length(snr_no))));
    Nbits_q   = floor(Nbits_PSK/2)*2;
    bits_q    = randi([0 1], 1, Nbits_q);

    b1 = bits_q(1:2:end);
    b2 = bits_q(2:2:end);
    s  = ((2*b1 - 1) + 1j*(2*b2 - 1)) / sqrt(2);

    r  = h_channel * s;
    r  = awgn(r, snr(snr_no) + 10*log10(2), 'measured');

    b1_hat = double(real(r) > 0);
    b2_hat = double(imag(r) > 0);

    bits_hat_q          = zeros(1, Nbits_q);
    bits_hat_q(1:2:end) = b1_hat;
    bits_hat_q(2:2:end) = b2_hat;
    BER_QPSK(snr_no)    = mean(bits_hat_q ~= bits_q);
end

%% ── 绘图 ──────────────────────────────────────────────────────
% 颜色对应脉冲类型，线型+标记对应 M 进制
pulse_colors = {'b',  'g',  'k'};      % GMSK BT=0.3 / LRC / LREC
m_linestyles = {'-',  '--', ':'};       % M=2 实线 / M=4 虚线 / M=8 点线
m_markers    = {'o',  's',  'v'};       % M=2 圆圈 / M=4 方块 / M=8 三角

figure(1); clf;
for p_idx = 1:3           % 脉冲类型
    for m_idx = 1:3       % M 进制：2 / 4 / 8
        semilogy(snr, BER_all_pulses(:, p_idx, m_idx), ...
            [m_linestyles{m_idx}, m_markers{m_idx}], ...
            'Color',           pulse_colors{p_idx}, ...
            'MarkerFaceColor', pulse_colors{p_idx}, ...
            'LineWidth', 1.4,  ...
            'DisplayName', sprintf('%s, %s', pulse_names{p_idx}, Mary_labels{m_idx}));
        hold on;
    end
end

% ---- BPSK 仿真曲线 ----
semilogy(snr, BER_BPSK, '-*', ...
    'Color', [0.85 0.33 0.10], ...
    'MarkerFaceColor', [0.85 0.33 0.10], ...
    'LineWidth', 2.0, ...
    'DisplayName', 'BPSK（仿真）');

% ---- QPSK 仿真曲线 ----
semilogy(snr, BER_QPSK, '-^', ...
    'Color', [0.47 0.67 0.19], ...
    'MarkerFaceColor', [0.47 0.67 0.19], ...
    'LineWidth', 2.0, ...
    'DisplayName', 'QPSK（仿真）');

xlabel('E_b/N_0 (dB)');
ylabel('BER');
title('三类脉冲 × 二/四/八进制 BER 曲线（h = 0.7）');
legend('Location', 'southwest', 'NumColumns', 3);
grid on;  grid minor;
set(gca, 'GridAlpha', 0.3, 'GridLineStyle', ':');
ylim([1e-5, 1]);