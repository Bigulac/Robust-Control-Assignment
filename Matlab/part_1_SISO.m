close all
clc
clear

s = tf('s');

data = load("C:\Users\Bingulac\Documents\Штудиум\Delft Master\1 - Q2\Robust Control\Assignment\Assignment_Data_SC42145_2026.mat");
G_ss = data.FWT;
G_tf = minreal(tf(G_ss));

figure(1)
bode(G_tf)

figure(2)
legend()
pzplot(G_tf)

%% SISO TF from beta to omega

A_siso = G_ss.A;
B_siso = G_ss.B(:, 1);
C_siso = G_ss.C(1, :);
D_siso = G_ss.D(1, 1);

G_siso = ss(A_siso,B_siso,C_siso,D_siso);
G_siso_tf = -minreal(tf(G_siso));


figure(3)
bode(G_siso_tf)
grid on

figure(4)
pzmap(G_siso_tf)
grid on

%% SISO Controller

poles_siso = pole(G_siso_tf);
zeros_siso = zero(G_siso_tf);

K_PI = 1 + 0.1 / s;
K_phase_lead = 1;
K_c = 5;

K = K_c * K_PI * K_phase_lead;

%% Plotting wind disturbances

figure('NumberTitle', 'off' ,'Name', 'Without controller')
simWind(G_ss, tf(0), 'step')

figure('NumberTitle', 'off' ,'Name', 'With controller')
simWind(G_ss, K, 'step')


% %% Closed-loop response analysis
% T_openLoop = minreal(G_siso_tf * K);
% T_closedLoop = minreal(feedback(T_openLoop, 1));
% 
% 
% %% Closed-loop analysis
% L  = G_siso * K_siso;               % Loop transfer function
% S  = feedback(1, L);                % Sensitivity
% T  = feedback(L, 1);                % Complementary sensitivity
% KS = feedback(K_siso, G_siso);      % Control effort (reference -> pitch angle beta)
% 
% figure;
% margin(L);
% grid on;
% 
% figure;
% pzmap(T);
% grid on;
% 
% figure('Name', 'Loop Shaping Bode Plot');
% bodeplot(L, 'b-', S, 'y--', T, 'r--');
% grid on;
% 
% figure('Name', 'Nyquist Plot');
% nyquist(T);
% grid on;
% 
% cl_poles = pole(T);
% disp('Closed-loop poles:');
% disp(cl_poles);
% 
% Ms = norm(S, inf);
% Mt = norm(T, inf);
% [Gm, Pm, Wcg, Wcp] = margin(L);
% 
% fprintf('--- Robustness & Actuator Metrics ---\n');
% fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
% fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n', Pm, Wcp);
% fprintf('Peak Sensitivity (Ms): %.3f (Target < 2.0)\n', Ms);
% fprintf('Peak Complementary Sensitivity (Mt): %.3f (Target < 1.5)\n', Mt);
% 
% % Cross-over frequency
% fprintf('\n--- Cross-over ---\n');
% w = logspace(-2, 2, 10000);
% [mag, ~] = bode(L, w);
% mag = squeeze(mag);
% 
% target = 1;
% idx = find(mag(1:end-1) >= target & mag(2:end) < target, 1, 'first');
% 
% if ~isempty(idx)
%     wc = interp1(mag(idx:idx+1), w(idx:idx+1), target);
%     fprintf('Cross-over frequency wc = %.4f rad/s\n', wc);
% else
%     disp('No cross-over frequency was found.');
% end
% 
% % Bandwidth
% fprintf('\n--- Bandwidth ---\n');
% [mag, ~] = bode(S, w);
% mag = squeeze(mag);
% 
% target = 1 / sqrt(2);
% idx = find(mag(1:end-1) < target & mag(2:end) >= target, 1, 'first');
% 
% if ~isempty(idx)
%     wB = interp1(mag(idx:idx+1), w(idx:idx+1), target);
%     fprintf('Closed-loop bandwidth wB = %.4f rad/s (<%.4f rad/s)\n', wB, wB_bound);
% else
%     disp('No upward crossing of 0.707 found in the specified frequency range.');
% end
% 
% % Time-domain simulation of the closed loop
% simWind(FWT, K_siso, 'step');