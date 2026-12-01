%close all
clc
clear

%% Multi variable Mixed-Sensitivity

s = tf('s');
w_freq = logspace(-3,4,2000);

data = load("Assignment_Data_SC42145_2026.mat");
FWT = data.FWT;
G_ss = ss(data.A, data.B(:,1:2), data.C, data.D(:,1:2));
G_tf = minreal(tf(G_ss));
% 
% G_tf_0 = freqresp(G_tf,0);
% RGA_G0 = G_tf_0 .* inv(G_tf_0).';

G_ss_0 = freqresp(G_ss,0);
RGA_G0 = G_ss_0 .* inv(G_ss_0).';

omega_1 = 0.3 * 2 * pi;

G_ss_1 = freqresp(G_ss,omega_1);
RGA_G1 = G_ss_1 .* inv(G_ss_1).';

disp('RGA at w = 0:')
disp(RGA_G0)
disp('RGA at w = 0.3 Hz:')
disp(RGA_G1)

%% MIMO poles and zeros

mimo_zeros = tzero(G_ss);
mimo_poles = pole(G_ss);

disp('MIMO zeros:')
disp(mimo_zeros)
disp('MIMO poles')
disp(mimo_poles)

figure('Name','Zero-pole map')
pzplot(G_ss)
grid on

%% Wp computation

wB1 = 0.3 * 2*pi; % desired closed-loop bandwidth
A = 1e-4; % desired disturbance attenuation inside bandwidth
M = 2.6 ; % desired bound on hinfnorm(S)

%Sensitivity weight
Wp=[(s/M+wB1)/(s+wB1*A) 0; 0 0.1]; 

% Control weight
Wu=[0.01, 0; 0 ,(6e-3 * s^2 + 7e-4 *s + 5e-5)/(s^2 + 14e-4 *s + 1e-6)]; 

%% Mixed-sensitivity generalized Controller

systemnames ='G_ss Wp Wu'; % Systems inside generalized plant
inputvar ='[w(2); u(2)]'; % Input generalized plant
input_to_G_ss= '[u]';
input_to_Wu= '[u]';
input_to_Wp= '[w+G_ss]';
outputvar= '[Wp; Wu; G_ss+w]'; % Output generalized plant
sysoutname='P';
sysic;
[K_inf,CL_inf,GAMMA,INFO] = hinfsyn(P,2,2); % Hinf design

% Extract minimal realization
K_inf = minreal(K_inf);
CL_inf = minreal(CL_inf);

disp('Gamma:')
disp(GAMMA)
fprintf('States: generalized plant = %d, controller = %d\n', order(P), order(K_inf));


%% Internal stability of closed loop

figure('Name','Zero-pole map of Generalized plant')
pzplot(CL_inf)

L = minreal(G_ss*K_inf);
n_rhp = sum(real(pole(L)) > 1e-9); % open-loop RHP poles
L_freq = freqresp(L, w_freq);
d = zeros(size(w_freq));
for k = 1:numel(w_freq)
    d(k) = det(eye(2) - L_freq(:,:,k));
end
figure('Name','Generalized Nyquist plot')
plot(real(d), imag(d), 'b', real(d), -imag(d), 'b--'); hold on
plot(0, 0, 'r+', 'MarkerSize', 10); grid on
xlabel('Re det(I-L)'); ylabel('Im det(I-L)')
title(sprintf('Encirclements of origin must equal open-loop RHP poles (= %d)', n_rhp))

%% Weight check: S, KS vs. inverse weights
S  = feedback(eye(2), L, +1);          % (I - GK)^-1
KS = feedback(K_inf, G_ss, +1);           % K (I - GK)^-1
figure('Name','Sensitivity vs 1/Wp'); sigma(S, inv(Wp)); grid on
legend('S','1/W_p')
figure('Name','Control sensitivity vs 1/Wu'); sigma(KS, inv(Wu)); grid on
legend('KS','1/W_u')


%% Simulations and performance analysis

figure('Name','Simulation of wind disturbance')
simWind(FWT, K_inf, 'step')

fprintf('States in G_ss: %d\n', order(G_ss));
fprintf('States in G_tf: %d\n', order(G_tf));
fprintf('States in Wp: %d\n', order(Wp));
fprintf('States in Wu: %d\n', order(Wu));
fprintf('States in P: %d\n', order(P));
fprintf('States in K: %d\n', order(K_inf));

K_inf = tf(K_inf)
