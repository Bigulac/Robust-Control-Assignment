close all
clc
clear

%% Multi variable Mixed-Sensitivity

s = tf('s');
w_freq = logspace(-3,2,2000);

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
[K_inf,CL_inf,GAMMA,INFO] = hinfsyn(P,2,2); % H_inf design

% Extract minimal realization
K_inf = minreal(K_inf);
CL_inf = minreal(CL_inf);

disp('Gamma:')
disp(GAMMA)
fprintf('States: generalized plant = %d, controller = %d\n', order(P), order(K_inf));


%% Internal stability of closed loop

figure('Name','Zero-pole map of Generalized plant')
pzplot(CL_inf)

L = minreal((G_ss*K_inf));

L11 = minreal(tf(L(1,1)));
L12 = minreal(tf(L(1,2)));
L21 = minreal(tf(L(2,1)));
L22 = minreal(tf(L(2,2)));

det_L = minreal((1 - L11)*(1 - L22) - L12*L21);

n_rhp = sum(real(pole(L)) > 1e-9); % open-loop RHP poles


figure('Name','Generalized Nyquist plot')
np = nyquistplot(det_L, w_freq);
title(sprintf('Encirclements of origin must equal open-loop RHP poles (= %d)', n_rhp))
np.ShowNegativeFrequencies='off';

%% Simulations and performance analysis

simWind(FWT, K_inf, 'step')

fprintf('States in G_ss: %d\n', order(G_ss));
fprintf('States in G_tf: %d\n', order(G_tf));
fprintf('States in Wp: %d\n', order(Wp));
fprintf('States in Wu: %d\n', order(Wu));
fprintf('States in P: %d\n', order(P));
fprintf('States in K: %d\n', order(K_inf));

