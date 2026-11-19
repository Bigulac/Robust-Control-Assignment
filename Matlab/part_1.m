close all
clc
clear

s = tf('s');

data = load("C:\Users\Bingulac\Documents\Штудиум\Delft Master\1 - Q2\Robust Control\Assignment\Assignment_Data_SC42145_2026.mat");
G_ss = data.FWT;
G_tf = minreal(tf(G_ss));

% figure(1)
% bode(G_tf)
% 
% figure(2)
% legend()
% pzplot(G_tf)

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

G_copmensate = 1 / (s - zeros_siso(3)) + 1 / (s - zeros_siso(4));
G_inv = inv(G_siso_tf);
G_integ = 1 / s;


K = G_integ;

K1 = tf(0);

%% Plotting wind disturbances
clc
figure(10)
simWind(G_ss, K1, 'step')

figure(11)
simWind(G_ss, K, 'step')


%% Closed-loop response analysis
T_openLoop = minreal(G_siso_tf * K);
T_closedLoop = minreal(feedback(T_openLoop, 1));