close all
clc
clear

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

figure(5)
step(G_siso_tf)
grid on
title('Step Response: Blade Pitch Angle to Rotor Speed')