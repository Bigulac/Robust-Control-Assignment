clear; clc; close all;

data = load("Assignment_Data_SC42145_2026.mat");
FWT = data.FWT;

G_mimo = minreal(tf(FWT(1:2,1:2)));

w1 = 0;
w2 = 0.3 * 2 * pi;

rga1 = G_mimo.*(G_mimo^1)';
disp(rga1)

rga2 = G_mimo.*(G_mimo^1)';
disp(rga2)

disp('--- Mimo Poles ---')
disp(pole(G_mimo))

disp('--- Mimo Zeros ---')
disp(zero(G_mimo))