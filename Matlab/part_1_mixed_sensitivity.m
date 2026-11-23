close all
clc
clear

%% Multi variable Mixed-Sensitivity

s = tf('s');

data = load("Assignment_Data_SC42145_2026.mat");
G_ss = ss(data.A, data.B(:,1:2), data.C, data.D(:,1:2));
G_tf = minreal(tf(G_ss));

G_tf_0 = freqresp(G_tf,0);
RGA_G0 = G_tf_0 .* inv(G_tf_0).'

omega_1 = 0.3 * 2 * pi;

G_tf_1 = freqresp(G_tf,omega_1);
RGA_G1 = G_tf_1 .* inv(G_tf_1).'

%% Poles and zeros

zeros = tzero(G_tf)
poles = pole(G_tf)

figure('Name','Zero-pole map')
pzplot(G_tf)
grid on

%% Wp computation

wB1 = 0.3 * 2*pi; % desired closed-loop bandwidth
wB2 = 0.3 * 2*pi; % desired closed-loop bandwidth
A = 1e-4; % desired disturbance attenuation inside bandwidth
M = 2.6 ; % desired bound on hinfnorm(S)

%Sensitivity weight
Wp=[(s/M+wB1)/(s+wB1*A) 0; 0 0.1]; 
% Control weight
Wu=[0.01, 0; 0 ,(6*1e-3 * s^2 + 7*1e-4 *s + 5*1e-5)/(s^2 + 14*1e-4 *s + 1e-6)]; 

%% Mixed-sensitivity generalized Controller

systemnames ='G_tf Wp Wu'; % Define systems
inputvar ='[w(2); u(2)]'; % Input generalized plant
input_to_G_tf= '[u]';
input_to_Wu= '[u]';
input_to_Wp= '[w+G_tf]';
outputvar= '[Wp; Wu; G_tf+w]'; % Output generalized plant
sysoutname='P';
sysic;
[K2,CL2,GAM2,INFO2] = hinfsyn(P,2,2); % Hinf design