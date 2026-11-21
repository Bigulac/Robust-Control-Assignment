clear; clc; close all;

data = load("Assignment_Data_SC42145_2026.mat");
FWT = data.FWT;

%% SISO: Blade Pitch Angle to Angular Velocity
A_siso = data.A;
B_siso = data.B(:,1);
C_siso = data.C(1,:);
D_siso = data.D(1,1);

sys = ss(A_siso, B_siso, C_siso, D_siso);
G_tf = tf(sys);
G_siso = -minreal(tf(sys));

figure;
margin(G_siso);
grid on;

figure;
pzmap(G_siso);
grid on;

figure;
step(G_siso);
grid on;
title('Open-Loop Step Response: Blade Pitch Angle to Rotor Speed')

poles = pole(G_siso);
zeros = zero(G_siso);
disp('--- Open-loop poles ---');
disp(poles);
disp('--- Open-loop zeros ---');
disp(zeros)
disp(abs(zeros))

[Gm, Pm, Wcg, Wcp] = margin(G_siso);
disp('--- Margins ---');
fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n\n', Pm, Wcp);

tol = 0.01;
disp('--- Step Response Info ---');
info = stepinfo(G_siso, 'SettlingTimeThreshold', tol);
disp(info)

%% Closed-Loop
s = tf('s');

z_abs = 0.2;
wB_bound = z_abs/2;

% I-action: To eliminate steady-state error and increase loop gain
Ki = 0.2;
K_int = Ki/s;

% Low pass filter: To suppress the effect of high frequent dynamics
tau = 0.1;
K_lp = tau/(s+tau);

% Notch filter: To suppress the effect of high frequent dynamics
w = Wcg;        % Used the frequency for which the phase flips (approximation)  
beta_1 = 0.05;      
beta_2 = 0.2;     
K_notch = (s^2 + 2*beta_1*w*s + w^2) / (s^2 + 2*beta_2*w*s + w^2);

% Lag compensator
tau_1 = 0.3;
tau_2 = 0.1;
K_lag = (tau_2/tau_1)*(s + tau_1)/(s + tau_2);

K_siso = K_int*K_notch;

L = G_siso * K_siso;
S = feedback(1, L);                 % Sensitivity function
T = feedback(L, 1);                 % Complementary sensitivity function
KS = feedback(K_siso, G_siso);      % Control effort (reference -> pitch angle beta)

figure;
margin(L);
grid on;

figure;
pzmap(T);
grid on;

figure('Name', 'Loop Shaping Bode Plot');
bodeplot(L, 'b-', S, 'y--', T, 'r--');
grid on;

figure('Name', 'Nyquist Plot');
nyquist(T);
grid on;

cl_poles = pole(T);
disp('Closed-loop poles:');
disp(cl_poles);

Ms = norm(S, inf);
Mt = norm(T, inf);
[Gm, Pm, Wcg, Wcp] = margin(L);

fprintf('--- Robustness & Actuator Metrics ---\n');
fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n', Pm, Wcp);
fprintf('Peak Sensitivity (Ms): %.3f (Target < 2.0)\n', Ms);
fprintf('Peak Complementary Sensitivity (Mt): %.3f (Target < 1.5)\n', Mt);

fprintf('\n--- Cross-over ---\n');
w = logspace(-2, 2, 10000);
[mag, ~] = bode(L, w);
mag = squeeze(mag); 

% Find the first downward crossing of 0
target = 1;
idx = find(mag(1:end-1) >= target & mag(2:end) < target, 1, 'first');

if ~isempty(idx)
    % Linearly interpolate between the two surrounding points for accuracy
    wc = interp1(mag(idx:idx+1), w(idx:idx+1), target);
    fprintf('Cross-over frequency wc = %.4f rad/s\n', wc);
else
    disp('No cross-over frequency was found.');
end

fprintf('\n--- Bandwidth ---\n');
w = logspace(-2, 2, 10000);
[mag, ~] = bode(S, w);
mag = squeeze(mag);

% Find the first upward crossing of 1/sqrt(2)
target = 1 / sqrt(2);
idx = find(mag(1:end-1) < target & mag(2:end) >= target, 1, 'first');

if ~isempty(idx)
    % Linearly interpolate between the two surrounding points for accuracy
    wB = interp1(mag(idx:idx+1), w(idx:idx+1), target);
    fprintf('Closed-loop bandwidth wB = %.4f rad/s (<%.4f rad/s)\n', wB, wB_bound);
else
    disp('No upward crossing of 0.707 found in the specified frequency range.');
end

simWind(FWT, K_siso, 'step');
