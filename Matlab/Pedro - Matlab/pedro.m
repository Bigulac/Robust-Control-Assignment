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

p = pole(G_siso);
z = zero(G_siso);
rhp_zeros = z(real(z) > 0);

disp('--- Open-loop poles ---');
disp(p);
disp('--- Open-loop zeros ---');
disp(z)

if ~isempty(rhp_zeros)
    [z0_mag, idx] = min(abs(rhp_zeros));
    wB_bound = z0_mag / 2;
    z0 = rhp_zeros(idx);
    zeta_z = -real(z0) / z0_mag; 
    wd_z = abs(imag(z0)); 

    fprintf('--- RHP Zero Analysis ---\n');
    fprintf('RHP zero location: %.4f +/- %.4fi rad/s\n', real(z0), abs(imag(z0)));
    fprintf('Natural frequency (wn): %.4f rad/s\n', z0_mag);
    fprintf('Damped frequency (wd): %.4f rad/s\n', wd_z);
    fprintf('Damping ratio (zeta): %.4f\n', zeta_z);
    fprintf('Max recommended bandwidth (wc < |z0|/2): %.4f rad/s\n\n', wB_bound);
end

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

% I-action: To eliminate steady-state error and increase loop gain
Ki = 0.5;
K_int = Ki/s;

L0 = G_siso*(K_int);
[~,~,Wcg0,~] = margin(L0);

% Notch filter: To suppress the effect of high frequent dynamics
wc = Wcg0;        % Used the cross-over frequency (close to 0.2 rad/s) 
beta_1 = 0.02;      
beta_2 = 0.2;     
K_notch = (s^2 + 2*beta_1*wc*s + wc^2) / (s^2 + 2*beta_2*wc*s + wc^2);

% Lag compensator: maximize phase margin, reduce overshoot and improve settling time
wz = 1*wc;
wp = 0.7*wc;
K_lag = ((1/wz)*s + 1) / ((1/wp)*s + 1);

K_siso = K_int*K_notch*K_lag;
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
nyquist(L);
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

%% Exercise 4
Gd_ol = minreal(FWT(1,3));

Gd_cl = minreal(Gd_ol * S);

figure('Name', 'Wind Disturbance Rejection (Open-Loop vs. Closed-Loop)');
bodemag(Gd_cl, 'b-', Gd_ol, 'r--');
grid on;
legend('Closed-Loop', 'Open-Loop', 'Location', 'best');
title('Wind Disturbance Transfer Function: V \rightarrow \omega_r');