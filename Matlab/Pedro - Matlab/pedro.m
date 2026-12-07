clear; clc; close all;

%% Load Wind Turbine Model
data = load("Assignment_Data_SC42145_2026.mat");
FWT = data.FWT;

%% SISO: Blade Pitch to Generator Speed
% Extract the SISO state-space model.
A_siso = data.A;
B_siso = data.B(:,1);
C_siso = data.C(1,:);
D_siso = data.D(1,1);

% Convert to transfer function and correct the sign.
sys = ss(A_siso, B_siso, C_siso, D_siso);
G_tf = tf(sys);
G_siso = -minreal(tf(sys));

%% Open-Loop Analysis
% Plot the open-loop frequency response.
figure;
margin(G_siso);
grid on;

% Plot the open-loop poles and zeros.
figure;
pzmap(G_siso);
grid on;

% Plot the open-loop step response.
figure;
step(G_siso);
grid on;
title('Open-Loop Unit Step Response: Blade Pitch Angle to Rotor Speed');

% Calculate the open-loop poles and zeros.
p = pole(G_siso);
z = zero(G_siso);

% Find the right-half-plane (RHP) zeros.
rhp_zeros = z(real(z) > 0);

% Display the poles and their damping properties.
disp('--- Open-loop poles ---');
disp(p);

[wn, zeta, p] = damp(G_siso);

for k = 1:length(p)
    fprintf('Pole: %14.8f %+14.8fi | zeta: %.8f | wn: %.8f rad/s\n', ...
            real(p(k)), imag(p(k)), zeta(k), wn(k));
end

wn = abs(min(wn));

% Display the zeros.
disp('--- Open-loop zeros ---');
disp(z);

%% RHP Zero Analysis
% Estimate the bandwidth limit based on the closest RHP zero.
% A useful rule of thumb is wc < |z0|/2.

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

%% Open-Loop Stability Margins
% Wcg: Phase crossover frequency (gain margin).
% Wcp: Gain crossover frequency (phase margin).

[Gm, Pm, Wcg, Wcp] = margin(G_siso);

disp('--- Margins ---');
fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n\n', Pm, Wcp);

%% Open-Loop Step Response
% Calculate settling time using the assignment tolerance of +/-0.01 rad/s.

tol = 0.01;

disp('--- Step Response Info ---');
info = stepinfo(G_siso, 'SettlingTimeThreshold', tol);
disp(info);


%% CLOSED-LOOP CONTROLLER DESIGN

s = tf('s');

%% Integral Controller
% Integral action increases low-frequency gain and removes
% steady-state error for constant disturbances.

Ki = 0.48;
K_int = Ki/s;

% Find the phase crossover frequency with integral action.
L0 = G_siso * K_int;
[~,~,Wcg0,~] = margin(L0);

%% Notch Filter
% Attenuate the frequency region around the selected resonance.

w = Wcg0;
zeta_z = 0.01;
zeta_p = 0.2;

K_notch = (s^2 + 2*zeta_z*w*s + w^2) / ...
          (s^2 + 2*zeta_p*w*s + w^2);

%% Lag Compensator
% Adjust the low-frequency gain and frequency response.

wz = Wcg0;
wp = 0.7*Wcg0;

K_lag = ((1/wz)*s + 1) / ((1/wp)*s + 1);

%% Complete Controller
% Combine the three controller elements.

K_siso = K_int * K_notch * K_lag;

% Calculate the open-loop transfer function.
L = G_siso * K_siso;

%% Closed-Loop Transfer Functions
% S: Sensitivity function.
% T: Complementary sensitivity function.
% KS: Reference-to-control transfer function.

S = feedback(1, L);
T = feedback(L, 1);
KS = feedback(K_siso, G_siso);

% Check the closed-loop poles.
cl_poles = pole(T);

disp('Closed-loop poles:');
disp(cl_poles);

%% Wind Disturbance Simulation
% Simulate the response to a step wind disturbance.

simWind(FWT, K_siso, 'step');

%% Robustness Metrics
% Calculate peak sensitivity and complementary sensitivity.

Ms = norm(S, inf);
Mt = norm(T, inf);

% Calculate gain and phase margins.
[Gm, Pm, Wcg, Wcp] = margin(L);

fprintf('\n--- Robustness & Actuator Metrics ---\n');
fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n', Pm, Wcp);
fprintf('Peak Sensitivity (Ms): %.3f (Target < 2.0)\n', Ms);
fprintf('Peak Complementary Sensitivity (Mt): %.3f (Target < 1.5)\n', Mt);

%% Gain Crossover Frequency
% Find the frequency where the open-loop gain crosses 0 dB.

w = logspace(-3, 4, 2000);
[mag, ~] = bode(L, w);
mag = squeeze(mag);

% Find the first downward crossing of unity gain.
target = 1;
idx = find(mag(1:end-1) >= target & mag(2:end) < target, 1, 'first');

if ~isempty(idx)
    % Interpolate to estimate the crossover frequency.
    wc = interp1(mag(idx:idx+1), w(idx:idx+1), target);
    fprintf('\n--- Cross-over ---\n');
    fprintf('Cross-over frequency wc = %.4f rad/s\n', wc);
else
    disp('No cross-over frequency was found.');
end

%% Closed-Loop Bandwidth
% Find the frequency where the sensitivity magnitude crosses -3 dB.

w = logspace(-3, 4, 2000);
[mag, ~] = bode(S, w);
mag = squeeze(mag);

% Find the first upward crossing of 1/sqrt(2).
target = 1 / sqrt(2);
idx = find(mag(1:end-1) < target & mag(2:end) >= target, 1, 'first');

if ~isempty(idx)
    % Interpolate to estimate the bandwidth.
    wB = interp1(mag(idx:idx+1), w(idx:idx+1), target);

    fprintf('\n--- Bandwidth ---\n');
    fprintf('Closed-loop bandwidth wB = %.4f rad/s (<%.4f rad/s)\n', wB, wB_bound);
else
    disp('No upward crossing of 0.707 found in the specified frequency range.');
end

%% Plots

% Open-loop stability margins.
figure;
margin(L);
grid on;

% Closed-loop poles and zeros.
figure;
pzmap(T);
grid on;

% Closed-loop step response.
figure;
step(T);
grid on;
title('Closed-Loop Unit Step Response: Blade Pitch Angle to Rotor Speed');

% Compare L, S and T in the frequency domain.
figure('Name', 'Loop Shaping Bode Plot');
bode(L, 'b-', S, 'm--', T, 'r--');
legend('L','S','T');
grid on;

% Nyquist stability plot.
figure('Name', 'Nyquist Plot');
nyquist(L);
grid on;

%% Exercise 4: Wind Disturbance Rejection
% Open-loop transfer function from wind disturbance to rotor speed.
Gd_ol = minreal(FWT(1,3));

% Closed-loop disturbance response.
Gd_cl = minreal(Gd_ol * S);

% Compare open-loop and closed-loop disturbance responses.
figure('Name', 'Wind Disturbance Rejection (Open-Loop vs. Closed-Loop)');
bodemag(Gd_cl, 'b-', Gd_ol, 'r--');
grid on;
legend('Closed-Loop', 'Open-Loop', 'Location', 'best');
title('Wind Disturbance Transfer Function: V \rightarrow \omega_r');
