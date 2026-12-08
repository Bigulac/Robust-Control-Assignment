close all
<<<<<<< Updated upstream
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
=======
clear
clc

%% Part 1: SISO Analysis and Control Design
% Load Wind Turbine Model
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

%% Wind Disturbance Rejection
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

%% Part 2: Multi variable Mixed-Sensitivity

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
[K_inf,CL_inf,GAMMA_inf,INFO] = hinfsyn(P,2,2); % H_inf design

% Extract minimal realization
K_inf = minreal(K_inf);
CL_inf = minreal(CL_inf);

disp('Gamma:')
disp(GAMMA_inf)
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


%% Part 3: Fixed Structure Control Design
s = tf('s');
w_freq = logspace(-3,4,2000);

G_ss = ss(data.A, data.B(:,1:2), data.C, data.D(:,1:2));
G_tf = minreal(tf(G_ss));

%% H_inf optimal controller from previous part

K_inf = minreal(K_inf);
dcgain(K_inf)
bode(K_inf)

%% Fixed Structure MIMO controller

nz = 2;   % numerator degree 
np = 3;   % denominator degree 

Roll = tf(1, [0.01 1]);                 % fixed roll-off, pole at 100 rad/s

C11 = tunableTF('C11', nz, np);
C21 = tunableTF('C21', nz, np);

C11 = initFromReduced(C11, K_inf(1,1)*(0.01*s+1), nz, np);
C21 = initFromReduced(C21, K_inf(2,1)*(0.01*s+1), nz, np);

K_struct = [C11*Roll, 0; C21*Roll, 0];

%% Create generalized plant
Wp_con = Wp ;
Wp_con . u = 'v';
Wp_con . y = 'z1 ';

Wu_con = Wu ;
Wu_con . u = 'u';
Wu_con . y = 'z2 ';

G_con = FWT (: ,1:2) ;
G_con . u = 'u';
G_con . y = 'y_nom ';

K_con = K_struct ;
K_con . u = 'v';
K_con . y = 'u';

Sum_con = sumblk ('v = y_nom + w' ,2) ;
P_con_hinf = connect ( G_con , Wp_con , Wu_con , K_con , Sum_con ,{'w'} ,{ 'z1','z2'}) ;

%% Structured controller synthesis
opt = hinfstructOptions ('Display','final','RandomStart',20) ;

[N_struct, GAMMA_str, ~] = hinfstruct ( P_con_hinf , opt ) ;

fprintf('Fixed-structure: gamma = %.4f\n', GAMMA_str);

% Extracting controller values
K_str = [getBlockValue(N_struct,'C11')*Roll, 0; ...
    getBlockValue(N_struct,'C21')*Roll, 0];
K_str = ss(K_str);
fprintf('Fixed-structure controller order = %d\n', order(K_str));

disp('Poles of C11:'); disp(pole(K_str(1,1)).')
disp('Poles of C21:'); disp(pole(K_str(2,1)).')

T_inf = feedback(G_ss*K_inf, eye(2), +1);
T_str = feedback(G_ss*K_str, eye(2), +1);
fprintf('Max Re(pole) closed loop:  H-inf = %.3e,  fixed = %.3e\n', ...
    max(real(pole(T_inf))), max(real(pole(T_str))));

%% Disturbance rejection simulations (same call as for the H-inf design)
simWind(FWT, K_inf, 'step')

simWind(FWT, K_str, 'step')

%% Sensitivity and complementary sensitivity comparison
L_inf = G_ss*K_inf;   
L_str = G_ss*K_str;
S_inf = feedback(eye(2), L_inf, +1);   % (I - GK)^-1
S_str = feedback(eye(2), L_str, +1);
T_inf = feedback(L_inf, eye(2), +1);   % GK (I - GK)^-1
T_str = feedback(L_str, eye(2), +1);
KS_inf = feedback(K_inf, G_ss, +1);    % K (I - GK)^-1
KS_str = feedback(K_str, G_ss, +1);

figure('Name','Sensitivity S');
sigma(S_inf, S_str, inv(Wp), w_freq); grid on
legend('S  full H_\infty','S  fixed structure','1/W_p','Location','best')

figure('Name','Complementary sensitivity T');
sigma(T_inf, T_str, inv(Wu), w_freq); grid on
legend('T  full H_\infty','T  fixed structure','1/W_u','Location','best')

figure('Name','Control sensitivity KS');
sigma(KS_inf, KS_str, inv(Wu), w_freq); grid on
legend('KS  full H_\infty','KS  fixed structure','1/W_u','Location','best')

fprintf('\n%-22s %12s %12s\n', '', 'full H-inf', 'fixed');
fprintf('%-22s %12.3f %12.3f\n', 'gamma',      GAMMA_inf,          GAMMA_str);
fprintf('%-22s %12.3f %12.3f\n', '||S||_inf',  norm(S_inf,inf),    norm(S_str,inf));
fprintf('%-22s %12.3f %12.3f\n', '||T||_inf',  norm(T_inf,inf),    norm(T_str,inf));
fprintf('%-22s %12.3g %12.3g\n', '||KS||_inf', norm(KS_inf,inf),   norm(KS_str,inf));
fprintf('%-22s %12d %12d\n',     'controller order', order(K_inf), order(K_str));

%% Local function: initialize an tunableTF from a reduced model of a K channel
function blk = initFromReduced(blk, Kch, nz, np)
    try
        Kr = balred(ss(Kch), np);
        [n, d] = tfdata(tf(Kr), 'v');
        n = n / d(1);  d = d / d(1);
        n = n(end-nz:end);               % strictly proper: keep nz+1 coefficients
        blk.Numerator.Value   = n;
        blk.Denominator.Value = d;
    catch
        % fall back to the default (random) initialization
    end
end
>>>>>>> Stashed changes
