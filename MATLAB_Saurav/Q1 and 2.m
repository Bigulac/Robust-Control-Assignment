close all;
clc;
clear;

%% 1. Load Plant Model & Extract SISO Channel
data = load("C:\Users\user\OneDrive\TU Delft Coursework\Year 1\Q2\Robust Control\Assignment_1\Assignment_Data_SC42145_2026.mat");
G_ss = data.FWT;
G_tf = minreal(tf(G_ss));

%% SISO TF from blade pitch (beta) to rotor speed (omega)
A_siso = G_ss.A;
B_siso = G_ss.B(:, 1);
C_siso = G_ss.C(1, :);
D_siso = G_ss.D(1, 1);

G_siso = ss(A_siso, B_siso, C_siso, D_siso);
G_siso_tf = -minreal(tf(G_siso));

%% 2. RHP Zero Analysis (Corrected for Complex Pairs)
z = zero(G_siso_tf);
rhp_zeros = z(real(z) > 0);

if ~isempty(rhp_zeros)
    [z0_mag, idx] = min(abs(rhp_zeros));
    fprintf('--- RHP Zero Analysis ---\n');
    fprintf('RHP zero at: %.4f + %.4fi rad/s (Magnitude: %.4f rad/s)\n', ...
        real(rhp_zeros(idx)), imag(rhp_zeros(idx)), z0_mag);
    fprintf('Max recommended bandwidth (wc < |z0|/2): %.4f rad/s\n\n', z0_mag / 2);
end

%% 3. SISO Controller Synthesis & Optimization
s = tf('s');

% 1. Pure integrator for zero steady-state tracking error
K_int = 1 / s;

% 2. Automatically detect and notch out the lightly damped platform pitch mode
p = pole(G_siso_tf);
complex_p = p(imag(p) > 0.05 & imag(p) < 1.0); 

if ~isempty(complex_p)
    [~, idx] = min(abs(real(complex_p)) ./ abs(complex_p)); 
    p_plat = complex_p(idx);
    wn = abs(p_plat);
    zeta_z = abs(real(p_plat)) / wn; 
    zeta_p = 0.7;                    
    K_notch = (s^2 + 2*zeta_z*wn*s + wn^2) / (s^2 + 2*zeta_p*wn*s + wn^2);
    fprintf('Notch filter applied at platform mode wn = %.4f rad/s (zeta = %.4f)\n\n', wn, zeta_z);
else
    K_notch = 1;
end

% 3. Lead compensator grid search
wc_grid = 0.12:0.01:0.35;
alpha_grid = [0.08, 0.10, 0.15, 0.20];

best_ts = inf;
best_wc = 0.15;
best_alpha = 0.10;

% Temporarily suppress instability warnings during grid search optimization
warnState = warning('off', 'control:margin:UnstableSystem');

for wc_test = wc_grid
    for a_test = alpha_grid
        T_lead = 1 / (wc_test * sqrt(a_test));
        K_lead = (T_lead * s + 1) / (a_test * T_lead * s + 1);
        
        K_raw = K_int * K_lead * K_notch;
        [mag, ~] = bode(G_siso_tf * K_raw, wc_test);
        K_try = (1 / mag) * K_raw;
        
        T_try = feedback(G_siso_tf * K_try, 1);
        [~, pm] = margin(G_siso_tf * K_try);
        
        if isstable(T_try) && pm >= 45
            m = stepinfo(T_try);
            if m.SettlingTime < best_ts
                best_ts = m.SettlingTime;
                best_wc = wc_test;
                best_alpha = a_test;
            end
        end
    end
end
warning(warnState); % Restore warning state

%% 4. Construct Final Optimal Controller
wc = best_wc;
alpha = best_alpha;
T_lead = 1 / (wc * sqrt(alpha));
K_lead = (T_lead * s + 1) / (alpha * T_lead * s + 1);

K_raw = K_int * K_lead * K_notch;
[mag, ~] = bode(G_siso_tf * K_raw, wc);
K_siso = (1 / mag) * K_raw;

T_cl = feedback(G_siso_tf * K_siso, 1);


%% 5. Verification & Closed-Loop Metrics

% Simulate unit step response
t_sim = 0:0.1:1500;
[y, t] = step(T_cl, t_sim);
y = squeeze(y);

% Final value and steady-state error
final_value = dcgain(T_cl);
final_step_error = 1 - y(end);
dc_error = 1 - final_value;

% Assignment settling requirement: +/- 0.01 rad/s
tolerance = 0.01;

% Find samples outside the acceptable band
outside_band = find(abs(y - final_value) > tolerance);

if isempty(outside_band)
    settling_time = 0;

elseif outside_band(end) == length(t)
    settling_time = NaN;

else
    settling_time = t(outside_band(end) + 1);
end

% Standard step response metrics (overshoot only)
step_metrics = stepinfo(T_cl);

fprintf('--- Optimal Controller Parameters ---\n');
fprintf('Best wc: %.2f rad/s | Best alpha: %.2f\n', wc, alpha);
fprintf('Settling Time (+/- 0.01 rad/s): %.2f s\n', settling_time);
fprintf('Overshoot (%%): %.2f %%\n', step_metrics.Overshoot);
fprintf('Final Step Value (at t = %.1f s): %.6f\n', t(end), y(end));
fprintf('Final Step Response Error: %.6f\n', final_step_error);
fprintf('Analytical Steady-State Error (t -> inf): %.6f\n\n', dc_error);


%% 6. Robustness & Actuator Effort Evaluation
L = G_siso_tf * K_siso;
S = feedback(1, L);                 % Sensitivity function
T = feedback(L, 1);                 % Complementary sensitivity function
KS = feedback(K_siso, G_siso_tf);    % Control effort (reference -> pitch angle beta)

Ms = norm(S, inf);
Mt = norm(T, inf);
[Gm, Pm, Wcg, Wcp] = margin(L);

fprintf('--- Robustness & Actuator Metrics ---\n');
fprintf('Gain Margin: %.2f dB (at %.3f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('Phase Margin: %.2f deg (at %.3f rad/s)\n', Pm, Wcp);
fprintf('Peak Sensitivity (Ms): %.3f (Target < 2.0)\n', Ms);
fprintf('Peak Complementary Sensitivity (Mt): %.3f (Target < 1.5)\n', Mt);

[u_pitch, t_u] = step(KS);
pitch_rate = gradient(u_pitch, t_u);
fprintf('Max Blade Pitch Angle (for unit step): %.2f deg\n', max(abs(u_pitch)));
fprintf('Max Blade Pitch Rate (for unit step): %.2f deg/s\n\n', max(abs(pitch_rate)));

%% 7. Unified Multi-Tab Figure Dashboard (Matching All Reference Code Plots)
mainFig = figure('Name', 'Full Control System Analysis Dashboard', 'Position', [50, 50, 1100, 750]);
tg = uitabgroup(mainFig);

% --- Tab 1: Full Plant Bode (Ref Fig 1) ---
tab1 = uitab(tg, 'Title', '1. Plant Bode');
ax1 = axes('Parent', tab1);
bode(ax1, G_tf);
grid(ax1, 'on');
title(ax1, 'Full Plant Bode Plot (G\_tf)');

% --- Tab 2: Full Plant Pole-Zero Map (Ref Fig 2) ---
tab2 = uitab(tg, 'Title', '2. Plant PZMap');
ax2 = axes('Parent', tab2);
pzplot(ax2, G_tf);
grid(ax2, 'on');
title(ax2, 'Full Plant Pole-Zero Map');

% --- Tab 3: SISO Channel Bode (Ref Fig 3) ---
tab3 = uitab(tg, 'Title', '3. SISO Bode');
ax3 = axes('Parent', tab3);
bode(ax3, G_siso_tf);
grid(ax3, 'on');
title(ax3, 'SISO TF Bode (\beta \rightarrow \omega)');

% --- Tab 4: SISO Channel Pole-Zero Map (Ref Fig 4) ---
tab4 = uitab(tg, 'Title', '4. SISO PZMap');
ax4 = axes('Parent', tab4);
pzmap(ax4, G_siso_tf);
grid(ax4, 'on');
title(ax4, 'SISO Pole-Zero Map');

% --- Tab 5: Open-Loop Step Response (Ref Fig 5) ---
tab5 = uitab(tg, 'Title', '5. Open-Loop Step');
ax5 = axes('Parent', tab5);
step(ax5, G_siso_tf);
grid(ax5, 'on');
title(ax5, 'Open-Loop Step Response: Blade Pitch Angle to Rotor Speed');

% --- Tab 6: Closed-Loop Margins (Ref Fig 6) ---
tab6 = uitab(tg, 'Title', '6. Loop Margins');
ax6 = axes('Parent', tab6);
margin(ax6, L);
grid(ax6, 'on');
title(ax6, 'Compensated Loop Margin Analysis');

% --- Tab 7: Closed-Loop Step Response (Ref Fig 7) ---
tab7 = uitab(tg, 'Title', '7. Closed-Loop Step');
ax7 = axes('Parent', tab7);
step(ax7, T_cl);
grid(ax7, 'on');
title(ax7, sprintf('Closed-Loop Step Response (\\omega_c = %.2f rad/s, \\alpha = %.2f)', wc, alpha));

% --- Tab 8: Gang of Four (Ref Fig 8) ---
tab8 = uitab(tg, 'Title', '8. Gang of Four');
ax8 = axes('Parent', tab8);
bodemag(ax8, S, 'b', T, 'r', KS, 'g');
legend(ax8, 'Sensitivity S', 'Comp. Sensitivity T', 'Control Effort KS', 'Location', 'best');
grid(ax8, 'on');
title(ax8, 'Closed-Loop Gang of Four Transfer Functions');

% --- Tab 9: Actuator Effort & Rate (Ref Fig 9) ---
tab9 = uitab(tg, 'Title', '9. Actuator Effort');
ax_act1 = subplot(2,1,1, 'Parent', tab9);
plot(ax_act1, t_u, u_pitch, 'LineWidth', 1.5);
ylabel(ax_act1, 'Pitch Angle \beta (deg)');
title(ax_act1, 'Blade Pitch Actuator Effort (Unit Step Reference)');
grid(ax_act1, 'on');

ax_act2 = subplot(2,1,2, 'Parent', tab9);
plot(ax_act2, t_u, pitch_rate, 'LineWidth', 1.5);
ylabel(ax_act2, 'Pitch Rate (deg/s)');
xlabel(ax_act2, 'Time (s)');
grid(ax_act2, 'on');


%% 10. Controller Verification Against Assignment Requirements

fprintf('\n========================================\n');
fprintf('       CONTROLLER VERIFICATION\n');
fprintf('========================================\n');

%% A. Closed-loop stability

fprintf('\n--- A. CLOSED-LOOP STABILITY ---\n');

closed_loop_stable = isstable(T_cl);

if closed_loop_stable
    fprintf('PASS: Closed-loop system is STABLE.\n');
else
    fprintf('FAIL: Closed-loop system is UNSTABLE.\n');
end

% Display closed-loop poles
cl_poles = pole(T_cl);

fprintf('\nClosed-loop poles:\n');
disp(cl_poles);

fprintf('Maximum real part of poles: %.6f\n', max(real(cl_poles)));

% Plot closed-loop pole-zero map
figure('Name','Closed-Loop Stability');
pzmap(T_cl);
grid on;
title('Closed-Loop Pole-Zero Map');

%% B. Phase margin

fprintf('\n--- B. PHASE MARGIN ---\n');

[Gm_check, Pm_check, Wcg_check, Wcp_check] = margin(L);

fprintf('Phase Margin: %.2f degrees\n', Pm_check);
fprintf('Gain Margin: %.2f dB\n', 20*log10(Gm_check));
fprintf('Gain crossover frequency: %.4f rad/s\n', Wcp_check);

if Pm_check >= 45
    fprintf('PASS: Phase margin is at least 45 degrees.\n');
else
    fprintf('FAIL: Phase margin is below 45 degrees.\n');
end

%% C. settling time requirement (+/- 0.01 rad/s)

fprintf('\n--- C. SETTLING REQUIREMENT ---\n');

% Simulate a unit step response
t_check = 0:0.1:1500;
[y_check, t_check] = step(T_cl, t_check);
y_check = squeeze(y_check);

% Theoretical final value
y_final_check = dcgain(T_cl);

% Assignment tolerance
tolerance = 0.01;

% Find samples outside the acceptable band
outside_band = find(abs(y_check - y_final_check) > tolerance);

if isempty(outside_band)

    Ts_assignment = 0;

elseif outside_band(end) == length(t_check)

    Ts_assignment = NaN;

else

    Ts_assignment = t_check(outside_band(end) + 1);

end

fprintf('Final value: %.6f rad/s\n', y_final_check);
fprintf('Acceptable range: %.6f to %.6f rad/s\n', ...
    y_final_check - tolerance, y_final_check + tolerance);

if isnan(Ts_assignment)
    fprintf('FAIL: Response did not settle within simulation time.\n');
else
    fprintf('Settling time (absolute +/- 0.01): %.2f seconds\n', ...
        Ts_assignment);
end

%% Plot response with assignment tolerance

figure('Name','Assignment Settling Requirement');

plot(t_check, y_check, 'b', 'LineWidth', 1.5);
hold on;

yline(y_final_check, 'k--', 'Final value');
yline(y_final_check + tolerance, 'r--', 'Upper tolerance');
yline(y_final_check - tolerance, 'r--', 'Lower tolerance');

grid on;
xlabel('Time (seconds)');
ylabel('Generator speed response (rad/s)');
title('Closed-Loop Response: Assignment Settling Requirement');

legend('Response', 'Final value', ...
    'Upper tolerance', 'Lower tolerance', ...
    'Location', 'best');

%% D. Overall verification summary

fprintf('\n========================================\n');
fprintf('          FINAL VERIFICATION\n');
fprintf('========================================\n');

fprintf('Closed-loop stability: %s\n', ...
    string(closed_loop_stable));

fprintf('Phase margin >= 45 degrees: %s\n', ...
    string(Pm_check >= 45));

fprintf('Settling time (±0.01 rad/s): %.2f seconds\n', ...
    Ts_assignment);

fprintf('========================================\n');
