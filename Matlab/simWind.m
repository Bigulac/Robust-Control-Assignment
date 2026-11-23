function [] = simWind(FWT, K, type)
% SIMWIND Returns the time response plot of the given FWT in closed-loop
% with a synthesised cotroller K and a step or white noise disturbance on 
% the wind channel.
%
% Input arguments
% ---------------
% FWT   : provided FWT state-space.
% K     : closed-loop controller of choice (may be SISO or MIMO).
% type  : 'step' for simulating the step response or 'wn' for white noise.
%==========================================================================

if size(K,1) == 1 % adapt if SISO
    K = blkdiag(K,0);
end

G = FWT(:,1:2);

% Contstruct CL for simulation
G_sim    = G;
G_sim.u  = 'u';
G_sim.y  = 'y_plant';
 
K_sim    = K;
K_sim.u  = 'y_meas';
K_sim.y  = 'u';

Gd_sim   = FWT(:,3);
Gd_sim.u = 'V';
Gd_sim.y = 'y_dist';

Sum_sim = sumblk('y_meas = y_plant + y_dist', 2);
P_sim   = connect(G_sim,K_sim,Gd_sim,Sum_sim,{'V'},{'y_meas','u'});

P_sim.InputName  = {'V (m/s)'};
P_sim.OutputName = [G.OutputName; G.InputName];

switch type
    case 'step'
        figure;
        step(P_sim)
        grid on
        title('Disturbance rejection: Step response')

        [y,t] = step(P_sim);

        % Absolute band of +-0.01 rad/s on the generator speed (output 1)
        tol = 0.01;
        y_w = y(:,1,1);
        y_z = y(:,2,1);    

        % Built-in stepinfo for all channels
        S_w = stepinfo(y_w, t);
        S_z = stepinfo(y_z, t);
        S_beta = stepinfo(u_beta, t);
        S_tau = stepinfo(u_tau, t);

        % Absolute band of +-0.01 rad/s on the generator speed
        tol = 0.01;
        k = find(abs(y_w) > tol, 1, 'last');
        if isempty(k)
            ts = 0;
        elseif k == numel(t)
            ts = Inf;
        else
            ts = t(k+1);
        end

        % 3. Actuator rates
        beta_rate = max(abs(gradient(u_beta, t)));
        tau_rate  = max(abs(gradient(u_tau, t)));

        % Print summary
        fprintf('\n================ Disturbance Step Response ================\n');
        fprintf('--- Rotor/Generator Speed (omega_r) ---\n');
        fprintf('  Peak deviation, |omega_r|: %.4f rad/s (at t = %.2f s)\n', S_w.Peak, S_w.PeakTime);
        fprintf('  Overshoot: %.2f %%\n', S_w.Overshoot);
        fprintf('  Undershoot: %.2f %%\n', S_w.Undershoot);
        fprintf('  Settling time (+/-%.2f rad/s): %.2f s\n', tol, ts);
        fprintf('  Steady-state offset: %.4e rad/s\n', y_w(end));

        fprintf('--- Tower Deflection (z) ---\n');
        fprintf('  Peak deflection, |z|: %.4f m (at t = %.2f s)\n', S_z.Peak, S_z.PeakTime);
        fprintf('  Overshoot: %.2f %%\n', S_z.Overshoot);
        fprintf('  Undershoot: %.2f %%\n', S_z.Undershoot);
        fprintf('  Rise time: %.2f s\n', S_z.RiseTime);
        fprintf('  Settling time (2%%): %.2f s\n', S_z.SettlingTime);
        fprintf('  Steady-state deflection: %.4f m\n', y_z(end));

        fprintf('--- Actuators (Pitch & Torque) ---\n');
        fprintf('  Peak pitch, |beta|: %.4f rad (%.2f deg)\n', S_beta.Peak, rad2deg(S_beta.Peak));
        fprintf('  Pitch overshoot: %.2f %%\n', S_beta.Overshoot);
        fprintf('  Max pitch rate, |d_beta/dt|: %.4f rad/s (%.2f deg/s)\n', beta_rate, rad2deg(beta_rate));
        fprintf('  Peak 2nd input, |u2|: %.4f\n', S_tau.Peak);
        fprintf('  2nd input overshoot: %.2f %%\n', S_tau.Overshoot);
        fprintf('  Max 2nd input rate, |du2/dt|: %.4f /s\n', tau_rate);
        fprintf('===========================================================\n')

    case 'wn'
        dt      = 0.05;
        t_end   = 500;  % seconds

        t  = 0:dt:t_end;
        wn = 0.5*randn(numel(t), 1);
        lp = lsimplot(P_sim, wn, t);
        lp.InputVisible = 'off';
        title('Disturbance rejection: White noise response')
    otherwise
        error('Specify ''step'' or ''wn'' as input type.' )
end 

end
