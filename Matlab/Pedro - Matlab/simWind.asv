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
        band = 0.01;
        y_w  = y(:,1,1);  
        y_z = y(:,2,1);
        u_beta = y(:,3,1);
        u_tau = y(:,4,1);
        k    = find(abs(y_w) > band, 1, 'last');
        if isempty(k)
            ts = 0;
        elseif k == numel(t)
            ts = Inf;                       % never settles within t_end
        else
            ts = t(k+1);
        end

        ss_values = dcgain(P_sim);
        ss_w = ss_values(1,1,:);
        ss_z = ss_values(2,1,:);
        ss_beta = ss_values(3,1,:);
        ss_tau = ss_values(4,1,:);
        overshoot_w = abs((max(abs(y_w)) - ss_w))*100/ss_w;
        overshoot_z = abs((max(abs(y_z)) - ss_z))*100/ss_z;
        overshoot_beta = abs((max(abs(u_beta)) - ss_beta))*100/ss_beta;

        fprintf('\n--- Disturbance step response ---\n');
        fprintf('Settling time (+/-%.2f rad/s): %.1f s\n', band, ts);
        fprintf('Overshoot, beta: %.4f%%\n', overshoot_beta);
        fprintf('Steady-state, omega_r: %.4f rad/s\n', ss_w);
        fprintf('Steady-state, z: %.4f m\n', ss_z);
        fprintf('Steady-state, beta: %.4f rad\n', ss_beta);
        fprintf('Steady-state, tau_e: %.4f rad\n', ss_tau);
        fprintf('Peak deviation, |omega_r| : %.4f rad/s\n', max(abs(y_w)));
        fprintf('Peak tower deflection, |z|: %.4f m\n', max(abs(y_z)));
        fprintf('Peak pitch, |beta|: %.4f rad\n', max(abs(u_beta)));
        fprintf('Peak torque, |tau_e|: %.4f rad\n', max(abs(u_tau)));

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
