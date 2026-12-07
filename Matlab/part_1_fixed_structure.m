close all
clear
clc

%% 
s = tf('s');
w_freq = logspace(-3,4,2000);

data = load("Assignment_Data_SC42145_2026.mat");
FWT = data.FWT;
G_ss = ss(data.A, data.B(:,1:2), data.C, data.D(:,1:2));
G_tf = minreal(tf(G_ss));

wB1 = 0.3 * 2*pi; % desired closed-loop bandwidth
A = 1e-4; % desired disturbance attenuation inside bandwidth
M = 2.6 ; % desired bound on hinfnorm(S)

%Sensitivity weight
Wp=[(s/M+wB1)/(s+wB1*A) 0; 0 0.1]; 

% Control weight
Wu=[0.01, 0; 0 ,(6e-3 * s^2 + 7e-4 *s + 5e-5)/(s^2 + 14e-4 *s + 1e-6)]; 

%% H_inf optimal controller from previous part

systemnames ='G_ss Wp Wu'; % Systems inside generalized plant
inputvar ='[w(2); u(2)]'; % Input generalized plant
input_to_G_ss= '[u]';
input_to_Wu= '[u]';
input_to_Wp= '[w+G_ss]';
outputvar= '[Wp; Wu; G_ss+w]'; % Output generalized plant
sysoutname='P';
sysic;
[K_inf,CL_inf,GAMMA_inf,~] = hinfsyn(P,2,2); % H_inf design

% Extract minimal realization
K_inf = minreal(K_inf);
dcgain(K_inf)
bode(K_inf)

%% Fixed Structure MIMO controller

nz = 2;   % numerator degree 
np = 3;   % denominator degree 

% C_struct1 = ltiblock.tf('C11', nz, np);
% C_struct2 = tf(realp ('C12' ,1));
% C_struct3 = ltiblock.tf('C21', nz, np);
% C_struct4 = tf(realp ('C22' ,1));
% 
% K_struct = [ C_struct1 C_struct2 ; C_struct3 C_struct4 ];

Roll = tf(1, [0.01 1]);                 % fixed roll-off, pole at 100 rad/s

C11 = tunableTF('C11', nz, np);
C21 = tunableTF('C21', nz, np);

% Optional extra start point (only affects the initial guess)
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

%% Local function: initialise an tunableTF from a reduced model of a K channel
function blk = initFromReduced(blk, Kch, nz, np)
    try
        Kr = balred(ss(Kch), np);
        [n, d] = tfdata(tf(Kr), 'v');
        n = n / d(1);  d = d / d(1);
        n = n(end-nz:end);               % strictly proper: keep nz+1 coefficients
        blk.Numerator.Value   = n;
        blk.Denominator.Value = d;
    catch
        % fall back to the default (random) initialisation
    end
end

