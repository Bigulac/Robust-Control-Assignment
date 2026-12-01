% close all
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

%% Fixed Structure MIMO controller
% Kp1 = realp ('Kp1' ,1); 
% 
% 
% Ki1 = realp ('Ki1' ,1);
% Kd1 = realp ('Kd1' ,1); 
% Tf1 = realp ('Tf1' ,1);
% Kp2 = realp ('Kp2' ,1);
% Kp3 = realp ('Kp3' ,1);
% Kp4 = realp ('Kp4' ,1); 
% Ki4 = realp ('Ki4' ,1); 
% k2 = realp ('k2' ,1); 
% k22 = realp ('k22' ,1); 
% k1 = realp ('k1' ,1);
% 
% % Define controller structure
% C_struct1 = Kp1;
% C_struct2 = (k1 + Kp2 * s)/(s^3 + k2 * s^2 + k22 * s);
% C_struct3 = Kp3/s;
% C_struct4 = Kp4;



nz = 2;   % numerator degree (number of zeros)
np = 3;   % denominator degree (number of poles)

% Tunable transfer functions (numerator: 8 free coefficients,
% denominator: monic, 8 free coefficients)
C_struct1 = ltiblock.tf('C11', nz, np);
C_struct2 = ltiblock.tf('C12', nz, np);
C_struct3 = ltiblock.tf('C21', nz, np);
C_struct4 = ltiblock.tf('C22', nz, np);




K_struct = [ C_struct1 C_struct2 ; C_struct3 C_struct4 ];

% Create generalized plant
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

% Structured controller synthesis
opt = hinfstructOptions ('Display','final','RandomStart',20) ;

[N_mimo_struct, GAMMA, ~] = hinfstruct ( P_con_hinf , opt ) ;

% Extract controller gains
% Kp1 = N_mimo_struct . Blocks . Kp1 . Value ;
% Ki1 = N_mimo_struct . Blocks . Ki1 . Value ;
% Kd1 = N_mimo_struct . Blocks . Kd1 . Value ;
% Tf1 = N_mimo_struct . Blocks . Tf1 . Value ;
% 
% Kp2 = N_mimo_struct . Blocks . Kp2 . Value ;
% Kp3 = N_mimo_struct . Blocks . Kp3 . Value ;
% Kp4 = N_mimo_struct . Blocks . Kp4 . Value ; Ki4 = N_mimo_struct . Blocks . Ki4 . Value ;
% 
% K_mimo_struct = [ Kp1 + Ki1 / s + ( Kd1 * s ) /( Tf1 * s +1) Kp2 ; ...
%     Kp3 Kp4 + Ki4 / s ];
% 

K_mimo_struct = [getBlockValue(N_mimo_struct,'C11') getBlockValue(N_mimo_struct,'C12'); ...
    getBlockValue(N_mimo_struct,'C21') getBlockValue(N_mimo_struct,'C22')];


%% Disturbance rejection

simWind(FWT, K_mimo_struct, 'step')










