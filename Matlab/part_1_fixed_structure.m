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
[K_inf,CL_inf,GAMMA_INF,~] = hinfsyn(P,2,2); % H_inf design

% Extract minimal realization
K_inf = minreal(K_inf);
dcgain(K_inf)
bode(K_inf)

%% Fixed Structure MIMO controller

nz = 2;   % numerator degree 
np = 3;   % denominator degree 

C_struct1 = ltiblock.tf('C11', nz, np);
C_struct2 = tf(realp ('C12' ,1));
C_struct3 = ltiblock.tf('C21', nz, np);
C_struct4 = tf(realp ('C22' ,1));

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

% Extracting controller values
K_mimo_struct = [getBlockValue(N_mimo_struct,'C11') getBlockValue(N_mimo_struct,'C12'); ...
    getBlockValue(N_mimo_struct,'C21') getBlockValue(N_mimo_struct,'C22')];


%% Disturbance rejection

simWind(FWT, K_mimo_struct, 'step')

%% Comparison with H_inf controller



