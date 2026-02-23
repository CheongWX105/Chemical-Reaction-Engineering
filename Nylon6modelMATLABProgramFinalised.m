function nylon_6_model_finalised
clc;
clear;
R = 1.987; % in cal/mol.K
Tref = 493.15; % in K
T = 269 + 273.15; % in K
C_M0 = input('Please enter the initial concentration of capolactam between 8.65-8.75 mol/kg: '); 
C_W0 = input('Please enter the initial concentration of water between 1-1.18 mol/kg: '); 
t= input('Please enter reaction time between 5-10 h: ');
m_L = input('Please enter the desire mass of nylon 6 that need to produce (kg): ');
C_LM0 = 0;
C_C0 = 0;
C_A0 = 0;
C_L0 = 0;
C_CD0 = 0;
C_LD0 = 0;
y0 = [C_M0;C_W0;C_LM0;C_C0;C_A0;C_L0;C_CD0;C_LD0];
tspan = [0 t];
options = odeset('RelTol',1e-6,'AbsTol',1e-9);
[t, y] = ode15s(@(t,y) nylon_6_dynamics(t, y, T, R, Tref), tspan, y0, options);
y_final = y(end, :);
X = ((C_M0-y_final(1))/C_M0)*100;8.65
8.8
m_M0 = m_L/(X/100);
m_W0 = m_M0/(C_M0*113.16)*(C_W0*18.015);
m_0 = m_M0+m_W0;
N_M0 = m_0*C_M0;
N_W0 = m_0*C_W0;
V_M0 = (m_M0*1000)/1020; %volume of capolactam in L
V_W0 = (m_W0*1000)/1000; %volume of capolactam in L
V = V_M0+V_W0; %volume of reactor in L
C_L_final = y_final(6);
C_C_final = y_final(4);
C_A_final = y_final(5);
C_LM_final = y_final(3);
C_LD_final = y_final(8);
C_CD_final = y_final(7);
C_M_final = y_final(1);
N_M = N_M0*(1-X/100);
N_L = C_L_final*m_0;
N_LM = C_LM_final*m_0;
N_LD = C_LD_final*m_0;
N_CD = C_CD_final*m_0;
Y = N_L/(N_M0-N_M); %overall yield
S = N_L/(N_LM+N_LD+N_CD); %overall selectivity
if (C_C_final + C_A_final - 2*C_LM_final) > 0
        DP = C_L_final / ((C_C_final + C_A_final - 2*C_LM_final)/2) + 1;
    else
        DP = 0;
end
Species = {'M','W','LM','C','A','L','CD','LD'};
    fprintf('---------------------------------------------------------\n');
    fprintf('%-25s | %-15s\n', 'Species', 'Final Concentration (mol/kg)');
    fprintf('---------------------------------------------------------\n');
    for i = 1:length(Species)
        fprintf('%-25s |           %.6f\n', Species{i}, y_final(i));
    end
    fprintf('---------------------------------------------------------\n');
    fprintf('Monomer conversion: %.4f%%\n', X);
    fprintf('---------------------------------------------------------\n');
    fprintf('Degree of Polymerization (DP): %.2f\n', DP);
    fprintf('---------------------------------------------------------\n');
    fprintf('Mass of Caprolactam (kg): %.4f\n', m_M0);
    fprintf('---------------------------------------------------------\n');
    fprintf('Mass of Water (kg): %.4f\n', m_W0);
    fprintf('---------------------------------------------------------\n');
    fprintf('Total Feed Mass(kg): %.4f\n', m_0);
    fprintf('---------------------------------------------------------\n');
    fprintf('Reactor Volume (L): %.4f\n', V);
    fprintf('---------------------------------------------------------\n');
    fprintf('Yield of Nylon 6: %.4f\n',Y);
    fprintf('---------------------------------------------------------\n');
    fprintf('Selectivity of Nylon 6: %.4f\n', S);
    fprintf('---------------------------------------------------------\n');
figure('Color', 'k', 'Name', 'Nylon 6 Reaction Profiles');
semilogy(t, y, 'LineWidth', 2);
    grid on;
    xlabel('Time (hours)', 'FontSize', 12);
    ylabel('Concentration (mol/kg)', 'FontSize', 12);
    title('Concentration of Species vs Time', 'FontSize', 14);
    legend({'C_M', 'C_W', 'C_L_M','C_C', 'C_A', 'C_L','C_C_D','C_L_D'}, 'Location', 'bestoutside');
end
function dydt = nylon_6_dynamics(t, y, T, R, Tref)
C_M = y(1) ; C_W = y(2) ; C_LM = y(3) ; C_C = y(4); C_A = y(5); C_L = y(6); C_CD = y(7); C_LD = y(8);
k1 = 5.9874*10^5*exp(-1.9880*10^4/(R*T))+4.3075*10^7*exp(-1.8806*10^4/(R*T))*C_C;
k2 = 1.8942*10^10*exp(-2.3271*10^4/(R*T))+1.2114*10^10*exp(-2.0670*10^4/(R*T))*C_C ;
k3 = 2.8558*10^9*exp(-2.2845*10^4/(R*T))+1.6377*10^10*exp(-2.0107*10^4/(R*T))*C_C;
k4 = 8.5778*10^11*exp(-4.200*10^4/(R*T))+2.3307*10^12*exp(-3.7400*10^4/(R*T))*C_C;
k5 = 2.5701*10^8*exp(-2.1300*10^4/(R*T))+3.0110*10^9*exp(-2.0400*10^4/(R*T))*C_C;
K1 = 0.0024*exp(-722*((1/T)-(1/Tref))/R);
K13 = 6.27*10^(-5)*exp(-(-28789)*((1/T)-(1/Tref))/R);
K2 = 965.12*exp(-(-7438)*((1/T)-(1/Tref))/R);
K7 = 80104*exp(-(-25568)*((1/T)-(1/Tref))/R);
K11 = 0.1229*exp(-(-16662)*((1/T)-(1/Tref))/R);
K4 = 0.0218;
K1a = K1 + K13*C_W;
K2a = K2*C_W/(K11*(C_W^2)+C_W+(K2/K7));
K3a = K1*K2;
K4a = K4 ;
K5a = K2*K4;
r1 = k1*(C_M*C_W-(C_LM/K1a));
r2 = k2*(C_C*C_A-(C_L*C_W)/K2a);
r3 = k3*(C_A*C_M-(C_A)/K3a);
r4 = k4*(C_CD*(C_W)-C_LD/K4a);
r5 = k5*(C_A*C_CD-(C_A)/K5a);
dC_M = -r1-r3;
dC_W = -r1+r2-r4;
dC_LM = r1;
dC_C = r1-r2;
dC_A = r1-r2;
dC_L = r2+r3+r5;
dC_CD = -r4-r5;
dC_LD = r4;
dydt = [dC_M;dC_W;dC_LM;dC_C;dC_A;dC_L;dC_CD;dC_LD];
end