clc; clear; close all;

%% Load Data
load("designData.mat");

%% Set Parameters
P9 = P0;
Tt9 = Tt5;
Pt9 = Pt5;
T9s = IdealNozzleTotPresCalc(Tt5,Pt5,P9,gamma_h);

%% Velocity At Exit
V9 = SpeedAtExitCalc(n_n,cp_h,Tt5,T9s);

%% Calculate Thrust

gamma = 1.4;
Pt9 = Pt5;  % Pa
P9 = P0;   % Pa

M9 = calculate_M9(Pt9, P9, gamma);
%% Calculate Exit Conditions
% Velocity override
% T9 = Tt5 ./ (1 + ((gamma - 1) / 2) .* M9.^2);
% a9 = sqrt(gamma .* 287.05 .* T9);
% V9 = M9 .* a9;

F = ThrustCalc(V9,V0,f);

mdot_a = F / ((1 + f)*V9 - V0);
mdot_f = f * mdot_a;

n_overall = F * V0 / (mdot_f * hPR);

n_overall = F * V0 / hPR
save("designData.mat");

%% functions

function M9 = calculate_M9(pt9, p9, gamma)
M9 = sqrt((2/(gamma - 1)) .* ...
    ((pt9 ./ p9).^((gamma - 1)/gamma) - 1));
end

function T9s = IdealNozzleTotPresCalc(Tt5,Pt5,P9,gamma_h)
T9s = Tt5.*(P9./Pt5).^((gamma_h - 1)/gamma_h);
end

function V9 = SpeedAtExitCalc(n_n,cp_h,Tt5,T9s)
V9 = sqrt(2*n_n.*cp_h.*(Tt5 - T9s));
end

function F = ThrustCalc(V9,V0,f)
specificThrust = (1 + f).* V9 - V0;

mdot_a = 350000./specificThrust;
F = mdot_a.*specificThrust;
end

figure(Theme='light');
hold on
plot(pi_c, F, '-', 'LineWidth', 1.5);
title('Preliminary Model: Thrust(N) Vs. Compressor Pressure Ratio')
legend('Fixed mdot = 345 kg/s')
xlabel('Compressor Pressure Ratio, \pi_c');
ylabel('Thrust (N)');
grid on;