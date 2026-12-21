clc; clear; close all;

%% Load Data
load('designData.mat')

%% Work
wt = wc/n_m; % Turbine Work

%% Pressure and Temperature
Tt5 = Tt4 - wt/cp_h;
Tt5s = IdealTurbineTotTempCalc(Tt5, Tt4, n_t);
Pt5 = TurbineTotPresCalc(Pt4, Tt5s,Tt4,gamma_h);

%% Save Data
save('designData.mat')



%% Functions
function Tt5s = IdealTurbineTotTempCalc(Tt5,Tt4,n_t)
Tt5s = Tt4 - (Tt4 - Tt5)./n_t;
end

function Pt5 = TurbineTotPresCalc(Pt4, Tt5s,Tt4,gamma_h)
Pt5 = Pt4.*(Tt5s/Tt4).^(gamma_h./(gamma_h - 1));
end