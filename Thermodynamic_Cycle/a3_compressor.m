clear; clc; close all;

%% Loading Data
load('designData.mat');

%% Pressure and Temperature at Nozzle Exit
Pt3 = pi_c * Pt2;
Tt3 = CompressorTempCalc(Tt2,pi_c,gamma,n_c);

%% Work 
wc = cp_c*(Tt3 - Tt2);

%% Data Save
save('designData.mat');



%% Functions
function Tt3 = CompressorTempCalc(Tt2,pi_c,gamma,n_c)
Tt3 = Tt2*(1 + (pi_c.^((gamma - 1)/gamma) - 1)./n_c);
end