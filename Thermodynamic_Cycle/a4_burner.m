clc;clear;close all;

%% ReadMe
% The burner has a constraint total temperature (Tt4). It cannot be more
% than 1900k or the structural integrity could be compromised therefore our
% guess should be less than 1900k but close to it to maximize effiency

%% Loading Data
load('designData.mat')

%% Pressure
Pt4 = pi_b*Pt3;

%Fuel Air ratio calculation
f = FuelAirRatioCalc(cp_h,cp_c,Tt4,Tt3,hPR);

%% Save Data
save('designData.mat');




%% functions

function f = FuelAirRatioCalc (cp_h,cp_c,Tt4,Tt3,hPR)
f = (cp_h*Tt4 - cp_c*Tt3) / ...
    (hPR - cp_h*Tt4);
end