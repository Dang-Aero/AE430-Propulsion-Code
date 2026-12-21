clc;clear;close all;

%% ReadMe
% This is code developed for the Final project of AE430 propulsions where
% we have t design a compression engine that can produce 350kn of thrust at
% 250m/s. We have to minimize costs and take note of each performance
% perameter

% We start with making an engine based on sound judgement and then improve
% the design at least once 

%% Parameters
pi_c = 0; % Compressor Pressure ratio
alpha = 0; % Bypass Ratio
Tt4 = 0; % Burner exit temperature
Tt5 = 0; % Turbine exit temperature
n_c = 0; % number of compressor stages
n_t = 0; % number of turbine stages
n_s = 0; % number of spool stages
w_c = 0; % rotational speed of compressor
w_t = 0; % rotational speed of turbine
mdot_f = 0; % mass fuel flow rate
Fuel_air_ratio = 0; % Fuel to air ratio

lc = 0; % Length of the compressor
wc = 0; % width of the compressor
lt = 0; % Length of the turbine
wt = 0; % Width of the turbine

% Goal one estimate a reasonable value for pic alpha and Tt4

%% Plots

%% Functions


function F_unst = UnstalledThrustCalc(i)
F_unst = 0;

end
function l = lengthCalc(lid,lc,lbd,lb,lt,ln)
l = lid+lc+lbd+lb+lt+ln;
end

function fc = CostFunction(Amax, Nspools, l, n0)
fc = Amax * l^(0.5) / n0^2 * (3+Nspools);
end