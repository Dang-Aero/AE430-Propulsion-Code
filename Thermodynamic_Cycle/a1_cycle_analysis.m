clc; clear; close all;

%% Preliminary Ambient Design Parameters
% A lot of these parameters come from the document to help us get started
% with the project quickly like the ambient pressure and temperature
% With these numbers we can calculate the total temperature and pressure
% useful for the inlet

T0 = 220; % Freestream Temperature [K]
P0 = 23000; % Freestream Pressure [Pa]
V0 = 250; % Airspeed [m/s]
cp_c = 1000;

gamma = 1.4; % Standard air ratio
R = 287; % Gas Constant in SI units

a0 = SpeedofSoundCalc(gamma, R, T0);
M0 = V0/a0; % Ambient Mach speed 

%% Hot Air Design Parameters
cp_h = 1250;
gamma_h = 1.3; % Hot Gamma

%% Pure Guesses
% These are all of the guesses made to get to this preliminary design cycle
% to work

% 1 Inlet Guesses
pi_d = 0.98; % Inlet Pressure Ratio

% 2 Compressor Guesses
n_c = 0.85; % Compressor Efficiency Ratio
pi_c = 25; % Compressor Pressure ratio
% pi_c = [10 15 20 25 30 35 40]; % Compressor array for testing effects on thrust
% pi_c = linspace(10,40,100); % Compressor array for testing effects on thrust

% 3 Burner Guesses
Tt4 = 1800;
pi_b = 0.98; % Burner pressure ratio
hPR = 43e6;     % Approximate heating value [J/kg]

% 4 Turbine Guesses
n_t = 0.9; % Turbine Efficiency
n_m = 0.98; % mechanical Efficiency

% 5 Nozzle Guesses
n_n = 0.95; % Nozzle Efficiency
% mdot_a = [345];

%% Freestream Total Pressure and Temperature
Tt0 = TotalTemperatureCalc(T0, gamma, M0);
Pt0 = TotalPressureCalc(P0, gamma, M0);

%% Ambient Data Save
save('designData.mat');

%% Functions

function a = SpeedofSoundCalc(gamma, R, T) % must be in SI units
a = sqrt(gamma*R*T);
end

function Tt = TotalTemperatureCalc(T,gamma,M)
Tt = T*(1 + (gamma - 1) / 2 * M.^2);
end

function Pt = TotalPressureCalc(P, gamma,M)
Pt = P*(1 + (gamma - 1)/2*M^2).^(gamma/(gamma - 1));
end