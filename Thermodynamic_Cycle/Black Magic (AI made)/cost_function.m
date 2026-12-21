clc;clear;close all;

pi_c_values = 10:2:40;

fc_values = zeros(size(pi_c_values));
eta_values = zeros(size(pi_c_values));
mdot_values = zeros(size(pi_c_values));
area_values = zeros(size(pi_c_values));
length_values = zeros(size(pi_c_values));

% Given conditions
T0 = 220;          % K
p0 = 23000;        % Pa
V0 = 250;          % m/s
R = 287;           % J/(kg K)
hPR = 43e6;        % J/kg

% Initial design estimates
nspools = 2;

% Preliminary component lengths [m]
lid = 0.5;
lbd = 0.3;
lb = 1.0;
lt = 1.0;
ln = 0.8;
l = lid + lbd + lb + lt + ln

rho0 = p0/(R*T0);

for i = 1:length(pi_c_values)

    pi_c = pi_c_values(i);

    result = turbojetCycle(pi_c, 1800);

    % Required air mass flow for 350 kN
    mdot_a = result.fuelMassFlow;

    % Fuel-to-air ratio
    f = result.requiredAirMassFlow;

    % Fuel mass flow rate
    mdot_f = f*mdot_a;

    % Overall efficiency
    eta_o = (350000*V0)/(mdot_f*hPR);

    % Approximate inlet capture area
    A_inlet = mdot_a/(rho0*V0);

    % Preliminary compressor length
    % Replace this later with your actual compressor calculation
    lc = 0.085*10;

    % Total engine length
    engine_length = lid + lc + lbd + lb + lt + ln;

    % Assume inlet area is initially the maximum area
    Amax = A_inlet;

    % Cost function
    fc = sqrt(Amax*engine_length) ...
        /eta_o^2*(3 + nspools);

    % Store values
    fc_values(i) = fc;
    eta_values(i) = eta_o;
    mdot_values(i) = mdot_a;
    area_values(i) = Amax;
    length_values(i) = engine_length;

end

figure(Theme='light')
plot(pi_c_values, fc_values, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 6)

xlabel('Compressor Pressure Ratio, \pi_c')
ylabel('Cost Function, f_c')
title('Cost Function vs. Compressor Pressure Ratio')
grid on

figure
plot(pi_c_values, eta_values, '-o')
xlabel('\pi_c')
ylabel('\eta_o')
grid on
title('Overall Efficiency vs. Compressor Pressure Ratio')

figure
plot(pi_c_values, mdot_values, '-o')
title('Required Mass Flow Rate vs. Compressor Pressure Ratio')
xlabel('\pi_c')
ylabel('Required Mass Flow Rate [kg/s]')
grid on

figure
plot(pi_c_values, area_values, '-o')
xlabel('\pi_c')
ylabel('Inlet Area [m^2]')
grid on
title('Inlet Area vs. Compressor Pressure Ratio')

figure
plot(pi_c_values, length_values, '-o', 'LineWidth', 1.5, 'MarkerSize', 6)
xlabel('\pi_c')
ylabel('Engine Length [m]')
title('Engine Length vs. Compressor Pressure Ratio')
grid on