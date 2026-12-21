function result = turbojetCycle(pi_c, Tt4)
% turbojetCycle
% Calculates a preliminary turbojet thermodynamic cycle.
%
% Inputs:
%   pi_c - Compressor pressure ratio [-]
%   Tt4  - Burner exit temperature [K]
%
% Output:
%   result - Structure containing cycle results

    %% Given conditions

    gamma_c = 1.4;
    gamma_h = 1.3;

    R = 287;             % Gas constant [J/(kg K)]
    cp_c = 1000;         % Cold-air cp [J/(kg K)]
    cp_h = 1250;         % Hot-gas cp [J/(kg K)]

    T0 = 220;             % Freestream static temperature [K]
    p0 = 23000;           % Freestream static pressure [Pa]
    V0 = 250;             % Flight speed [m/s]

    hPR = 43e6;           % Fuel heating value [J/kg]

    %% Component assumptions

    pi_d = 0.98;          % Inlet pressure recovery
    pi_b = 0.98;          % Burner pressure ratio

    eta_c = 0.85;         % Compressor efficiency
    eta_t = 0.90;         % Turbine efficiency
    eta_m = 0.98;         % Mechanical efficiency
    eta_n = 0.95;         % Nozzle efficiency

    %% Freestream conditions

    a0 = sqrt(gamma_c*R*T0);
    M0 = V0/a0;

    Tt0 = T0*(1 + (gamma_c - 1)/2*M0^2);

    pt0 = p0*(1 + (gamma_c - 1)/2*M0^2) ...
        ^(gamma_c/(gamma_c - 1));

    %% Inlet

    Tt2 = Tt0;
    pt2 = pi_d*pt0;

    %% Compressor

    pt3 = pi_c*pt2;

    Tt3 = Tt2*(1 + ...
        (pi_c^((gamma_c - 1)/gamma_c) - 1)/eta_c);

    compressorWork = cp_c*(Tt3 - Tt2);

    %% Burner

    pt4 = pi_b*pt3;

    fuelAirRatio = ...
        (cp_h*Tt4 - cp_c*Tt3) ...
        /(hPR - cp_h*Tt4);

    %% Turbine

    turbineWork = compressorWork/eta_m;

    Tt5 = Tt4 - turbineWork/cp_h;

    Tt5s = Tt4 - (Tt4 - Tt5)/eta_t;

    pt5 = pt4*(Tt5s/Tt4) ...
        ^(gamma_h/(gamma_h - 1));

    %% Nozzle

    p9 = p0;

    T9s = Tt5*(p9/pt5) ...
        ^((gamma_h - 1)/gamma_h);

    V9 = sqrt(2*eta_n*cp_h*(Tt5 - T9s));

    %% Thrust and mass flow

    specificThrust = (1 + fuelAirRatio)*V9 - V0;

    requiredAirMassFlow = 350000/specificThrust;

    fuelMassFlow = fuelAirRatio*requiredAirMassFlow;

    thrust = requiredAirMassFlow*specificThrust;

    %% Overall efficiency

    overallEfficiency = ...
        thrust*V0/(fuelMassFlow*hPR);

    %% Store results

    result.pi_c = pi_c;
    result.Tt4 = Tt4;

    result.M0 = M0;

    result.Tt0 = Tt0;
    result.pt0 = pt0;

    result.Tt2 = Tt2;
    result.pt2 = pt2;

    result.Tt3 = Tt3;
    result.pt3 = pt3;
    result.compressorWork = compressorWork;

    result.Tt4 = Tt4;
    result.pt4 = pt4;
    result.fuelAirRatio = fuelAirRatio;

    result.Tt5 = Tt5;
    result.pt5 = pt5;
    result.turbineWork = turbineWork;

    result.T9s = T9s;
    result.V9 = V9;

    result.specificThrust = specificThrust;
    result.requiredAirMassFlow = requiredAirMassFlow;
    result.fuelMassFlow = fuelMassFlow;
    result.thrust = thrust;
    result.overallEfficiency = overallEfficiency;

end