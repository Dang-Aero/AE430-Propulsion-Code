%% AE 430 - Preliminary Uncooled Turbine Exit Conditions
% Provides provisional turbine exit conditions for downstream component
% design: Tt5, Pt5, T5, P5, rho5, A5, and mdot5.
%
% Based on the latest Cantera burner result:
%   phi = 0.4593, Tt4 = 1800 K, X_CO = 1.3256e-5
%
% IMPORTANT PRELIMINARY ASSUMPTIONS:
% - Turbine cooling is intentionally ignored for this handoff calculation.
% - Turbine isentropic efficiency is assumed to be 0.90.
% - Mechanical efficiency is 0.98.
% - Constant hot-gas cp, gamma, and R are used.
% - Axial velocity at turbine exit is assumed to be 250 m/s.
% - One-dimensional uniform exit flow is assumed.
% - These are starting values, not finalized design conditions.

clear; clc;

%% 1. Flight and compressor conditions
V0 = 250;                  % Flight velocity [m/s]
T0 = 220;                  % Freestream static temperature [K]
mdotAir = 345;             % Compressor air mass flow [kg/s]
Tt3 = 700;                 % Compressor exit total temperature [K]
Pt3 = 913510;              % Compressor exit total pressure [Pa]

gammaCold = 1.4;
cpCold = 1000;             % [J/(kg K)]
R = 287;                   % [J/(kg K)]

%% 2. Burner exit / turbine inlet conditions
phi = 0.4593;              % Equivalence ratio [-]
Tt4 = 1800;                % Turbine inlet total temperature [K]
XCO = 0.000013256;         % CO mole fraction from Cantera [-]
piBurner = 0.98;
Pt4 = Pt3*piBurner;        % Turbine inlet total pressure [Pa]

%% 3. Hot-gas properties and turbine assumptions
gammaHot = 1.283075;       % Preliminary hot-gas specific heat ratio [-]
RHot = 288.46;             % Hot-gas gas constant [J/(kg K)]
cpHot = 1250;

etaMechanical = 0.98;
etaTurbine = 0.90;         % Assumed uncooled turbine efficiency [-]

%% 4. Fuel and turbine mass flow
fStoich = 0.0675;
fuelAirRatio = fStoich*phi;
mdotFuel = fuelAirRatio*mdotAir;
mdot5 = mdotAir + mdotFuel;   % No coolant bleed in this preliminary model

%% 5. Freestream total temperature
a0 = sqrt(gammaCold*R*T0);
M0 = V0/a0;
Tt0 = T0*(1 + (gammaCold-1)/2*M0^2);

%% 6. Compressor power and required turbine power
Pcompressor = mdotAir*cpCold*(Tt3-Tt0);  % [W]
Pturbine = Pcompressor/etaMechanical;     % [W]

%% 7. Actual and isentropic turbine exit total temperatures
deltaTtActual = Pturbine/(mdot5*cpHot);
Tt5 = Tt4-deltaTtActual;

% eta_t = (Tt4-Tt5_actual)/(Tt4-Tt5_isentropic)
Tt5s = Tt4-(Tt4-Tt5)/etaTurbine;

%% 8. Turbine exit total pressure
Pt5 = Pt4*(Tt5s/Tt4)^(gammaHot/(gammaHot-1));
turbinePressureRatio = Pt4/Pt5;

%% 9. Static exit conditions and density
C5 = 250;                   % Assumed axial exit velocity [m/s]
T5 = Tt5-C5^2/(2*cpHot);
P5 = Pt5*(T5/Tt5)^(gammaHot/(gammaHot-1));
rho5 = P5/(RHot*T5);

%% 10. Turbine exit flow area
% Continuity: mdot5 = rho5*A5*C5
A5 = mdot5/(rho5*C5);

%% 11. Display results
fprintf('\n====================================================\n');
fprintf(' PRELIMINARY UNCOOLED TURBINE EXIT CONDITIONS\n');
fprintf('====================================================\n');

fprintf('\n--- Burner / turbine inlet ---\n');
fprintf('Equivalence ratio phi             = %.4f\n',phi);
fprintf('Burner CO mole fraction XCO       = %.8e\n',XCO);
fprintf('Turbine inlet total temperature   = %.2f K\n',Tt4);
fprintf('Turbine inlet total pressure      = %.3f kPa\n',Pt4/1000);

fprintf('\n--- Mass flow ---\n');
fprintf('Air mass flow                     = %.3f kg/s\n',mdotAir);
fprintf('Fuel-air ratio                    = %.6f\n',fuelAirRatio);
fprintf('Fuel mass flow                    = %.3f kg/s\n',mdotFuel);
fprintf('Turbine exit mass flow mdot5      = %.3f kg/s\n',mdot5);

fprintf('\n--- Power and efficiency ---\n');
fprintf('Freestream Mach number            = %.4f\n',M0);
fprintf('Freestream total temperature      = %.2f K\n',Tt0);
fprintf('Compressor power                  = %.3f MW\n',Pcompressor/1e6);
fprintf('Required turbine power            = %.3f MW\n',Pturbine/1e6);
fprintf('Mechanical efficiency             = %.3f\n',etaMechanical);
fprintf('Assumed turbine efficiency        = %.3f\n',etaTurbine);
fprintf('Hot-gas cp                        = %.2f J/(kg K)\n',cpHot);

fprintf('\n--- Turbine exit total conditions ---\n');
fprintf('Actual exit total temperature Tt5 = %.2f K\n',Tt5);
fprintf('Isentropic exit temperature Tt5s  = %.2f K\n',Tt5s);
fprintf('Exit total pressure Pt5           = %.3f kPa\n',Pt5/1000);
fprintf('Turbine total pressure ratio      = %.4f\n',turbinePressureRatio);

fprintf('\n--- Turbine exit static conditions ---\n');
fprintf('Assumed axial velocity C5         = %.2f m/s\n',C5);
fprintf('Static temperature T5             = %.2f K\n',T5);
fprintf('Static pressure P5                = %.3f kPa\n',P5/1000);
fprintf('Static density rho5               = %.5f kg/m^3\n',rho5);
fprintf('Exit area A5                      = %.4f m^2\n',A5);

fprintf('\n--- Values for downstream component matching ---\n');
fprintf('Tt5   = %.2f K\n',Tt5);
fprintf('Pt5   = %.3f Pa\n',Pt5);
fprintf('mdot5 = %.3f kg/s\n',mdot5);
fprintf('A5    = %.4f m^2\n',A5);
fprintf('====================================================\n');

%% 12. Basic validity checks
if Tt5 <= 0 || T5 <= 0 || Pt5 <= 0 || P5 <= 0 || rho5 <= 0 || A5 <= 0
    warning('One or more calculated exit conditions are nonphysical.');
end
