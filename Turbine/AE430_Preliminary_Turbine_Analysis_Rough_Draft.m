%% AE 430 Final Project - Preliminary Axial Turbine Analysis
% Preliminary working model. Review assumptions before reporting final results.
% Limitations: representative cooling model for all stages, no stage-by-stage
% coolant mixing; constant gas properties, simplified centrifugal stress;
% preliminary blade chord/count; mean-radius equal-work velocity triangles.

clear; clc; close all;

%% 1. INPUTS AND ASSUMPTIONS
P_comp_MW = 154.867;             % Compressor power (from compressor code) [MW]
eta_mech = 0.98;                 % Mechanical efficiency [-]
mdot_air_comp = 345.0;           % Compressor air flow [kg/s]
Tt4_in = 1800;                 % Turbine inlet total temperature [K]
Pt4_in = 895239.8;               % Turbine inlet total pressure [Pa]
f_fuel_air = 0.031;          % Fuel-air ratio [-]

nStages = 4;
N_rpm = 1450;
r_mean = 2.0;                    % Mean radius [m]
Cz = 250.0;                      % Axial velocity [m/s]
reaction_mean = 0.50;
blade_height = 0.0325;           % Annulus height [m]
r_hub = r_mean - blade_height/2;
r_tip = r_mean + blade_height/2;

nRotorBlades = 60;               % Rotor blades per stage
nStatorBlades = 60;              % Preliminary stator blade count
chord = 0.085;                   % Assumed blade chord [m]

rho_blade = 8.0;                 % Project-provided blade density [kg/m^3]
sigma_allow_MPa = 70.0;          % Stress limit [MPa]

gamma_gas = 1.283075;
R_gas = 288.46;                  % [J/(kg K)]
cp_gas = gamma_gas*R_gas/(gamma_gas - 1);

% Cooling assumptions
V_coolant = 300.0;               % Coolant velocity [m/s]
Tt_coolant = 700.0;              % Coolant total temperature [K]
Pt_coolant = 913510.0;           % Coolant total pressure [Pa]
cp_coolant = 1000.0;             % [J/(kg K)]
gamma_coolant = 1.4;
R_coolant = 287.0;               % [J/(kg K)]
mu_coolant = 4.0e-5;             % [kg/(m s)]
Pr_coolant = 0.70;
k_wall = 50.0;                   % [W/(m K)]
t_wall = 0.002;                  % [m]
h_gas = 7000.0;                  % [W/(m^2 K)]
T_coolant_max = 1000.0;          % [K]
T_wall_gas_max = 1300.0;         % [K]
eta_turbine_uncooled = 0.90;     % Assumed, not assignment-provided

%% 2. ROTATION, COOLANT PROPERTIES, AND HEAT TRANSFER
omega = 2*pi*N_rpm/60;
U_mean = omega*r_mean;

% Convert coolant total state to static state at assumed velocity.
T_coolant_static = Tt_coolant - V_coolant^2/(2*cp_coolant);
if T_coolant_static <= 0
    error('Nonphysical coolant static temperature.');
end
P_coolant_static = Pt_coolant * ...
    (T_coolant_static/Tt_coolant)^(gamma_coolant/(gamma_coolant-1));
rho_coolant = P_coolant_static/(R_coolant*T_coolant_static);

% Turbulent flat-plate Stanton correlation (textbook Eq. 10.80a).
x_coolant = blade_height/2;
Re_coolant = rho_coolant*V_coolant*x_coolant/mu_coolant;
St_coolant = 0.0296*Pr_coolant^(-2/3)*Re_coolant^(-1/5);
h_coolant = St_coolant*rho_coolant*V_coolant*cp_coolant;

% Preliminary thermal resistance network.
q_flux = (Tt4_in - T_coolant_static) / ...
    (1/h_gas + t_wall/k_wall + 1/h_coolant);
T_wall_gas = Tt4_in - q_flux/h_gas;
T_wall_coolant = T_coolant_static + q_flux/h_coolant;

% Project heat-transfer area relation and per-blade coolant requirement.
A_blade = 2*chord*blade_height;
Q_per_blade = q_flux*A_blade;
mdot_coolant_per_blade = Q_per_blade / ...
    (cp_coolant*(T_coolant_max - T_coolant_static));
mdot_coolant_stage = mdot_coolant_per_blade*nRotorBlades;
mdot_coolant_total = mdot_coolant_stage*nStages;

%% 3. BURNER AND TURBINE MASS FLOWS
mdot_air_burner = mdot_air_comp - mdot_coolant_total;
if mdot_air_burner <= 0
    error('Coolant bleed exceeds compressor air flow.');
end
mdot_fuel = f_fuel_air*mdot_air_burner;
% Assumes coolant is extracted from compressor air and reinjected downstream.
mdot_turbine = mdot_air_comp + mdot_fuel;

%% 4. COOLING EFFICIENCY PENALTY
coolant_fraction = mdot_coolant_total/mdot_turbine;
cooling_efficiency_multiplier = 1 - 3.2*coolant_fraction;
eta_turbine_cooled = eta_turbine_uncooled*cooling_efficiency_multiplier;

%% 5. TURBINE WORK AND TEMPERATURE DROPS
P_turbine_W = P_comp_MW*1e6/eta_mech;
specific_work_actual = P_turbine_W/mdot_turbine;
specific_work_stage_actual = specific_work_actual/nStages;
specific_work_isentropic = specific_work_actual/eta_turbine_cooled;
specific_work_stage_isentropic = specific_work_isentropic/nStages;
deltaT_actual_stage = specific_work_stage_actual/cp_gas;
deltaT_isentropic_stage = specific_work_stage_isentropic/cp_gas;

%% 6. STAGE TOTAL TEMPERATURE AND PRESSURE DISTRIBUTION
% Constant cp and gamma; no explicit coolant mixing between stages.
Tt_stage_in = zeros(nStages+1,1);
Pt_stage_in = zeros(nStages+1,1);
Pt_stage_out = zeros(nStages,1);
Tt_stage_in(1) = Tt4_in;
Pt_stage_in(1) = Pt4_in;

for i = 1:nStages
    Tt_out_actual = Tt_stage_in(i) - deltaT_actual_stage;
    Tt_out_isentropic = Tt_stage_in(i) - deltaT_isentropic_stage;
    if Tt_out_actual <= 0 || Tt_out_isentropic <= 0
        error('Nonphysical stage exit temperature.');
    end
    Pt_stage_out(i) = Pt_stage_in(i)*(Tt_out_isentropic/Tt_stage_in(i))^ ...
        (gamma_gas/(gamma_gas-1));
    Tt_stage_in(i+1) = Tt_out_actual;
    Pt_stage_in(i+1) = Pt_stage_out(i);
end

%% 7. MEAN-RADIUS VELOCITY TRIANGLES
% Euler: dh = U*(Ctheta1-Ctheta2)
% Reaction: R = 1-(Ctheta1+Ctheta2)/(2U)
delta_Ctheta = specific_work_stage_actual/U_mean;
sum_Ctheta = 2*U_mean*(1-reaction_mean);
Ctheta1 = (sum_Ctheta + delta_Ctheta)/2;
Ctheta2 = (sum_Ctheta - delta_Ctheta)/2;
alpha1_deg = atan2d(Ctheta1,Cz);
alpha2_deg = atan2d(Ctheta2,Cz);
Wtheta1 = Ctheta1-U_mean;
Wtheta2 = Ctheta2-U_mean;
beta1_deg = atan2d(Wtheta1,Cz);
beta2_deg = atan2d(Wtheta2,Cz);
C1 = hypot(Cz,Ctheta1);
C2 = hypot(Cz,Ctheta2);
W1 = hypot(Cz,Wtheta1);
W2 = hypot(Cz,Wtheta2);

%% 8. FREE-VORTEX DEGREE OF REACTION
r_check = [r_hub; r_mean; r_tip];
reaction_radial = 1-0.5*(r_mean./r_check).^2;

%% 9. CENTRIFUGAL STRESS
sigma_c_Pa = (rho_blade*omega^2/2)*(r_tip^2-r_hub^2);
sigma_c_MPa = sigma_c_Pa/1e6;

%% 10. ROTOR TIP MACH NUMBER
T_static_turbine_in = Tt4_in-Cz^2/(2*cp_gas);
a_turbine_in = sqrt(gamma_gas*R_gas*T_static_turbine_in);
U_tip = omega*r_tip;
M_tip_absolute = U_tip/a_turbine_in;

%% 11. CHORD, PITCH, AND SOLIDITY
alpha0_deg = 0.0;                % Preliminary first-stage stator inlet angle
alpha_mean_deg = (alpha0_deg+alpha1_deg)/2;
beta_mean_deg = (beta1_deg+beta2_deg)/2;
axial_chord_stator = chord*cosd(alpha_mean_deg);
axial_chord_rotor = chord*cosd(beta_mean_deg);
pitch_rotor = 2*pi*r_mean/nRotorBlades;
pitch_stator = 2*pi*r_mean/nStatorBlades;
solidity_rotor = chord/pitch_rotor;
solidity_stator = chord/pitch_stator;

%% 12. PRINT RESULTS
fprintf('\n========== PRELIMINARY AE 430 TURBINE ANALYSIS ==========\n');
fprintf('\n-- Gas properties --\n');
fprintf('cp gas                         %.2f J/(kg K)\n',cp_gas);
fprintf('\n-- Cooling --\n');
fprintf('Coolant static temperature     %.2f K\n',T_coolant_static);
fprintf('Coolant static pressure        %.2f kPa\n',P_coolant_static/1000);
fprintf('Coolant density                %.4f kg/m^3\n',rho_coolant);
fprintf('Coolant Reynolds number        %.4e\n',Re_coolant);
fprintf('Coolant Stanton number         %.6f\n',St_coolant);
fprintf('Coolant h                      %.2f W/(m^2 K)\n',h_coolant);
fprintf('Heat flux                      %.4f MW/m^2\n',q_flux/1e6);
fprintf('Gas-side wall temperature      %.2f K\n',T_wall_gas);
fprintf('Coolant-side wall temperature  %.2f K\n',T_wall_coolant);
fprintf('Area per blade                 %.6f m^2\n',A_blade);
fprintf('Heat transfer per blade        %.2f W\n',Q_per_blade);
fprintf('Coolant flow per blade         %.5f kg/s\n',mdot_coolant_per_blade);
fprintf('Coolant flow per stage         %.4f kg/s\n',mdot_coolant_stage);
fprintf('Total coolant flow             %.4f kg/s\n',mdot_coolant_total);

fprintf('\n-- Mass flow and efficiency --\n');
fprintf('Burner air flow                %.4f kg/s\n',mdot_air_burner);
fprintf('Fuel flow                      %.4f kg/s\n',mdot_fuel);
fprintf('Turbine mass flow              %.4f kg/s\n',mdot_turbine);
fprintf('Cooling efficiency multiplier  %.5f\n',cooling_efficiency_multiplier);
fprintf('Uncooled turbine efficiency    %.4f (assumed)\n',eta_turbine_uncooled);
fprintf('Cooled turbine efficiency      %.4f\n',eta_turbine_cooled);

fprintf('\n-- Work and stage conditions --\n');
fprintf('Required turbine power         %.3f MW\n',P_turbine_W/1e6);
fprintf('Actual specific work           %.3f kJ/kg\n',specific_work_actual/1000);
fprintf('Isentropic enthalpy drop       %.3f kJ/kg\n',specific_work_isentropic/1000);
fprintf('Actual work per stage          %.3f kJ/kg\n',specific_work_stage_actual/1000);
fprintf('Isentropic drop per stage      %.3f kJ/kg\n',specific_work_stage_isentropic/1000);
fprintf('Stage | Tt,in (K) | Tt,out (K) | Pt,out (kPa)\n');
for i=1:nStages
    fprintf('%3d   | %9.2f | %10.2f | %11.2f\n', ...
        i,Tt_stage_in(i),Tt_stage_in(i+1),Pt_stage_out(i)/1000);
end

fprintf('\n-- Mean-radius velocity triangles --\n');
fprintf('U mean                          %.3f m/s\n',U_mean);
fprintf('Ctheta 1                        %.3f m/s\n',Ctheta1);
fprintf('Ctheta 2                        %.3f m/s\n',Ctheta2);
fprintf('alpha 1                         %.3f deg\n',alpha1_deg);
fprintf('alpha 2                         %.3f deg\n',alpha2_deg);
fprintf('beta 1                          %.3f deg\n',beta1_deg);
fprintf('beta 2                          %.3f deg\n',beta2_deg);
fprintf('C1 / C2                         %.3f / %.3f m/s\n',C1,C2);
fprintf('W1 / W2                         %.3f / %.3f m/s\n',W1,W2);

fprintf('\n-- Reaction, stress, Mach, geometry --\n');
fprintf('Hub / mean / tip reaction       %.4f / %.4f / %.4f\n',reaction_radial);
fprintf('Hub / tip radius                %.5f / %.5f m\n',r_hub,r_tip);
fprintf('Centrifugal stress              %.6f MPa (limit %.1f MPa)\n',sigma_c_MPa,sigma_allow_MPa);
fprintf('Tip speed                       %.3f m/s\n',U_tip);
fprintf('Turbine inlet static T          %.2f K\n',T_static_turbine_in);
fprintf('Speed of sound                  %.3f m/s\n',a_turbine_in);
fprintf('Absolute rotor tip Mach         %.4f (limit 1.2)\n',M_tip_absolute);
fprintf('Stator / rotor axial chord      %.5f / %.5f m\n',axial_chord_stator,axial_chord_rotor);
fprintf('Stator / rotor pitch            %.5f / %.5f m\n',pitch_stator,pitch_rotor);
fprintf('Stator / rotor solidity         %.4f / %.4f\n',solidity_stator,solidity_rotor);

fprintf('\n-- Preliminary constraint checks --\n');
fprintf('Reaction between 0 and 1:       %s\n',passfail(all(reaction_radial>=0 & reaction_radial<=1)));
fprintf('Centrifugal stress limit:       %s\n',passfail(sigma_c_MPa<=sigma_allow_MPa));
fprintf('Rotor tip Mach limit:           %s\n',passfail(M_tip_absolute<=1.2));
fprintf('Gas-side wall temperature:      %s\n',passfail(T_wall_gas<=T_wall_gas_max));
fprintf('Coolant initial temperature:    %s\n',passfail(T_coolant_static<=T_coolant_max));
fprintf('=========================================================\n');

%% 13. PLOTS
figure('Name','Turbine Total Temperature');
plot(0:nStages,Tt_stage_in,'o-','LineWidth',1.5);
xlabel('Turbine station'); ylabel('Total temperature [K]');
title('Preliminary Turbine Total Temperature'); grid on;

figure('Name','Turbine Total Pressure');
plot(0:nStages,Pt_stage_in/1000,'o-','LineWidth',1.5);
xlabel('Turbine station'); ylabel('Total pressure [kPa]');
title('Preliminary Turbine Total Pressure'); grid on;

figure('Name','Free-Vortex Reaction');
plot(r_check,reaction_radial,'o-','LineWidth',1.5);
xlabel('Radius [m]'); ylabel('Degree of reaction [-]');
title('Free-Vortex Reaction Distribution'); grid on;

%% Local helper function
function out = passfail(condition)
if condition
    out = 'PASS';
else
    out = 'FAIL';
end
end
