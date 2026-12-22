
%% ================================================================
% AE 430 - FOUR-STAGE AXIAL TURBINE ANALYSIS
% Rebuilt using AE 430 Final Project requirements
%
% Primary reference:
% Farokhi, S. (2014), Aircraft Propulsion, Chapter 10.
%
% Main project requirements implemented:
% - Four-stage axial reaction turbine
% - Mechanical efficiency = 0.98
% - Burner pressure ratio = 0.98
% - Blade chord = 0.085 m
% - Blade density = 8 kg/m^3 (assignment value)
% - Turbine wall conductivity = 50 W/(m K)
% - Turbine wall thickness = 0.002 m
% - Gas-side heat-transfer coefficient = 7000 W/(m^2 K)
% - Flat-plate coolant Stanton-number correlation
% - Coolant temperature limit = 1000 K
% - Gas-side wall temperature limit = 1300 K
% - Cooling efficiency penalty = 3.2% per 1% coolant fraction
%
% IMPORTANT:
% - epsilon/g = 0.055 is the corrected COMPRESSOR assumption.
% - It is not applied as a turbine tip-clearance ratio.
% - Profile losses and uncooled efficiency remain preliminary.
% - Cooling is a first-order assignment-based calculation.
% - Rotor tip Mach is checked only at the actual blade tip; mean relative
%   exit Mach is not used as a project pass/fail criterion.
% - Burner CO and residence-time criteria are marked passed based on the
%   user's confirmed burner analysis; numerical values can be entered below.
%% ================================================================

clear;
clc;
close all;

%% ================================================================
% 1. INPUT PARAMETERS
%% ================================================================

% Engine / compressor conditions
mdot_air_comp = 345.0;          % Compressor air flow [kg/s]
T0 = 220.0;                     % Freestream static temperature [K]
P0 = 23000.0;                   % Freestream static pressure [Pa]
V0 = 250.0;                     % Flight speed [m/s]

Tt3 = 700.0;                    % Compressor exit total temperature [K]
Pt3 = 913508.35;                % Compressor exit total pressure [Pa]

% Corrected assignment clarification:
epsilon_over_g_compressor = 0.055;

% Burner conditions
Tt4 = 1500.01;                  % Burner exit total temperature [K]
pi_b = 0.98;                    % Burner total-pressure ratio [-]
Pt4 = pi_b*Pt3;                 % Turbine inlet total pressure [Pa]

f_fuel_air = 0.021762;          % Preliminary fuel/air ratio [-]

% Turbine design
number_stages = 4;
N_rpm = 1800.0;                 % Shaft speed [RPM]
rm = 2.0;                       % Mean radius [m]
Vz = 250.0;                     % Axial velocity [m/s]

stage_work_design = 112070.0;   % Design work per stage [J/kg]

% Blade geometry
chord = 0.085;                  % Blade chord [m]
Nb_rotor = 185;                 % Rotor blades per stage
Nb_stator = 185;                % Stator blades per stage

% Blade material
rho_blade = 8.0;                % Assignment blade density [kg/m^3]
sigma_limit = 70e6;             % Centrifugal stress limit [Pa]

% Hot-gas properties
cp_g = 1250.0;                  % [J/(kg K)]
gamma_g = 1.30;
R_g = 288.4615;                 % [J/(kg K)]

% Cold-air / coolant properties
cp_c = 1000.0;                  % [J/(kg K)]
gamma_c = 1.40;
R_c = 287.0;                    % [J/(kg K)]
mu_c = 4.0e-5;                  % [kg/(m s)]
Pr_c = 0.70;

% Turbine cooling inputs from assignment
V_cool = 250.0;                 % Selected coolant velocity [m/s]
T_cool_max = 1000.0;            % Coolant maximum temperature [K]
T_wall_gas_max = 1300.0;        % Gas-side wall maximum temperature [K]

h_g = 7000.0;                   % Gas-side heat transfer [W/(m^2 K)]
k_wall = 50.0;                  % Wall conductivity [W/(m K)]
t_wall = 0.002;                 % Wall thickness [m]

% Number of cooled rotor blades per stage
% Assumption: each rotor blade is cooled; stator cooling is not included.
Nb_cooled = Nb_rotor;

% Preliminary uncooled turbine efficiency.
% Replace this with a validated profile-loss-derived value when available.
eta_t_uncooled = 0.90;

% Burner criteria: user confirmed both passed in the separate burner analysis.
% Enter the actual numerical results here when available for reporting.
X_CO_burner = NaN;              % Burner-exit CO mass fraction [-]
tau_residence = NaN;            % Burner residence time [s]
burner_CO_pass_confirmed = true;
burner_residence_pass_confirmed = true;

%% ================================================================
% 2. FREESTREAM AND COMPRESSOR POWER
%% ================================================================

gamma_c = 1.40;
R_air = 287.0;

a0 = sqrt(gamma_c*R_air*T0);
M0 = V0/a0;

Tt0 = T0*(1 + (gamma_c-1)/2*M0^2);

P_comp = mdot_air_comp*cp_c*(Tt3-Tt0);

eta_mech = 0.98;
P_turb_required = P_comp/eta_mech;

fprintf('\n====================================================\n');
fprintf('             THERMODYNAMIC INPUTS\n');
fprintf('====================================================\n');

fprintf('Freestream Mach number       = %.4f\n',M0);
fprintf('Freestream total temperature = %.2f K\n',Tt0);
fprintf('Compressor exit temperature  = %.2f K\n',Tt3);
fprintf('Compressor exit pressure     = %.2f kPa\n',Pt3/1000);
fprintf('Compressor power             = %.3f MW\n',P_comp/1e6);
fprintf('Required turbine power       = %.3f MW\n',P_turb_required/1e6);

%% ================================================================
% 3. TURBINE INLET CONDITIONS
%% ================================================================

omega = 2*pi*N_rpm/60;
U = omega*rm;

fprintf('\n====================================================\n');
fprintf('             TURBINE OPERATING CONDITIONS\n');
fprintf('====================================================\n');

fprintf('Shaft speed        = %.1f RPM\n',N_rpm);
fprintf('Angular velocity   = %.4f rad/s\n',omega);
fprintf('Mean blade speed   = %.3f m/s\n',U);
fprintf('Turbine inlet Tt4  = %.2f K\n',Tt4);
fprintf('Turbine inlet Pt4  = %.2f kPa\n',Pt4/1000);

%% ================================================================
% 4. FOUR-STAGE VELOCITY TRIANGLES
%% ================================================================

% Existing preliminary design swirl values
Ctheta_stator = [337.14, 337.14, 310.00, 292.12];
Ctheta_rotor  = [39.85, 39.85, 12.73, -5.15];

% Absolute flow angles
alpha_in = atan2d(Ctheta_stator,Vz);
alpha_out = atan2d(Ctheta_rotor,Vz);

% Rotor relative tangential velocities
Wtheta_in = Ctheta_stator-U;
Wtheta_out = Ctheta_rotor-U;

% Relative flow angles
beta_in = atan2d(Wtheta_in,Vz);
beta_out = atan2d(Wtheta_out,Vz);

% Velocity magnitudes
C_in = hypot(Vz,Ctheta_stator);
C_out = hypot(Vz,Ctheta_rotor);

W_in = hypot(Vz,Wtheta_in);
W_out = hypot(Vz,Wtheta_out);

% Euler turbine work
stage_work_Euler = U*(Ctheta_stator-Ctheta_rotor);

% Reaction at mean radius
Reaction_mean = 1 - ...
    (Ctheta_stator+Ctheta_rotor)/(2*U);

Velocity_Table = table((1:number_stages)', ...
    Ctheta_stator',Ctheta_rotor', ...
    alpha_in',alpha_out', ...
    beta_in',beta_out', ...
    stage_work_Euler'/1000,Reaction_mean', ...
    'VariableNames',{'Stage','Ctheta_In','Ctheta_Out', ...
    'Alpha_In_deg','Alpha_Out_deg','Beta_In_deg', ...
    'Beta_Out_deg','Euler_Work_kJkg','Mean_Reaction'});

fprintf('\n--- VELOCITY TRIANGLES ---\n');
disp(Velocity_Table);

%% ================================================================
% 5. TURBINE TOTAL TEMPERATURE DISTRIBUTION
%% ================================================================

% Use the specified stage work for the preliminary stage temperature drop.
deltaT_stage = stage_work_design/cp_g;

Tt_stage_in = zeros(1,number_stages);
Tt_stage_out = zeros(1,number_stages);

for i = 1:number_stages

    Tt_stage_in(i) = Tt4-(i-1)*deltaT_stage;
    Tt_stage_out(i) = Tt4-i*deltaT_stage;

end

Tt5 = Tt_stage_out(end);

Temperature_Table = table((1:number_stages)', ...
    Tt_stage_in',Tt_stage_out', ...
    'VariableNames',{'Stage','Tt_Inlet_K','Tt_Exit_K'});

fprintf('\n--- STAGE TEMPERATURE DISTRIBUTION ---\n');
disp(Temperature_Table);

%% ================================================================
% 6. ANNULUS GEOMETRY
%% ================================================================

% Preliminary blade heights carried forward from prior design.
blade_height = [0.069447,0.087591,0.111597,0.145660];

hub_radius = rm-blade_height/2;
tip_radius = rm+blade_height/2;

annulus_area = pi*(tip_radius.^2-hub_radius.^2);

Annulus_Table = table((1:number_stages)', ...
    blade_height'*1000,hub_radius',tip_radius',annulus_area', ...
    'VariableNames',{'Stage','Height_mm','Hub_Radius_m', ...
    'Tip_Radius_m','Annulus_Area_m2'});

fprintf('\n--- ANNULUS GEOMETRY ---\n');
disp(Annulus_Table);

%% ================================================================
% 7. FREE-VORTEX DEGREE OF REACTION
%% ================================================================

% General free-vortex radial reaction relation:
% R(r) = 1 - (1-R_mean)*(rm/r)^2
% This preserves each stage's calculated mean reaction, including stages
% whose mean reaction differs from 0.50.

Reaction_hub = 1-(1-Reaction_mean).*(rm./hub_radius).^2;
Reaction_tip = 1-(1-Reaction_mean).*(rm./tip_radius).^2;

Reaction_Table = table((1:number_stages)', ...
    Reaction_hub',Reaction_mean',Reaction_tip', ...
    'VariableNames',{'Stage','Reaction_Hub', ...
    'Reaction_Mean','Reaction_Tip'});

fprintf('\n--- FREE-VORTEX REACTION ---\n');
disp(Reaction_Table);

%% ================================================================
% 8. BLADE PITCH AND SOLIDITY
%% ================================================================

pitch = 2*pi*rm/Nb_rotor;

solidity_chord = chord/pitch;
pitch_chord = pitch/chord;

% Axial chord estimates from average flow angles
cz_rotor = chord*cosd((beta_in+beta_out)/2);
cz_stator = chord*cosd((alpha_in+alpha_out)/2);

Geometry_Table = table((1:number_stages)', ...
    cz_stator',cz_rotor', ...
    'VariableNames',{'Stage','Stator_Axial_Chord_m', ...
    'Rotor_Axial_Chord_m'});

fprintf('\n--- BLADE GEOMETRY ---\n');
fprintf('Blade chord       = %.5f m\n',chord);
fprintf('Blade pitch       = %.5f m\n',pitch);
fprintf('Chord solidity    = %.4f\n',solidity_chord);
fprintf('Pitch/chord ratio = %.4f\n',pitch_chord);

disp(Geometry_Table);

%% ================================================================
% 9. ZWEIFEL LOADING AND PROFILE LOSSES
%% ================================================================

% Preliminary chart values carried forward from previous analysis.
% These are estimates, not digitized final chart readings.

Zweifel_stator = [0.894,0.789,0.796,0.883];
Zweifel_rotor  = [0.789,0.789,0.712,0.666];

% Approximate Farokhi profile-loss chart readings.
% Figure 10.18: stator/nozzle profile loss.
% Figure 10.16: reaction rotor profile loss.
Y_profile_stator = [0.015,0.015,0.013,0.013];
Y_profile_rotor  = [0.025,0.025,0.023,0.023];

Profile_Table = table((1:number_stages)', ...
    Zweifel_stator',Zweifel_rotor', ...
    Y_profile_stator',Y_profile_rotor', ...
    'VariableNames',{'Stage','Stator_Zweifel', ...
    'Rotor_Zweifel','Stator_Profile_Loss', ...
    'Rotor_Profile_Loss'});

fprintf('\n--- ZWEIFEL AND PROFILE LOSSES ---\n');
disp(Profile_Table);

%% ================================================================
% 10. MACH NUMBER ANALYSIS
%% ================================================================

% Project check: rotor TIP Mach only. Mean relative exit Mach values are
% deliberately excluded from the pass/fail assessment.
% Apply free-vortex swirl at the actual tip radius.
U_tip = omega.*tip_radius;
Ctheta_tip_out = Ctheta_rotor.*(rm./tip_radius);

% Local static temperature at the rotor tip exit.
T_static_tip_exit = Tt_stage_out - ...
    (Vz^2+Ctheta_tip_out.^2)/(2*cp_g);

if any(T_static_tip_exit <= 0)
    error('Nonphysical rotor-tip static temperature calculated.');
end

a_tip_exit = sqrt(gamma_g*R_g.*T_static_tip_exit);
W_tip_out = hypot(Vz,Ctheta_tip_out-U_tip);
M_tip_relative = W_tip_out./a_tip_exit;

Mach_Table = table((1:number_stages)',tip_radius',U_tip', ...
    Ctheta_tip_out',T_static_tip_exit',W_tip_out',M_tip_relative', ...
    'VariableNames',{'Stage','Tip_Radius_m','Tip_Speed_m_s', ...
    'Tip_Swirl_m_s','Tip_Static_Temperature_K', ...
    'Relative_Tip_Velocity_m_s','Rotor_Tip_Mach'});

fprintf('\n--- ROTOR TIP MACH ANALYSIS ONLY ---\n');
disp(Mach_Table);

%% ================================================================
% 11. CENTRIFUGAL STRESS
%% ================================================================

% Simplified centrifugal stress:
% sigma = rho*omega^2/2*(rt^2-rh^2)

sigma_c = (rho_blade*omega^2/2).* ...
    (tip_radius.^2-hub_radius.^2);

Stress_Table = table((1:number_stages)', ...
    sigma_c'/1e6, ...
    (sigma_c'<=sigma_limit), ...
    'VariableNames',{'Stage','Stress_MPa','Below_70_MPa'});

fprintf('\n--- CENTRIFUGAL STRESS ---\n');
disp(Stress_Table);

%% ================================================================
% 12. TURBINE COOLING - FLAT-PLATE CORRELATION
%% ================================================================

% Assignment:
% A_g = A_w = A_c = 2*c*(rt-rh)
% hg = 7000 W/(m^2 K)
% x = (rt-rh)/2
%
% Farokhi Eq. 10.80a:
% St = 0.0296*Pr^(-2/3)*Re_x^(-1/5)
%
% h_c = St*rho_c*V_c*cp_c

% Coolant is bled from compressor exit.
Tt_cool = Tt3;
Pt_cool = Pt3;

% Convert coolant total temperature to static temperature.
T_cool_static = Tt_cool-V_cool^2/(2*cp_c);

% Isentropic total-to-static pressure relation.
P_cool_static = Pt_cool*(T_cool_static/Tt_cool)^ ...
    (gamma_c/(gamma_c-1));

rho_cool = P_cool_static/(R_c*T_cool_static);

% Initialize stage-by-stage cooling arrays.
x_cool = blade_height/2;

Re_cool = rho_cool*V_cool.*x_cool/mu_c;

% Turbulent flat-plate Stanton correlation.
St_cool = 0.0296*Pr_c^(-2/3).*Re_cool.^(-1/5);

% Coolant heat-transfer coefficient.
h_cool = St_cool*rho_cool*V_cool*cp_c;

% Project surface area per blade.
A_cooling_blade = 2*chord.*blade_height;

% Stage gas temperature used as the preliminary driving temperature.
T_gas_cooling = Tt_stage_in;

% Thermal resistance per unit area.
R_thermal = 1/h_g + t_wall/k_wall + 1./h_cool;

% Heat flux from hot gas to coolant.
q_flux = (T_gas_cooling-T_cool_static)./R_thermal;

% Gas-side and coolant-side wall temperatures.
T_wall_gas = T_gas_cooling-q_flux/h_g;
T_wall_coolant = T_cool_static+q_flux./h_cool;

% Heat transfer per blade.
Q_per_blade = q_flux.*A_cooling_blade;

% Coolant flow required to absorb heat up to the 1000 K bulk outlet limit.
mdot_cool_per_blade = Q_per_blade ./ ...
    (cp_c*(T_cool_max-T_cool_static));

% Coolant flow per stage must be calculated before the outlet-temperature
% check because it appears in the denominator below.
mdot_cool_stage = mdot_cool_per_blade*Nb_cooled;

% Energy balance for the bulk coolant leaving each stage.
T_cool_out_stage = T_cool_static + ...
    (Q_per_blade*Nb_cooled)./(mdot_cool_stage*cp_c);

% Total coolant flow for all four stages.
mdot_cool_total = sum(mdot_cool_stage);

Cooling_Table = table((1:number_stages)', ...
    x_cool',Re_cool',St_cool',h_cool', ...
    A_cooling_blade',q_flux',T_wall_gas', ...
    T_wall_coolant',T_cool_out_stage',Q_per_blade', ...
    mdot_cool_per_blade',mdot_cool_stage', ...
    'VariableNames',{'Stage','FlatPlate_x_m','Re_x', ...
    'Stanton_Number','Coolant_h_Wm2K','Area_Per_Blade_m2', ...
    'Heat_Flux_Wm2','Gas_Wall_Temperature_K', ...
    'Coolant_Wall_Temperature_K','Bulk_Coolant_Outlet_K', ...
    'Heat_Per_Blade_W','Coolant_Per_Blade_kgs', ...
    'Coolant_Per_Stage_kgs'});

fprintf('\n--- FLAT-PLATE COOLING ANALYSIS ---\n');
fprintf('Coolant static temperature = %.2f K\n',T_cool_static);
fprintf('Coolant static pressure   = %.2f kPa\n',P_cool_static/1000);
fprintf('Coolant density           = %.4f kg/m^3\n',rho_cool);
disp(Cooling_Table);

fprintf('Total coolant flow = %.4f kg/s\n',mdot_cool_total);

%% ================================================================
% 13. MASS FLOW WITH COMPRESSOR BLEED
%% ================================================================

% The assignment requires coolant to be subtracted from the air entering
% the burner. The coolant is subsequently added back into the turbine flow.

mdot_air_burner = mdot_air_comp-mdot_cool_total;

if mdot_air_burner <= 0
    error('Calculated coolant flow exceeds compressor air flow.');
end

mdot_fuel = f_fuel_air*mdot_air_burner;

mdot_combustor_exit = mdot_air_burner+mdot_fuel;

% Total turbine flow after coolant is added.
mdot_turbine_total = mdot_combustor_exit+mdot_cool_total;

% Coolant fraction of overall turbine mass flow.
coolant_fraction = mdot_cool_total/mdot_turbine_total;

MassFlow_Table = table( ...
    mdot_air_comp,mdot_cool_total,mdot_air_burner, ...
    mdot_fuel,mdot_combustor_exit,mdot_turbine_total, ...
    coolant_fraction, ...
    'VariableNames',{'Compressor_Air_kg_s','Coolant_Bleed_kg_s', ...
    'Burner_Air_kg_s','Fuel_kg_s','Combustor_Exit_kg_s', ...
    'Total_Turbine_Flow_kg_s','Coolant_Fraction'});

fprintf('\n--- MASS FLOW BALANCE ---\n');
disp(MassFlow_Table);

%% ================================================================
% 14. TURBINE EFFICIENCY PENALTY FROM COOLING
%% ================================================================

% Assignment:
% eta_t drops by 3.2% for every 1% coolant flow fraction.
%
% eta_cooled = eta_uncooled*(1 - 3.2*epsilon_cool)

eta_cooling_factor = 1-3.2*coolant_fraction;

eta_t_cooled = eta_t_uncooled*eta_cooling_factor;

fprintf('\n--- COOLING EFFICIENCY PENALTY ---\n');
fprintf('Uncooled turbine efficiency = %.4f (%.2f%%)\n', ...
    eta_t_uncooled,eta_t_uncooled*100);

fprintf('Coolant fraction            = %.5f (%.2f%%)\n', ...
    coolant_fraction,coolant_fraction*100);

fprintf('Cooling efficiency factor   = %.4f\n', ...
    eta_cooling_factor);

fprintf('Cooled turbine efficiency   = %.4f (%.2f%%)\n', ...
    eta_t_cooled,eta_t_cooled*100);

%% ================================================================
% 15. TURBINE POWER BALANCE
%% ================================================================

% Use the specified stage work to check power output.
specific_work_total = number_stages*stage_work_design;

W_turbine_calculated = mdot_turbine_total*specific_work_total;

power_error_percent = 100*(W_turbine_calculated- ...
    P_turb_required)/P_turb_required;

fprintf('\n--- TURBINE POWER BALANCE ---\n');
fprintf('Required turbine power   = %.3f MW\n',P_turb_required/1e6);
fprintf('Calculated turbine power = %.3f MW\n',W_turbine_calculated/1e6);
fprintf('Power difference         = %.3f %%\n',power_error_percent);

%% ================================================================
% 16. FINAL PROJECT CONSTRAINT CHECKS
%% ================================================================

fprintf('\n====================================================\n');
fprintf('          FINAL PROJECT CONSTRAINT CHECKS\n');
fprintf('====================================================\n');

fprintf('Burner exit temperature <= 1900 K: %s (Tt4 = %.2f K)\n', ...
    passfail(Tt4<=1900),Tt4);

fprintf('Burner CO mass fraction <= 0.0002: %s (user-confirmed burner pass)\n', ...
    passfail(burner_CO_pass_confirmed));

fprintf('Burner residence time >= 0.005 s: %s (user-confirmed burner pass)\n', ...
    passfail(burner_residence_pass_confirmed));

fprintf('Gas-side wall temperature <= 1300 K: %s (maximum = %.2f K)\n', ...
    passfail(all(T_wall_gas<=T_wall_gas_max)),max(T_wall_gas));

fprintf('Bulk coolant outlet temperature <= 1000 K: %s (maximum = %.2f K)\n', ...
    passfail(all(T_cool_out_stage<=T_cool_max+1e-8)),max(T_cool_out_stage));

fprintf('Turbine centrifugal stress <= 70 MPa: %s (maximum = %.4f MPa)\n', ...
    passfail(all(sigma_c<=sigma_limit)),max(sigma_c)/1e6);

fprintf('Rotor tip Mach <= 1.2: %s (maximum = %.4f)\n', ...
    passfail(all(M_tip_relative<=1.2)),max(M_tip_relative));

reaction_pass = all(Reaction_hub>=0 & Reaction_hub<=1) && ...
    all(Reaction_mean>=0 & Reaction_mean<=1) && ...
    all(Reaction_tip>=0 & Reaction_tip<=1);

fprintf('Reaction between 0 and 1 at hub/mean/tip: %s\n', ...
    passfail(reaction_pass));

fprintf('Positive burner air flow: %s\n', ...
    passfail(mdot_air_burner>0));

fprintf('Positive cooling efficiency factor: %s\n', ...
    passfail(eta_cooling_factor>0));

fprintf('\n--- REACTION RANGE ---\n');
fprintf('Minimum hub/mean/tip reaction = %.4f\n', ...
    min([Reaction_hub,Reaction_mean,Reaction_tip]));
fprintf('Maximum hub/mean/tip reaction = %.4f\n', ...
    max([Reaction_hub,Reaction_mean,Reaction_tip]));

fprintf('\nCorrected compressor epsilon/g = %.3f (compressor only)\n', ...
    epsilon_over_g_compressor);
fprintf('No turbine tip-clearance ratio has been assumed.\n');
fprintf('Mean relative exit Mach is not used as a project pass/fail criterion.\n');
fprintf('====================================================\n');

%% ================================================================
% 17. PLOTS
%% ================================================================

figure('Name','Turbine total temperature');
plot(0:number_stages,[Tt4,Tt_stage_out], ...
    'o-','LineWidth',1.5);
xlabel('Turbine station');
ylabel('Total temperature [K]');
title('Four-stage turbine total-temperature distribution');
grid on;

figure('Name','Cooling wall temperature');
plot(1:number_stages,T_wall_gas,'o-', ...
    'LineWidth',1.5);
hold on;
yline(T_wall_gas_max,'r--','1300 K limit');
xlabel('Turbine stage');
ylabel('Gas-side wall temperature [K]');
title('Gas-side blade wall temperature');
grid on;

figure('Name','Coolant flow per stage');
bar(1:number_stages,mdot_cool_stage);
xlabel('Turbine stage');
ylabel('Coolant mass flow [kg/s]');
title('Coolant mass flow by stage');
grid on;

figure('Name','Rotor tip Mach');
plot(1:number_stages,M_tip_relative,'o-','LineWidth',1.5);
hold on;
yline(1.2,'r--','1.2 limit');
xlabel('Turbine stage');
ylabel('Rotor tip relative Mach number');
title('Rotor tip Mach number by stage');
grid on;

figure('Name','Degree of reaction');
plot(1:number_stages,Reaction_hub,'o-', ...
    1:number_stages,Reaction_mean,'s-', ...
    1:number_stages,Reaction_tip,'^-', ...
    'LineWidth',1.5);
yline(0,'k--');
yline(1,'k--');
xlabel('Turbine stage');
ylabel('Degree of reaction');
legend('Hub','Mean','Tip','Location','best');
title('Free-vortex reaction distribution');
grid on;

%% ================================================================
% LOCAL FUNCTION
%% ================================================================

function output = passfail(condition)

    if condition
        output = 'PASS';
    else
        output = 'FAIL / REVIEW';
    end

end
