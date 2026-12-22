%% AE 430 - Inlet and Nozzle Design
% Sections 5 and 11.5

%% Initial Conditions
P0 = 23000;                % Ambient pressure [Pa]
T0 = 220;                  % Ambient temperature [K]
V0 = 250;                  % Flight velocity [m/s]
mdotAir = 345;             % Air mass flow rate [kg/s]
target = 350000;           % Required thrust [N]
gammaAir = 1.4;
Rair = 287;                % Gas constant [J/(kg*K)]
recovery = 0.98;           % Inlet pressure recovery
A2 = 3.8494;               % Compressor inlet area [m^2]
hubTip2 = 0.40;
MachLip = 0.90;
Lid = 0.50;                % Inlet diffuser length [m]
cowlExtra = 0.050;
lipCp = [0 0];
CzInitial = 250;
CzRefined = 225;

% Diffuser performance chart
% Farokhi Figure 6.11(c)
chartAR = 1.25;
chartCPR = 0.40;
chartLengthRatio = 2;

%% Turbine Exit Conditions
Tt5 = 1444.58;             % Total temperature [K]
Pt5 = 291317.926;          % Total pressure [Pa]
mdot5 = 355.696;           % Gas mass flow rate [kg/s]
A5 = 2.1646;               % Turbine exit area [m^2]
V5 = 250;                  % Axial velocity [m/s]
P5reported = 269155;
rho5reported = 0.65729;
turbinePR = 3.0731;
Pt4table3 = 877330;
fuelMeasured = [];
hubTip5 = 0.70;
gammaGas = 1.30;
cpGas = 1250;
Rgas = cpGas*(gammaGas-1)/gammaGas;
etaN = 0.95;               % Nozzle efficiency
taper = 30;
angles = [6 7 8 9 10 15];

%% Engine Dimensions and Cost Function Inputs
Qfuel = 43e6;              % Fuel heating value [J/kg]
spools = 1;
Lstack = 4.10;             % Compressor blade stack [m]
Lspacing = 0;              % Row spacing currently excluded
Lbd = 0.30;                % Burner diffuser length [m]
Lb = 1.00;                 % Burner length [m]
Lt = 1.00;                 % Turbine length [m]
otherArea = 0;
showPlots = true;
assert(all([P0 T0 V0 mdotAir target Tt5 Pt5 mdot5 ...
    A5 A2 V5 Qfuel turbinePR] > 0));
assert(recovery > 0 && recovery <= 1);
assert(etaN > 0 && etaN <= 1);
assert(all([hubTip2 hubTip5] >= 0) && ...
    all([hubTip2 hubTip5] < 1));
assert(MachLip > 0 && MachLip < 1);
assert(taper > 0 && taper < 90);
assert(all(angles > 0 & angles < 90));
assert(sum(angles == 6) == 1 && sum(angles == 8) == 1);
assert(numel(lipCp) == 2 && Lspacing >= 0 && otherArea >= 0);

%% 5.1 Capture Area and Compressor Matching
rho0 = P0/(Rair*T0);
a0 = sqrt(gammaAir*Rair*T0);
M0 = V0/a0;
q0 = 0.5*rho0*V0^2;
A0 = mdotAir/(rho0*V0);
r0 = sqrt(A0/pi);
Tt0 = T0*(1+(gammaAir-1)*M0^2/2);
Pt0 = P0*(Tt0/T0)^(gammaAir/(gammaAir-1));
Tt2 = Tt0;
Pt2 = recovery*Pt0;

% Isentropic flow relations
tauAir = @(M) 1+(gammaAir-1)*M.^2/2;
staticT = @(M) Tt0./tauAir(M);
staticP = @(M,Pt) Pt./tauAir(M).^(gammaAir/(gammaAir-1));
airSpeed = @(M) M.*sqrt(gammaAir*Rair*staticT(M));
airRho = @(M,Pt) staticP(M,Pt)./(Rair*staticT(M));
airFlux = @(M,Pt) airRho(M,Pt).*airSpeed(M);
airArea = @(M,Pt) mdotAir./airFlux(M,Pt);
airState = @(M,Pt) struct( ...
    'M',M, ...
    'T',staticT(M), ...
    'P',staticP(M,Pt), ...
    'rho',airRho(M,Pt), ...
    'V',airSpeed(M), ...
    'A',airArea(M,Pt));

% Solve for compressor face Mach number
assert(A2*airFlux(1,Pt2) > mdotAir, ...
    'Increase compressor face area for subsonic flow.');
faceMach = @(area) fzero( ...
    @(u) area*airFlux(u,Pt2)-mdotAir,[0 1]);
lip = airState(MachLip,Pt0);
face = airState(faceMach(A2),Pt2);
trialLip = airState(0.75,Pt0);
assert(abs(face.A-A2) < 1e-6);

fprintf('\nSECTION 5 - INLET AND NOZZLE\n');
fprintf('Capture Area = %.4f m^2\n',A0);
fprintf('Capture Radius = %.4f m\n',r0);
fprintf('Capture Diameter = %.4f m\n',2*r0);
fprintf('Freestream Mach Number = %.4f\n',M0);
fprintf('Lip Area at Mach 0.75 = %.4f m^2\n',trialLip.A);
fprintf('Diffuser Pressure Rise = %.4f kPa\n', ...
    (face.P-lip.P)/1000);

% Table 6
Table6 = table( ...
    [0;1;2], ...
    [A0;lip.A;face.A], ...
    [M0;lip.M;face.M], ...
    [V0;lip.V;face.V], ...
    [P0;lip.P;face.P]/1000, ...
    [T0;lip.T;face.T], ...
    [Pt0;Pt0;Pt2]/1000, ...
    [Tt0;Tt0;Tt2], ...
    'VariableNames', ...
    {'Station','Area_m2','Mach','V_ms', ...
    'P_kPa','T_K','Pt_kPa','Tt_K'});

disp('Table 6 - Inlet Conditions');
disp(Table6);

%% 5.2 Diffuser Geometry and Cowl Forces
% Larger diffuser comparison
chartFaceArea = @(M) chartAR*airArea(M,Pt0);
chartFaceP = @(M) staticP( ...
    faceMach(chartFaceArea(M)),Pt2);
residual = @(M) ...
    (chartFaceP(M)-staticP(M,Pt0))./ ...
    (0.5*gammaAir*staticP(M,Pt0).*M.^2)-chartCPR;
Mchart = fzero(residual,[0.55 0.75]);
lipB = airState(Mchart,Pt0);
faceB = airState(faceMach(chartAR*lipB.A),Pt2);
assert(abs(faceB.A-chartAR*lipB.A) < 1e-6);
lips = [lip lipB];
faces = [face faceB];
diffuserRows = cell(2,1);

for k = 1:2
    s1 = lips(k);
    s2 = faces(k);

    % Compressor face tip and hub radius
    rt2 = sqrt(s2.A/(pi*(1-hubTip2^2)));
    rh = hubTip2*rt2;

    % Inlet lip radius
    rt1 = sqrt(s1.A/pi+rh^2);
    gap = rt1-rh;
    dr = rt2-rt1;

    % Diffuser length
    if k == 1
        L = Lid;
    else
        Lmean = chartLengthRatio*gap;
        L = Lmean-dr^2/(4*Lmean);
    end

    assert(L > 0 && gap > 0);

    % Cowl area
    Acowl = pi*(max(rt1,rt2)+cowlExtra)^2;
    Alip = Acowl-pi*rt1^2;
    assert(Alip > 0);

    % Additive drag
    Dadd = mdotAir*(s1.V-V0)+(s1.P-P0)*s1.A;

    % Lip suction force
    Flip = -lipCp(k)*q0*Alip;

    % Area ratio and pressure recovery
    AR = s2.A/s1.A;
    CPR = (s2.P-s1.P)/(0.5*s1.rho*s1.V^2);
    LmeanRatio = (L+hypot(L,dr))/(2*gap);
    CpCancel = -Dadd/(q0*Alip);
    diffuserRows{k} = struct( ...
        'M1',s1.M, ...
        'M2',s2.M, ...
        'A1_m2',s1.A, ...
        'A2_m2',s2.A, ...
        'Hub_m',rh, ...
        'Tip1_m',rt1, ...
        'Tip2_m',rt2, ...
        'ARminus1',AR-1, ...
        'LmeanOverGap',LmeanRatio, ...
        'CPR',CPR, ...
        'Lid_m',L, ...
        'Cowl_m2',Acowl, ...
        'Dadd_N',Dadd, ...
        'Flip_N',Flip, ...
        'CpCancel',CpCancel, ...
        'HalfDrag_N',0.5*Dadd);
end

diffuser = vertcat(diffuserRows{:});
Table6a = struct2table(diffuser);
Table6a.Properties.RowNames = {'Reference';'Larger'};

disp('Table 6a - Diffuser Comparison');
disp(Table6a);
fprintf('Increase in compressor face area = %.2f percent\n', ...
    100*(faceB.A/A2-1));
assert(abs(diffuser(2).CPR-chartCPR) < 1e-6);
inletLoss = [diffuser(1:2).Dadd_N] ...
    -[diffuser(1:2).Flip_N];

%% 5.3 Turbine Discharge and Nozzle Sizing
% Fuel mass flow rate assuming all coolant returns
if isempty(fuelMeasured)
    mdotFuel = mdot5-mdotAir;
else
    mdotFuel = fuelMeasured;
end

assert(isscalar(mdotFuel) && mdotFuel > 0);

% Fuel-to-air ratio
f = mdotFuel/mdotAir;

% Turbine exit static temperature
T5 = Tt5-V5^2/(2*cpGas);
assert(T5 > 0);

% Turbine exit Mach number
M5 = V5/sqrt(gammaGas*Rgas*T5);

% Static pressure
P5ideal = Pt5*(T5/Tt5)^(gammaGas/(gammaGas-1));

% Continuity equation
flowCheck = rho5reported*V5*A5;
Table6b = table( ...
    Tt5, ...
    Pt5/1000, ...
    mdot5, ...
    A5, ...
    mdotFuel, ...
    f, ...
    'VariableNames', ...
    {'Tt5_K','Pt5_kPa','Gas_kgs','A5_m2', ...
    'Fuel_kgs','FuelAirRatio'});

disp('Table 6b - Turbine Exit Conditions');
disp(Table6b);
fprintf('Fuel Mass Flow Rate = %.4f kg/s\n',mdotFuel);
fprintf('Fuel to Air Ratio = %.6f\n',f);
fprintf('Calculated Mass Flow Rate = %.5f kg/s\n',flowCheck);
fprintf('Mass Flow Difference = %.5f kg/s\n', ...
    flowCheck-mdot5);

fprintf('Reported Static Pressure = %.3f kPa\n', ...
    P5reported/1000);

fprintf('Calculated Static Pressure = %.3f kPa\n', ...
    P5ideal/1000);

%% 5.4 Choking and Expansion
% No pressure loss between turbine and nozzle
Pt7 = Pt5;
Tt7 = Tt5;

% Nozzle pressure ratio
NPR = Pt7/P0;

% Critical pressure ratio
criticalNPR = ((gammaGas+1)/2)^(gammaGas/(gammaGas-1));
assert(NPR > criticalNPR, ...
    'The nozzle is not choked.');

% Throat conditions
M8 = 1;
T8 = 2*Tt7/(gammaGas+1);
P8 = Pt7*(T8/Tt7)^(gammaGas/(gammaGas-1));
V8 = sqrt(gammaGas*Rgas*T8);
rho8 = P8/(Rgas*T8);
A8 = mdot5/(rho8*V8);
throat = struct( ...
    'M',M8, ...
    'T',T8, ...
    'P',P8, ...
    'rho',rho8, ...
    'V',V8, ...
    'A',A8);

% Nozzle exit conditions
P9 = P0;
T9s = Tt7*(P9/Pt7)^((gammaGas-1)/gammaGas);
V9 = sqrt(2*etaN*cpGas*(Tt7-T9s));
T9 = Tt7-V9^2/(2*cpGas);
rho9 = P9/(Rgas*T9);
A9 = mdot5/(rho9*V9);
M9 = V9/sqrt(gammaGas*Rgas*T9);
assert(M9 > 1 && A9 > A8 && A5 > A8);

fprintf('Nozzle Pressure Ratio = %.4f\n',NPR);
fprintf('Critical Pressure Ratio = %.4f\n',criticalNPR);
disp('Nozzle is choked');
Table6c = table( ...
    [5;8;9], ...
    [T5;T8;T9], ...
    [P5reported;P8;P9]/1000, ...
    [V5;V8;V9], ...
    [M5;M8;M9], ...
    [A5;A8;A9], ...
    'VariableNames', ...
    {'Station','T_K','P_kPa','V_ms','Mach','Area_m2'});

disp('Table 6c - Nozzle Flow Conditions');
disp(Table6c);

%% 5.5 Nozzle Geometry and Thrust
% Turbine exit radii
rt5 = sqrt(A5/(pi*(1-hubTip5^2)));
rh5 = hubTip5*rt5;

% Throat and exit radii
r8 = sqrt(A8/pi);
r9 = sqrt(A9/pi);

% Nozzle lengths
Lconv = max(rh5,rt5-r8)/tand(taper);
Ldiv = (r9-r8)./tand(angles);
Ln = Lconv+Ldiv;

% Angularity correction
CA = (1+cosd(angles))/2;

% Ram drag
ramDrag = mdotAir*V0;

% Pressure thrust
pressureThrust = (P9-P0)*A9;

% Axial reference thrust
Faxial = mdot5*V9-ramDrag+pressureThrust;

% Uninstalled thrust
Funinst = CA*mdot5*V9-ramDrag+pressureThrust;

% Installed thrust
F = Funinst-inletLoss(1);
Flarge = Funinst-inletLoss(2);

fprintf('Turbine Hub Radius = %.4f m\n',rh5);
fprintf('Turbine Tip Radius = %.4f m\n',rt5);
fprintf('Throat Radius = %.4f m\n',r8);
fprintf('Exit Radius = %.4f m\n',r9);
fprintf('Exit to Throat Area Ratio = %.4f\n',A9/A8);
fprintf('Converging Length = %.4f m\n',Lconv);
fprintf('Ram Drag = %.3f kN\n',ramDrag/1000);
fprintf('Axial Thrust = %.3f kN\n',Faxial/1000);
Table6d = table( ...
    angles', ...
    Ldiv', ...
    Ln', ...
    Funinst'/1000, ...
    F'/1000, ...
    Flarge'/1000, ...
    F'-target, ...
    (F' >= target), ...
    'VariableNames', ...
    {'Angle_deg','Ldiv_m','Ln_m','Uninstalled_kN', ...
    'Installed_kN','Larger_kN','Margin_N','MeetsThrust'});

disp('Table 6d - Nozzle Thrust Comparison');
disp(Table6d);

%% 11.5.1 Effect on Engine Length and Cost
i6 = find(angles == 6);
i8 = find(angles == 8);
idx = [i6 i8];

% Total engine length
Lengine = Lid+Lstack+Lspacing+Lbd+Lb+Lt+Ln;

% Maximum cross-sectional area
Amax = max([diffuser(1).Cowl_m2 pi*rt5^2 A9 otherArea]);

% Overall efficiency
etaOverall = F*V0/(mdotFuel*Qfuel);
assert(all(etaOverall > 0));

% Cost function
fc = (3+spools)*sqrt(Amax*Lengine)./etaOverall.^2;

% Percent reduction in cost
saving = 100*(1-fc(i8)/fc(i6));
Table11_5a = table( ...
    angles(idx)', ...
    Ln(idx)', ...
    Lid+Ln(idx)', ...
    Lengine(idx)', ...
    F(idx)'/1000, ...
    (F(idx)'-target)/1000, ...
    100*etaOverall(idx)', ...
    fc(idx)', ...
    'VariableNames', ...
    {'Angle_deg','Nozzle_m','InletNozzle_m', ...
    'Engine_m','Installed_kN','Margin_kN', ...
    'Efficiency_pct','Cost'});

disp('Table 11.5a - Nozzle Refinement');
disp(Table11_5a);
fprintf('Reduction in Length = %.4f m\n', ...
    Ln(i6)-Ln(i8));

fprintf('Cost Reduction = %.3f percent\n',saving);
if Lspacing == 0

    fprintf('Compressor row spacing is excluded.\n');
end

%% 11.5.2 Pressure Margin and Design Limits
% Minimum velocity required for 350 kN
minSpeed = (target+ramDrag+inletLoss(1))/(mdot5*CA(i8));
base = 1-minSpeed^2/(2*etaN*cpGas*Tt7);
assert(base > 0);

% Minimum nozzle inlet total pressure
PtMin = P0*base^(-gammaGas/(gammaGas-1));
pressureMargin = Pt7-PtMin;
Pt4implied = Pt5*turbinePR;

% Compare reported turbine pressure with Table 3
pressures = [Pt5;Pt4table3/turbinePR];
assert(all(pressures/P0 > criticalNPR));
Vcases = sqrt(2*etaN*cpGas*Tt5* ...
    (1-(P0./pressures).^((gammaGas-1)/gammaGas)));
Fcases = mdot5*Vcases*CA(idx)-ramDrag-inletLoss(1);
Table11_5b = table( ...
    pressures/1000, ...
    Fcases(:,1)/1000, ...
    Fcases(:,2)/1000, ...
    'VariableNames', ...
    {'Pt5_kPa','Thrust6_kN','Thrust8_kN'});
Table11_5b.Properties.RowNames = ...
    {'TurbineData';'Table3Pressure'};

disp('Table 11.5b - Pressure Sensitivity');
disp(Table11_5b);
fprintf('Calculated Pt4 = %.3f kPa\n',Pt4implied/1000);
fprintf('Table 3 Pt4 = %.3f kPa\n',Pt4table3/1000);
fprintf('Minimum Pt7 = %.3f kPa\n',PtMin/1000);
fprintf('Pressure Margin = %.3f kPa\n',pressureMargin/1000);
fprintf('Pressure Margin = %.3f percent\n', ...
    100*pressureMargin/Pt7);
assert(max(abs(Fcases(1,:)-F(idx))) < 1e-5);

% Maximum nozzle half-angle
cosLimit = 2*(target+ramDrag+inletLoss)/(mdot5*V9)-1;
angleLimit = [NaN NaN];
valid = abs(cosLimit) <= 1;
angleLimit(valid) = acosd(cosLimit(valid));

fprintf('Maximum Half Angle = %.3f degrees\n', ...
    angleLimit(1));

fprintf('Maximum Half Angle for Larger Inlet = %.3f degrees\n', ...
    angleLimit(2));

%% 11.5.3 Compressor Face Matching
speeds = [face.V;CzInitial;CzRefined];

% Static temperature
Tface = Tt2-(gammaAir-1)*speeds.^2/(2*gammaAir*Rair);
assert(all(Tface > 0) && all(speeds > 0));

% Static pressure
Pface = Pt2*(Tface/Tt2).^(gammaAir/(gammaAir-1));

% Mass flux
flux = speeds.*Pface./(Rair*Tface);

% Required compressor inlet area
neededArea = mdotAir./flux;

% Mass flow through original area
fixedAreaFlow = A2*flux;
Table11_5c = table( ...
    speeds, ...
    neededArea, ...
    fixedAreaFlow, ...
    mdotAir-fixedAreaFlow, ...
    'VariableNames', ...
    {'Speed_ms','RequiredArea_m2', ...
    'FixedAreaFlow_kgs','Shortfall_kgs'});
Table11_5c.Properties.RowNames = ...
    {'InletSolution';'Initial25';'Refined23'};

disp('Table 11.5c - Compressor Face Matching');
disp(Table11_5c);
assert(abs(fixedAreaFlow(1)-mdotAir) < 1e-5);

fprintf('Required Area Increase = %.3f percent\n', ...
    100*(neededArea(3)/A2-1));

%% Store Results
InletNozzle = struct( ...
    'CaptureArea_m2',A0, ...
    'CaptureRadius_m',r0, ...
    'Inlet',Table6, ...
    'Diffusers',Table6a, ...
    'Turbine',Table6b, ...
    'NozzleStates',Table6c, ...
    'AngleSweep',Table6d, ...
    'Refinement',Table11_5a, ...
    'Sensitivity',Table11_5b, ...
    'Matching',Table11_5c, ...
    'CostSaving_pct',saving, ...
    'MinimumPt7_Pa',PtMin, ...
    'PressureMargin_Pa',pressureMargin, ...
    'MaxAngle_deg',angleLimit, ...
    'Radii_m',[rh5 rt5 r8 r9], ...
    'Installed8_N',F(i8), ...
    'Installed6_N',F(i6));

%% Nozzle Geometry Plot
if showPlots
    fraction = linspace(0,1,151);
    x = Lconv*fraction;
    hub = rh5*(1-fraction);
    openArea = (1-fraction)*A5+fraction*A8;
    casing = sqrt(hub.^2+openArea/pi);
    figure('Name','Nozzle Geometry','Color','w');
    plot([x Ln(i8)],[casing r9],'LineWidth',2);
    hold on;
    plot(x,hub,'LineWidth',2);
    plot([0 Ln(i8)],[0 0],'k--');
    plot([Lconv Lconv],[0 r8],'k:');
    axis equal;
    grid on;
    xlabel('Axial Distance from Turbine Exit (m)');
    ylabel('Radius (m)');
    title('Nozzle Geometry at 8 Degree Half Angle');
    legend('Outer Wall','Centerbody','Axis', ...
        'Throat','Location','best');
    hold off;

    %% Installed Thrust vs Nozzle Half Angle
    sweep = linspace(min(angles),max(angles),201);
    Fcurve = mdot5*V9*(1+cosd(sweep))/2 ...
        -ramDrag+pressureThrust;
    figure('Name','Installed Thrust','Color','w');
    plot(sweep,(Fcurve-inletLoss(1))/1000, ...
        'LineWidth',2);
    hold on;
    plot(sweep,(Fcurve-inletLoss(2))/1000, ...
        '--','LineWidth',2);
    plot(sweep,ones(size(sweep))*target/1000, ...
        'k:','LineWidth',1.5);
    plot(angles(idx),F(idx)/1000, ...
        'ko','MarkerFaceColor','w');
    xlabel('Nozzle Half Angle (degrees)');
    ylabel('Installed Thrust (kN)');
    title('Installed Thrust vs Nozzle Half Angle');
    grid on;
    legend('Reference Inlet','Larger Inlet', ...
        'Required Thrust','6 and 8 Degrees', ...
        'Location','best');
    hold off;
end

%% Final Results
fprintf('\nFINAL RESULTS\n');
fprintf('Capture Area = %.4f m^2\n',A0);
fprintf('Capture Radius = %.4f m\n',r0);
fprintf('Fuel Mass Flow Rate = %.3f kg/s\n',mdotFuel);
fprintf('Fuel to Air Ratio = %.6f\n',f);
fprintf('Nozzle Exit Velocity = %.2f m/s\n',V9);
fprintf('Nozzle Exit Mach Number = %.4f\n',M9);
fprintf('Initial Thrust = %.2f kN\n',F(i6)/1000);
fprintf('Refined Thrust = %.2f kN\n',F(i8)/1000);
fprintf('Initial Cost Function = %.2f\n',fc(i6));
fprintf('Refined Cost Function = %.2f\n',fc(i8));
fprintf('Cost Reduction = %.2f percent\n',saving);
fprintf('Table 3 Pressure Case Thrust = %.2f kN\n', ...
    Fcases(2,2)/1000);
