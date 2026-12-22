%% compressorBladeAnglesAndStallMargin.m
% Single-file preliminary compressor design calculation.
%
% Outputs:
%   1. bladeAngles      - rotor/stator angles at hub, mean, and tip
%   2. stallMarginTable - de Haller, diffusion, and local stall margins
%   3. minimum stall margin and limiting stage/location
%
% Stall margin is a preliminary criterion-based margin. A true compressor
% map stall margin requires a measured or validated compressor stall line.

clear;
clc;
close all;

%% Design inputs
v0 = 250;                 % Flight speed [m/s]
mdot = 350;               % Compressor mass flow [kg/s]

gamma = 1.4;              % Cold-air specific heat ratio [-]
cp = 1000;                % Cold-air cp [J/(kg K)]
R = 287;                  % Air gas constant [J/(kg K)]
T0 = 220;                 % Freestream static temperature [K]
p0 = 23000;               % Freestream static pressure [Pa]

targetPR = 25;            % Overall compressor pressure ratio [-]
Tt3Desired = 700;         % Compressor exit total temperature [K]
nStages = 23;             % Number of compressor stages
omegaRPM = 1184;          % Compressor speed [rev/min]
Cz = 225;                 % Constant axial velocity [m/s]

tipClearance = 0.055;     % Radial tip clearance [m]
hubToWallRatio = 0.45;    % Initial hub-to-wall radius ratio [-]
sigmaRotor = 1.00;        % Rotor solidity [-]
sigmaStator = 1.25;       % Stator solidity [-]

% Preliminary stall/separation criteria
diffusionLimit = 0.60;
deHallerLimit = 0.72;

%% Freestream and compressor inlet total conditions
a0 = sqrt(gamma*R*T0);
M0 = v0/a0;

Tt0 = T0*(1 + (gamma-1)/2*M0^2);
Pt0 = p0*(1 + (gamma-1)/2*M0^2)^(gamma/(gamma-1));

% Equal pressure-ratio allocation
piStage = targetPR^(1/nStages);
tauStage = (Tt3Desired/Tt0)^(1/nStages);

%% Inlet annulus geometry
[TstaticIn, PstaticIn, rhoIn] = staticState(Tt0,Pt0,Cz,gamma,R,cp);
AIn = mdot/(rhoIn*Cz);

rWall = sqrt(AIn/(pi*(1-hubToWallRatio^2)));
rTip = rWall-tipClearance;
omega = omegaRPM*2*pi/60;

if rTip <= hubToWallRatio*rWall
    error('Tip clearance is too large for the selected inlet geometry.');
end

%% Preallocate output arrays
nRows = 3*nStages;

Stage = zeros(nRows,1);
Location = cell(nRows,1);
Radius_m = zeros(nRows,1);

Beta1_deg = zeros(nRows,1);
Beta2_deg = zeros(nRows,1);
Alpha2_deg = zeros(nRows,1);
Alpha3_deg = zeros(nRows,1);
Reaction = zeros(nRows,1);

RotorDeHaller = zeros(nRows,1);
StatorDeHaller = zeros(nRows,1);
RotorDiffusion = zeros(nRows,1);
StatorDiffusion = zeros(nRows,1);

RotorMargin_percent = zeros(nRows,1);
StatorMargin_percent = zeros(nRows,1);
StallMargin_percent = zeros(nRows,1);
LimitingCriterion = cell(nRows,1);

TtIn = Tt0;
PtIn = Pt0;
row = 0;

%% Stage-by-stage calculation
for k = 1:nStages

    % Stage outlet total conditions
    TtOut = TtIn*tauStage;
    PtOut = PtIn*piStage;

    % Static conditions used for continuity
    [TIn,~,rhoIn] = staticState(TtIn,PtIn,Cz,gamma,R,cp);
    [TOut,~,rhoOut] = staticState(TtOut,PtOut,Cz,gamma,R,cp);

    AStageIn = mdot/(rhoIn*Cz);
    AStageOut = mdot/(rhoOut*Cz);

    if AStageIn >= pi*rWall^2 || AStageOut >= pi*rWall^2
        error('Stage %d requires more area than the fixed casing allows.',k);
    end

    rHubIn = sqrt(rWall^2-AStageIn/pi);
    rHubOut = sqrt(rWall^2-AStageOut/pi);

    rHubMean = (rHubIn+rHubOut)/2;
    rMean = (rHubMean+rTip)/2;
    rEval = [rHubMean,rMean,rTip];
    locations = {'Hub','Mean','Tip'};

    % Stage Euler work. Ctheta1 is zero because inlet prewhirl is zero.
    deltaH = cp*(TtOut-TtIn);

    for j = 1:3

        row = row+1;
        r = rEval(j);
        U = omega*r;

        Ctheta1 = 0;
        Ctheta2 = deltaH/U;

        % Relative rotor velocity components
        Wtheta1 = Ctheta1-U;
        Wtheta2 = Ctheta2-U;

        W1 = hypot(Cz,Wtheta1);
        W2 = hypot(Cz,Wtheta2);
        C2 = hypot(Cz,Ctheta2);

        % Blade/flow angles measured from the axial direction
        beta1 = atan2d(-Wtheta1,Cz);
        beta2 = atan2d(-Wtheta2,Cz);
        alpha2 = atan2d(Ctheta2,Cz);
        alpha3 = 0;

        % Degree of reaction
        reaction = 1-(Ctheta1+Ctheta2)/(2*U);

        % De Haller ratios
        rotorDH = W2/W1;
        statorDH = Cz/C2;

        % Lieblein-style diffusion factors
        rotorD = 1-rotorDH + abs(Wtheta2-Wtheta1)/(2*sigmaRotor*W1);
        statorD = 1-statorDH + abs(Ctheta2)/(2*sigmaStator*C2);

        % Margins to the preliminary criteria
        rotorMargin = 100*(diffusionLimit-rotorD)/diffusionLimit;
        statorMargin = 100*(diffusionLimit-statorD)/diffusionLimit;
        rotorDHMargin = 100*(rotorDH-deHallerLimit)/deHallerLimit;
        statorDHMargin = 100*(statorDH-deHallerLimit)/deHallerLimit;

        marginValues = [rotorMargin, statorMargin, ...
                        rotorDHMargin, statorDHMargin];
        criterionNames = {'Rotor diffusion','Stator diffusion', ...
                          'Rotor de Haller','Stator de Haller'};

        [localMargin, criterionIndex] = min(marginValues);

        % Store results
        Stage(row) = k;
        Location{row} = locations{j};
        Radius_m(row) = r;

        Beta1_deg(row) = beta1;
        Beta2_deg(row) = beta2;
        Alpha2_deg(row) = alpha2;
        Alpha3_deg(row) = alpha3;
        Reaction(row) = reaction;

        RotorDeHaller(row) = rotorDH;
        StatorDeHaller(row) = statorDH;
        RotorDiffusion(row) = rotorD;
        StatorDiffusion(row) = statorD;

        RotorMargin_percent(row) = min(rotorMargin,rotorDHMargin);
        StatorMargin_percent(row) = min(statorMargin,statorDHMargin);
        StallMargin_percent(row) = localMargin;
        LimitingCriterion{row} = criterionNames{criterionIndex};
    end

    TtIn = TtOut;
    PtIn = PtOut;
end

%% Create MATLAB output tables
bladeAngles = table(Stage,Location,Radius_m, ...
    Beta1_deg,Beta2_deg,Alpha2_deg,Alpha3_deg,Reaction);

stallMarginTable = table(Stage,Location,Radius_m, ...
    RotorDeHaller,StatorDeHaller,RotorDiffusion,StatorDiffusion, ...
    RotorMargin_percent,StatorMargin_percent, ...
    StallMargin_percent,LimitingCriterion);

% Combined table for convenient inspection
compressorResults = [bladeAngles(:,1:3), ...
    bladeAngles(:,4:end), stallMarginTable(:,4:end)];

%% Display and save results
fprintf('\n===== COMPRESSOR DESIGN =====\n');
fprintf('Number of stages              = %d\n',nStages);
fprintf('Compressor speed              = %.0f RPM\n',omegaRPM);
fprintf('Overall pressure ratio        = %.4f\n',targetPR);
fprintf('Stage pressure ratio          = %.6f\n',piStage);
fprintf('Compressor exit total temp.   = %.2f K\n',Tt3Desired);
fprintf('Inlet flow area               = %.4f m^2\n',AIn);
fprintf('Casing radius                 = %.5f m\n',rWall);
fprintf('Blade-tip radius              = %.5f m\n',rTip);

fprintf('\n===== BLADE ANGLES =====\n');
disp(bladeAngles);

fprintf('\n===== STALL-MARGIN TABLE =====\n');
disp(stallMarginTable);

[minimumStallMargin,limitingRow] = min(StallMargin_percent);

fprintf('\n===== STALL-MARGIN RESULT =====\n');
fprintf('Minimum criterion-based margin = %.2f %%\n',minimumStallMargin);
fprintf('Limiting stage                = %d\n',Stage(limitingRow));
fprintf('Limiting location             = %s\n',Location{limitingRow});
fprintf('Limiting criterion            = %s\n', ...
    LimitingCriterion{limitingRow});

if minimumStallMargin >= 0
    fprintf('Stall screening result         = PASS\n');
else
    fprintf('Stall screening result         = FAIL\n');
end

writetable(bladeAngles,'bladeAngles.csv');
writetable(stallMarginTable,'compressorStallMargin.csv');
writetable(compressorResults,'compressorCombinedResults.csv');

fprintf('\nFiles written:\n');
fprintf('  bladeAngles.csv\n');
fprintf('  compressorStallMargin.csv\n');
fprintf('  compressorCombinedResults.csv\n');

%% Local function
function [T,p,rho] = staticState(Tt,Pt,Cz,gamma,R,cp)
    T = Tt-Cz^2/(2*cp);

    if T <= 0
        error('Calculated static temperature is nonphysical.');
    end

    p = Pt*(T/Tt)^(gamma/(gamma-1));
    rho = p/(R*T);
end

