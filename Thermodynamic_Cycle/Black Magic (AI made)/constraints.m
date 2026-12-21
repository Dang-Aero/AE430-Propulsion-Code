clear; clc;
% Constraint-checking script for the preliminary engine design.
%
% Values that have not yet been calculated are assigned NaN.
% The script reports them as "NOT CALCULATED" instead of "FAIL".

designData     = load('designData.mat');

%% Design values
% Replace these NaN values with results from your engine calculations.

% Compressor stall:
% Use false if there is no stall.
% Use true if the compressor stalls.
% Use NaN if this has not yet been calculated.
compressorStall = NaN;

% Degree of reaction at hub, mean radius, and tip
reactionCompressor = [NaN NaN NaN];
reactionTurbine    = [NaN NaN NaN];

% Thermal values
Tt4 = designData.Tt4;             % Burner exit temperature [K]
Twg = NaN;             % Turbine blade wall temperature [K]
Tcoolant = NaN;        % Coolant temperature [K]

% Combustion
XCO = NaN;             % Carbon monoxide mole fraction [-]

% Structural values
sigmaCompressor = NaN; % Compressor rotor stress [Pa]
sigmaTurbine = NaN;    % Turbine rotor stress [Pa]

% Burner residence time
tauResidence = NaN;    % Residence time [s]

% Rotor-tip Mach numbers
MtipCompressor = NaN;
MtipTurbine = NaN;

% Rotational speeds of all stages
% Example format:
% omega = [10000 10000 10000 5000 5000];
omega = NaN;           % Rotational speeds [rpm]

% Number of intended spools
Nspools = NaN;





%% Constraint limits

Tt4_max = 1900;             % [K]
Twg_max = 1300;             % [K]
Tcoolant_max = 1000;        % [K]
XCO_max = 0.0002;           % [-]
sigma_max = 70e6;           % [Pa]
tauResidence_min = 0.005;   % [s]
Mtip_max = 1.2;             % [-]

%% Evaluate constraints

% Compressor stall
passStall = checkNoStall(compressorStall);

% Degree of reaction
passReactionCompressor = checkRange( ...
    reactionCompressor, 0, 1);

passReactionTurbine = checkRange( ...
    reactionTurbine, 0, 1);

% Thermal constraints
passTt4 = checkUpper(Tt4, Tt4_max);
passTwg = checkUpper(Twg, Twg_max);
passCoolant = checkUpper(Tcoolant, Tcoolant_max);

% Combustion constraint
passCO = checkUpper(XCO, XCO_max);

% Structural constraints
passCompressorStress = checkUpper( ...
    sigmaCompressor, sigma_max);

passTurbineStress = checkUpper( ...
    sigmaTurbine, sigma_max);

% Burner residence time
passResidence = checkLower( ...
    tauResidence, tauResidence_min);

% Tip Mach number constraints
passCompressorTipMach = checkUpper( ...
    MtipCompressor, Mtip_max);

passTurbineTipMach = checkUpper( ...
    MtipTurbine, Mtip_max);

% Spool constraint
passSpools = checkSpools(omega, Nspools);

%% Combine all constraint results

pass = [
    passStall
    passReactionCompressor
    passReactionTurbine
    passTt4
    passTwg
    passCO
    passCompressorStress
    passTurbineStress
    passResidence
    passCoolant
    passCompressorTipMach
    passTurbineTipMach
    passSpools
];

%% Create calculated-value column

if isnan(compressorStall)
    stallValue = NaN;
else
    stallValue = double(compressorStall);
end

if isnan(omega)
    calculatedSpools = NaN;
else
    calculatedSpools = length(unique(round(omega, 6)));
end

calculatedValue = [
    stallValue
    mean(reactionCompressor)
    mean(reactionTurbine)
    Tt4
    Twg
    XCO
    sigmaCompressor/1e6
    sigmaTurbine/1e6
    tauResidence
    Tcoolant
    MtipCompressor
    MtipTurbine
    calculatedSpools
];

%% Constraint descriptions

constraintName = [
    "Compressor stall"
    "Compressor degree of reaction"
    "Turbine degree of reaction"
    "Burner exit temperature"
    "Turbine blade wall temperature"
    "Carbon monoxide concentration"
    "Compressor rotor stress"
    "Turbine rotor stress"
    "Burner residence time"
    "Coolant temperature"
    "Compressor tip Mach number"
    "Turbine tip Mach number"
    "Number of spools"
];

limit = [
    "No stall"
    "0 <= R <= 1"
    "0 <= R <= 1"
    "1900 K maximum"
    "1300 K maximum"
    "0.0002 maximum"
    "70 MPa maximum"
    "70 MPa maximum"
    "0.005 s minimum"
    "1000 K maximum"
    "1.2 maximum"
    "1.2 maximum"
    string(Nspools) + " spools"
];

%% Convert results to text labels

statusText = strings(size(pass));

statusText(pass == 1) = "PASS";
statusText(pass == 0) = "FAIL";
statusText(isnan(pass)) = "NOT CALCULATED";

%% Display results table

constraintTable = table( ...
    constraintName, ...
    calculatedValue, ...
    limit, ...
    statusText, ...
    'VariableNames', ...
    {'Constraint', 'CalculatedValue', 'Limit', 'Status'});

disp(constraintTable)

%% Determine overall design status

if any(pass == 0)
    disp("Overall design status: FAIL")
    disp("At least one constraint is violated.")

elseif any(isnan(pass))
    disp("Overall design status: INCOMPLETE")
    disp("Some constraints have not yet been calculated.")

else
    disp("Overall design status: PASS")
    disp("All constraints are satisfied.")
end

%% Local functions

function result = checkUpper(value, maximum)
% Checks whether a value is less than or equal to a maximum.
% Returns NaN if the value has not been calculated.

    if isempty(value) || any(isnan(value(:)))
        result = NaN;
    else
        result = all(value(:) <= maximum);
    end

end


function result = checkLower(value, minimum)
% Checks whether a value is greater than or equal to a minimum.
% Returns NaN if the value has not been calculated.

    if isempty(value) || any(isnan(value(:)))
        result = NaN;
    else
        result = all(value(:) >= minimum);
    end

end


function result = checkRange(value, minimum, maximum)
% Checks whether all values are within a specified range.
% Returns NaN if the values have not been calculated.

    if isempty(value) || any(isnan(value(:)))
        result = NaN;
    else
        result = all(value(:) >= minimum & ...
                     value(:) <= maximum);
    end

end


function result = checkNoStall(stallValue)
% Checks the compressor stall condition.
% false means no stall.
% true means stall.
% NaN means not calculated.

    if isempty(stallValue) || isnan(stallValue)
        result = NaN;
    else
        result = ~stallValue;
    end

end


function result = checkSpools(omega, Nspools)
% Checks whether the number of unique rotational speeds matches
% the specified number of spools.

    if isempty(omega) || isempty(Nspools) || ...
            any(isnan(omega(:))) || isnan(Nspools)

        result = NaN;
        return
    end

    uniqueSpeeds = unique(round(omega, 6));

    result = length(uniqueSpeeds) == Nspools;

end