% script_test_mdl_VD_st2dofTireForcesLinear.m
% tests the Simulink model mdl_VD_st2dofTireForcesLinear (this release's
% copy, mdl_VD_st2dofTireForcesLinear_R<release>_SLX): the front and rear
% lateral forces of linear tires, Fy = -C*alpha, for a sweep of slip
% angles. Checks that it agrees with its MATLAB twin
% (fcn_VD_st2dofTireForcesLinear) and with the formula worked by hand.
% The model has no wrapper function, so it is staged here with
% Simulink.SimulationInput (nothing read from the base workspace).

% REVISION HISTORY:
%
% As: script_test_mdl_VD_st2dofTireForcesLinear
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofTireForcesLinear
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofTireForcesLinear
%   % * Real cases (W001): a DEMO run, MATLAB twin agreement, and the
%   %   forces checked by hand
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st2dofTireForcesLinear
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: lateral forces for slip angles from -10 to 10 degrees
figNum = 10001;
titleString = sprintf('DEMO case: lateral forces for slip angles from -10 to 10 degrees');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% This release's copy of the model must exist on the path
modelName = ['mdl_VD_st2dofTireForcesLinear_R' version('-release') '_SLX'];
assert(~isempty(which([modelName '.slx'])), 'No copy of mdl_VD_st2dofTireForcesLinear for MATLAB release %s', version('-release'));

settings = fcn_INTERNAL_sharedSettings();
lateralForcesSIM = fcn_INTERNAL_runModel(settings);

% Sizes: one row per slip angle, [front rear]
assert(isequal(size(lateralForcesSIM), [numel(settings.slipAngles) 2]));

figHandle = figure(figNum); clf;
axesHandle = axes(figHandle);
plot(axesHandle, settings.slipAngles*180/pi, lateralForcesSIM, 'LineWidth', 1.5);
grid(axesHandle, 'on');
legend(axesHandle, 'front axle', 'rear axle', 'Location', 'best');
xlabel(axesHandle, 'Slip angle [deg]'); ylabel(axesHandle, 'Lateral force [N]');
title(axesHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the model agrees with its MATLAB twin
figNum = 20001;
titleString = sprintf('TEST case: the model agrees with fcn_VD_st2dofTireForcesLinear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

settings = fcn_INTERNAL_sharedSettings();
lateralForcesSIM = fcn_INTERNAL_runModel(settings);
lateralForcesMAT = zeros(numel(settings.slipAngles),2);
for ith_angle = 1:numel(settings.slipAngles)
	lateralForcesMAT(ith_angle,:) = fcn_VD_st2dofTireForcesLinear(settings.slipAngles(ith_angle)*[1 1], settings.vehicleParameters, (-1));
end
assert(max(abs(lateralForcesSIM - lateralForcesMAT), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));

%% TEST case: the forces, by hand
figNum = 20002;
titleString = sprintf('TEST case: the forces, by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Fy = -C*alpha on each axle (a positive slip angle pushes the tire right,
% README C2), with C the axle's cornering stiffness
settings = fcn_INTERNAL_sharedSettings();
lateralForcesSIM = fcn_INTERNAL_runModel(settings);
forcesByHand = -settings.slipAngles(:)*[settings.Caf settings.Car];
assert(max(abs(lateralForcesSIM - forcesByHand), [], 'all') < 1E-6);


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

% (none: the model has no wrapper function, so there is no fast mode)


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0

end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% fcn_INTERNAL_sharedSettings
function settings = fcn_INTERNAL_sharedSettings()
% The settings the cases share: the Prius, its axle cornering stiffnesses
% (coefficient times the axle's static load, as fcn_VD_st2dofTireForcesLinear
% does), and slip angles from -10 to 10 degrees, one per 0.01 s step
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle(vehicleParametersFile, (-1));
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
a = L - b;
downForce = vehicleParameters.Mass*9.81; % N
settings.vehicleParameters = vehicleParameters;
settings.Caf = vehicleParameters.TireFrontCorneringCoefficient*(b/L)*downForce; % N/rad
settings.Car = vehicleParameters.TireRearCorneringCoefficient*(a/L)*downForce;  % N/rad
settings.slipAngles = (-10:10)'*pi/180; % rad
settings.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_sharedSettings

%% fcn_INTERNAL_runModel
function lateralForces = fcn_INTERNAL_runModel(settings)
% Runs this release's copy of the model, one slip angle per time step,
% with every variable it reads staged by setVariable (its gain blocks read
% Caf and Car by name, W080), and returns [front rear] forces
modelName = ['mdl_VD_st2dofTireForcesLinear_R' version('-release') '_SLX'];
simulationTimes = settings.deltaT*(0:numel(settings.slipAngles)-1)';
fcn_VD_reloadIfStale(modelName); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput(modelName);
simulationInput = simulationInput.setVariable('startTime', 0);
simulationInput = simulationInput.setVariable('endTime', simulationTimes(end));
simulationInput = simulationInput.setVariable('deltaT', settings.deltaT);
simulationInput = simulationInput.setVariable('inputsVsTime', [simulationTimes settings.slipAngles]);
simulationInput = simulationInput.setVariable('parameters', struct('Caf', settings.Caf, 'Car', settings.Car));
simulationInput = simulationInput.setVariable('Caf', settings.Caf);
simulationInput = simulationInput.setVariable('Car', settings.Car);
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
lateralForces = [simulationOutput.Fyf simulationOutput.Fyr];
end % Ends fcn_INTERNAL_runModel
