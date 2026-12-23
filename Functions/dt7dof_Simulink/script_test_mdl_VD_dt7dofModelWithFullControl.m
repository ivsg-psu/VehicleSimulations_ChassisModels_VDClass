% script_test_mdl_VD_dt7dofModelWithFullControl.m
% tests the Simulink model mdl_VD_dt7dofModelWithFullControl: dt7dof
% following a path with a steering controller and a speed controller,
% with a friction estimator on each tire (sfcn_estimateFrictionForce, the
% aligning-moment estimator). Every variable is passed with
% Simulink.SimulationInput (nothing read from the base workspace).

% REVISION HISTORY:
%
% As: script_test_mdl_VD_dt7dofModelWithFullControl
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * Says why it stays a placeholder: the model calls a missing
%   %   S-function (W001, W066)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * Real cases: the model runs with the per-wheel friction estimator
%   %   sfcn_estimateFrictionForce (W066, D207); the front tires' friction
%   %   estimate against the true friction; the speed held near desired_U
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * The model's wheels are in README C5's order FL RL RR FR, through
%   %   the shared dt7dof Subsystem References (W018, D231); vehicle.Ca
%   %   follows
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * The front tires are columns 1 and 4 since the C5 reorder (W018);
%   %   the case still read columns 1:2 as front
%   % * The estimator is now sfcn_VD_frictionFromMoment, which takes the
%   %   wheel slip (W142)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * New TEST case 20003: the model's steering goes through the shared
%   %   actuator, off by default; its own filter is gone (W146)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The driver's gain is 0.05 rad/m (was 0.1), for the softer tires:
%   %   it settles with a steering actuator too (search in
%   %   fcn_VD_dt7dofPathFollowing)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelWithFullControl
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - The rear tires (unsteered) carry almost no aligning moment on this
%   path, so their estimate is not checked; a case with rear-axle
%   cornering would check it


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

%% DEMO case: follow the path at 25 m/s for 4 s, estimating each tire's friction
figNum = 10001;
titleString = sprintf('DEMO case: follow the path, estimate the friction (true 0.9)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_variables();
simulationOutput = fcn_INTERNAL_runModel(modelVariables, 4);
timeHistory = simulationOutput.get('time');
frictionEstimate = simulationOutput.get('friction_coefficients_estimate');   % one column per tire

% Check variable types and sizes
assert(isnumeric(frictionEstimate));
assert(size(frictionEstimate,2) == 4);
assert(size(frictionEstimate,1) == numel(timeHistory));

figHandle = figure(figNum); clf;
axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on');
plot(axesHandle, timeHistory, frictionEstimate(:,[1 4]), 'LineWidth', 1.5);
yline(axesHandle, modelVariables.friction_coefficient(1), 'k--', 'true friction');
ylim(axesHandle, [0 1.5]);
xlabel(axesHandle, 'Time [s]'); ylabel(axesHandle, 'Friction estimate [-]');
legend(axesHandle, {'front left', 'front right'}, 'Location', 'southeast');
title(axesHandle, titleString);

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

%% TEST case: the front tires' estimate is within 5% of the true friction while cornering
figNum = 20001;
titleString = sprintf('TEST case: front friction estimate within 5%%');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_variables();
simulationOutput = fcn_INTERNAL_runModel(modelVariables, 4);
timeHistory = simulationOutput.get('time');
frictionEstimate = simulationOutput.get('friction_coefficients_estimate');
% The last second, front tires (steered, so cornering): the median, as the
% estimate is noisy where the slip angle crosses zero
lastSecond = timeHistory >= timeHistory(end) - 1;
frontEstimates = frictionEstimate(lastSecond, [1 4]);
frontMedian = median(frontEstimates(isfinite(frontEstimates)));
fprintf(1, '   front estimate (median, last second): %.3f; true %.3f\n', frontMedian, modelVariables.friction_coefficient(1));
assert(abs(frontMedian - modelVariables.friction_coefficient(1)) < 0.05*modelVariables.friction_coefficient(1));

%% TEST case: the speed controller holds the speed near desired_U
figNum = 20002;
titleString = sprintf('TEST case: the speed is held');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

states = simulationOutput.get('States');   % first column: longitudinal speed U
fprintf(1, '   speed from %.2f to %.2f m/s (desired %.2f)\n', min(states(:,1)), max(states(:,1)), modelVariables.desired_U);
assert(all(abs(states(:,1) - modelVariables.desired_U) < 1));

%% TEST case: the steering goes through the shared actuator (W146)
figNum = 20003;
titleString = sprintf('TEST case: steering actuator off and on');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Off (the default): the wheels get the driver's command itself
modelVariables = fcn_INTERNAL_variables();
simulationOutput = fcn_INTERNAL_runModel(modelVariables, 3);
assert(isequal(simulationOutput.get('delta')*[1;0;0;0], simulationOutput.get('steeringCommanded')));

% On: the wheels get what the actuator's MATLAB function makes of the
% commands, one call per time step
actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
modelVariables.steeringActuator = fcn_VD_steeringActuatorForSimulink( ...
	struct('Function', 'fcn_VD_controllerSubsystemSteeringFirstOrder', 'Parameters', actuatorParameters), modelVariables.deltaT);
simulationOutput = fcn_INTERNAL_runModel(modelVariables, 3);
steeringCommanded = simulationOutput.get('steeringCommanded');
expectedAngles = zeros(size(steeringCommanded));
actuatorStates = [];
for ith_time = 1:numel(steeringCommanded)
	[expectedAngles(ith_time), actuatorStates] = fcn_VD_controllerSubsystemSteeringFirstOrder( ...
		steeringCommanded(ith_time), actuatorStates, actuatorParameters, modelVariables.deltaT, FigNum=-1);
end
wheelAngles = simulationOutput.get('delta');   % FL RL RR FR
assert(max(abs(wheelAngles(:,[1 4]) - expectedAngles), [], 'all') < 1E-12);
assert(all(wheelAngles(:,[2 3]) == 0, 'all'));
assert(max(abs(wheelAngles(:,1) - steeringCommanded)) > 1E-3);   % the actuator does something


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

% (none: a Simulink model has no fast mode)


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

%% fcn_INTERNAL_variables
function modelVariables = fcn_INTERNAL_variables()
% The path-following test's vehicle and path
% (script_test_mdl_VD_dt7dofModelPathFollowing), plus the friction
% estimator's patch length and the speed controller's settings
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

loadedTraversal = load(fullfile(pwd,'Data','reference_traversal.mat'),'reference_traversal');
referenceTraversal = loadedTraversal.reference_traversal;
inputTrajectory = [referenceTraversal.X, referenceTraversal.Y, referenceTraversal.Yaw, referenceTraversal.Station];

vdParam.fieldsTrajectory = struct('east',1,'north',2,'yaw',3,'station',4);
vdParam.searchDistance = 4; % m
vdParam.trajectorySize = size(inputTrajectory);
vdParam.sampling_time_gps = 0.01; % s
vdParam.sampling_time_imu = 0.01; % s
vdParam.longitudinalTransfer = 1;
vdParam.lateralTransfer = 1;

modelVariables = struct;
modelVariables.vehicle = vehicle;
% The speed controller (a discrete PID on the rear wheels' torque): its
% gains (Claude's choice, 2026-12-17: they hold 25 m/s within 1 m/s here)
modelVariables.controller = struct('look_ahead_distance', 20, 'steering_Pgain', 0.05, ...
	'velocity_Pgain', 200, 'velocity_Igain', 0, 'velocity_Dgain', 0, 'velocity_Ngain', 100);
modelVariables.desired_U = 25; % m/s
modelVariables.inputTrajectory = inputTrajectory;
modelVariables.vdParam = vdParam;
modelVariables.initial = struct('longitudinalSpeed', 25, 'wheelSpeeds', 25*ones(1,4)/vehicle.Re, ...
	'east', 0, 'north', 0, 'heading', 0);
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9, 0.9, 0.9];
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_variables

%% fcn_INTERNAL_runModel
function simulationOutput = fcn_INTERNAL_runModel(modelVariables, totalTime)
% Runs the model with every variable passed by setVariable
fcn_VD_reloadIfStale('mdl_VD_dt7dofModelWithFullControl'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofModelWithFullControl');
if isfield(modelVariables, 'steeringActuator')
	% it replaces the "off" one kept in the model's own workspace
	simulationInput = simulationInput.setVariable('steeringActuator', modelVariables.steeringActuator, 'Workspace', 'mdl_VD_dt7dofModelWithFullControl');
	modelVariables = rmfield(modelVariables, 'steeringActuator');
end
variableNames = fieldnames(modelVariables);
for ith_variable = 1:numel(variableNames)
	simulationInput = simulationInput.setVariable(variableNames{ith_variable}, modelVariables.(variableNames{ith_variable}));
end
simulationInput = simulationInput.setModelParameter('StopTime', num2str(totalTime, 17));
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
simulationOutput = sim(simulationInput);
end % Ends fcn_INTERNAL_runModel
