% script_test_mdl_VD_dt7dofModelPathFollowing.m
% tests the Simulink model mdl_VD_dt7dofModelPathFollowing: the 7-DOF
% double-track model with brush tires, steered by a look-ahead driver
% along a saved reference path (Data/reference_traversal.mat) at 25 m/s.
% Checks that the car follows the path and keeps its speed. Its agreement
% with the MATLAB twin, signal by signal, is checked in
% Functions/ComparisonScripts/script_compare_dt7dofPathFollowing_MATvsSIM.m
% (W066). The model has no wrapper function, so it is staged here with
% Simulink.SimulationInput (nothing read from the base workspace).

% REVISION HISTORY:
%
% As: script_test_mdl_VD_dt7dofModelPathFollowing
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelPathFollowing
%   % * First write, as a placeholder (W038)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelPathFollowing
%   % * Real cases (W001): a DEMO run, the car follows the path, and it
%   %   keeps its speed
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelPathFollowing
%   % * The model's wheels are in README C5's order FL RL RR FR, through
%   %   the shared dt7dof Subsystem References (W018, D231); vehicle.Ca
%   %   and wheel_torque follow (rear drive is now [0 5 5 0])
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofModelPathFollowing
%   % * New TEST case 20003: the model's steering goes through the shared
%   %   actuator, off by default; its own filter is gone (W146)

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

%% DEMO case: follow the reference path at 25 m/s for 6 s
figNum = 10001;
titleString = sprintf('DEMO case: follow the reference path at 25 m/s for 6 s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The model must exist on the path. It has only one copy so far (no
% per-release copies, _R20xxx_SLX, yet)
assert(~isempty(which('mdl_VD_dt7dofModelPathFollowing.slx')), 'mdl_VD_dt7dofModelPathFollowing.slx not found');

modelVariables = fcn_INTERNAL_pathFollowingVariables();
simulationOutput = fcn_INTERNAL_runModel(modelVariables, 6);
pose = simulationOutput.get('simulink_pose'); % [X Y yaw]
states = simulationOutput.get('States');

% Sizes: one row per 0.01 s step, 0 to 6 s
assert(isequal(size(pose), [601 3]));
assert(size(states,1) == 601);

figHandle = figure(figNum); clf;
axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on');
plot(axesHandle, modelVariables.inputTrajectory(:,1), modelVariables.inputTrajectory(:,2), 'k--', 'DisplayName', 'reference path');
plot(axesHandle, pose(:,1), pose(:,2), '-', 'LineWidth', 1.5, 'DisplayName', 'driven path');
xlim(axesHandle, [0 max(pose(:,1))]);
xlabel(axesHandle, 'East [m]'); ylabel(axesHandle, 'North [m]');
legend(axesHandle, 'Location', 'best');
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

%% TEST case: the car follows the path
figNum = 20001;
titleString = sprintf('TEST case: the car follows the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

modelVariables = fcn_INTERNAL_pathFollowingVariables();
pose = fcn_INTERNAL_runModel(modelVariables, 6).get('simulink_pose');
% The car drives about 1 m past the path's last point (X = 148.3 m);
% there, the path's last North value is used
referenceNorthAtSameEast = interp1(modelVariables.inputTrajectory(:,1), modelVariables.inputTrajectory(:,2), pose(:,1), ...
	'linear', modelVariables.inputTrajectory(end,2));
% The path moves about 10 m to the left; the car moves with it, cutting
% the corners (a 20 m look-ahead) but never more than 1.5 m off, and ends
% within 0.2 m of it
assert(pose(end,2) > 10);
assert(max(abs(pose(:,2) - referenceNorthAtSameEast)) < 1.5);
assert(abs(pose(end,2) - referenceNorthAtSameEast(end)) < 0.2);
assert(abs(pose(end,3)) < 0.02); % pointing along the path again

%% TEST case: the car keeps its speed
figNum = 20002;
titleString = sprintf('TEST case: the car keeps its speed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 5 N-m on each rear wheel roughly balances the tires' losses, so the
% speed stays near 25 m/s
modelVariables = fcn_INTERNAL_pathFollowingVariables();
states = fcn_INTERNAL_runModel(modelVariables, 6).get('States');
assert(max(abs(states(:,1) - 25)) < 0.1);

%% TEST case: the steering goes through the shared actuator (W146)
figNum = 20003;
titleString = sprintf('TEST case: steering actuator off and on');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Off (the default): the wheels get the driver's command itself
modelVariables = fcn_INTERNAL_pathFollowingVariables();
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

%% fcn_INTERNAL_pathFollowingVariables
function modelVariables = fcn_INTERNAL_pathFollowingVariables()
% Every variable the model reads: the 2021 path-following settings, a
% 1600 kg car at 25 m/s, a look-ahead driver (20 m, gain 0.1), 5 N-m on
% each rear wheel, friction 0.9, lateral and longitudinal load transfer
vehicle.m   = 1600; % mass (kg)
vehicle.Izz = 2500; % mass moment of inertia (kg m^2)
vehicle.Iw  = 1.2;  % mass moment of inertia of a wheel (kg m^2)
vehicle.Re  = 0.32; % effective radius of a wheel (m)
vehicle.a   = 1.3;  % length from front axle to CG (m)
vehicle.L   = 2.6;  % wheelbase (m)
vehicle.b   = 1.3;  % length from rear axle to CG (m)
vehicle.d   = 1.5;  % track width (m)
vehicle.h_cg = 0.42; % height of the cg (m)
vehicle.Ca  = [95000; 110000; 110000; 95000]; % wheel cornering stiffnesses, FL RL RR FR (README C5)
vehicle.Cx  = [65000; 65000; 65000; 65000];   % longitudinal stiffnesses
vehicle.contact_patch_length = 0.15; % m
vehicle.friction_ratio = 1;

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
modelVariables.controller = struct('look_ahead_distance', 20, 'steering_Pgain', 0.1);
modelVariables.inputTrajectory = inputTrajectory;
modelVariables.vdParam = vdParam;
modelVariables.initial = struct('longitudinalSpeed', 25, 'wheelSpeeds', 25*ones(1,4)/vehicle.Re, ...
	'east', 0, 'north', 0, 'heading', 0);
modelVariables.road_properties = struct('grade', 0, 'bank_angle', 0);
modelVariables.friction_coefficient = [0.9, 0.9, 0.9, 0.9];
modelVariables.wheel_torque = [0, 5, 5, 0]; % N-m, FL RL RR FR (rear drive)
modelVariables.deltaT = 0.01; % s
end % Ends fcn_INTERNAL_pathFollowingVariables

%% fcn_INTERNAL_runModel
function simulationOutput = fcn_INTERNAL_runModel(modelVariables, totalTime)
% Runs the model with every variable passed by setVariable
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofModelPathFollowing');
if isfield(modelVariables, 'steeringActuator')
	% it replaces the "off" one kept in the model's own workspace
	simulationInput = simulationInput.setVariable('steeringActuator', modelVariables.steeringActuator, 'Workspace', 'mdl_VD_dt7dofModelPathFollowing');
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
