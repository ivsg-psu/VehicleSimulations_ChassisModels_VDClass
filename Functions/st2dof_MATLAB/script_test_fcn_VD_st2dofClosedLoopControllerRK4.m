% script_test_fcn_VD_st2dofClosedLoopControllerRK4.m
% tests fcn_VD_st2dofClosedLoopControllerRK4.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st2dofClosedLoopControllerRK4
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * First write (W019, D015, D016). Each section makes its own inputs,
%   %   so it passes when run alone.
%   % * stateTrajectory renamed stateHistory (README C8, D018, W027).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * Moved from Functions/Controllers to Functions/st2dof_MATLAB, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * Vehicle states read by name (vehicle.Y), not by column number
%   %   (W006); the controller's own states keep their columns
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * New cases 20008 and 20009: the option SteeringSubsystem (SUB-Q001);
%   %   20010: the option TireRelaxationLength (W149)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopControllerRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: PID controller through the standard lane change at 20 m/s
figNum = 10001;
titleString = sprintf('DEMO case: lookAheadPID, standard lane change, 20 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'IntegralGain', 0.01, ...
	'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.01;
endTime = floor((pathInfo.PathLength - 2)/pathInfo.U/deltaT)*deltaT;
[stateHistory, controllerStateHistory, t, steeringUsed, lateralOffsets] = fcn_VD_st2dofClosedLoopControllerRK4( ...
	[0 0 0 0 0], deltaT, [0 endTime], 'lookAheadPID', referencePath, controllerParameters, ...
	testCase.VehicleParameters, pathInfo.U, FigNum=figNum);

% Check variable types
assert(isnumeric(stateHistory));
assert(isnumeric(controllerStateHistory));
assert(isnumeric(t));

% Check variable sizes
numTimes = round(endTime/deltaT) + 1;
assert(isequal(size(stateHistory), [numTimes 5]));
assert(isequal(size(controllerStateHistory), [numTimes 3]));
assert(isequal(size(t), [numTimes 1]));
assert(isequal(size(steeringUsed), [numTimes 1]));
assert(isequal(size(lateralOffsets), [numTimes 1]));

% Check variable values: the vehicle ends in the new lane, within 0.3 m
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);   % the states by name
[~, ~, errorSummary] = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath);
fprintf(1,'   worst-case tracking error %.3f m\n', errorSummary.MaxAbs);
assert(errorSummary.MaxAbs < 0.3);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: lookAheadP gives exactly the run of fcn_VD_st2dofClosedLoopRK4
figNum = 20001;
titleString = sprintf('TEST case: lookAheadP equals the older closed loop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
U = 20;
deltaT = 0.01;
oldParameters = struct('LookAheadDistance', 10, 'SteeringGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
newParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
[oldStates, oldTimes, oldSteering] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, referencePath, oldParameters, testCase.VehicleParameters, U);
[newStates, controllerStateHistory, newTimes, newSteering] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 5], ...
	'lookAheadP', referencePath, newParameters, testCase.VehicleParameters, U);
assert(isequal(size(controllerStateHistory), [length(newTimes) 0]));
assert(max(abs(oldTimes - newTimes)) < 1E-12);
assert(max(abs(oldStates - newStates), [], 'all') < 1E-12);
assert(max(abs(oldSteering - newSteering)) < 1E-12);

%% TEST case: PID with Ki = Kd = 0 gives exactly the P run
figNum = 20002;
titleString = sprintf('TEST case: PID with no I or D equals P');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
U = 6;
deltaT = 0.01;
pParameters = struct('LookAheadDistance', 3, 'ProportionalGain', 0.5, 'MaxSteeringAngle', 30*pi/180);
pidParameters = pParameters;
pidParameters.IntegralGain = 0;
pidParameters.DerivativeGain = 0;
pStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 4], 'lookAheadP', ...
	referencePath, pParameters, testCase.VehicleParameters, U);
pidStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 4], 'lookAheadPID', ...
	referencePath, pidParameters, testCase.VehicleParameters, U);
assert(max(abs(pStates - pidStates), [], 'all') < 1E-12);

%% TEST case: PD from the vehicle's states nearly matches PD by backward difference
figNum = 20007;
titleString = sprintf('TEST case: lookAheadPD close to lookAheadPID with Ki = 0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The backward difference lags by about half a step, so the two runs
% differ a little, not exactly
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
pdParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
pidParameters = pdParameters;
pidParameters.IntegralGain = 0;
pdStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 7], 'lookAheadPD', ...
	referencePath, pdParameters, testCase.VehicleParameters, 20);
pidStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 7], 'lookAheadPID', ...
	referencePath, pidParameters, testCase.VehicleParameters, 20);
pdRun = fcn_VD_statesToStruct(pdStates, 'st2dof', FigNum=-1);
pidRun = fcn_VD_statesToStruct(pidStates, 'st2dof', FigNum=-1);
largestDifference = max(abs(pdRun.Y - pidRun.Y));
fprintf(1,'   largest difference in Y: %.2g m\n', largestDifference);
assert(largestDifference < 0.01);

%% TEST case: the controller's states are passed from step to step
figNum = 20003;
titleString = sprintf('TEST case: integral is the running sum of e*deltaT');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
deltaT = 0.01;
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'IntegralGain', 0.01, ...
	'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
[stateHistory, controllerStateHistory, t, ~, lateralOffsets] = fcn_VD_st2dofClosedLoopControllerRK4( ...
	[0 0 0 0 0], deltaT, [0 4], 'lookAheadPID', referencePath, controllerParameters, testCase.VehicleParameters, 20);
% Integral (never saturated here): starts at 0, adds e*deltaT each step
assert(controllerStateHistory(1,1)==0);
assert(max(abs(controllerStateHistory(2:end,1) - cumsum(lateralOffsets(1:end-1))*deltaT)) < 1E-12);
% Previous look-ahead point: none at the start, then last step's point
assert(all(isnan(controllerStateHistory(1,2:3))));
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);
lookAheadPoints = [vehicle.X vehicle.Y] + controllerParameters.LookAheadDistance*[cos(vehicle.Phi) sin(vehicle.Phi)];
assert(max(abs(controllerStateHistory(2:end,2:3) - lookAheadPoints(1:end-1,:)), [], 'all') < 1E-12);
assert(length(t)==401);

%% TEST case: InitialControllerStates is used
figNum = 20004;
titleString = sprintf('TEST case: InitialControllerStates');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = [0 0; 200 0];
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'IntegralGain', 0.05, ...
	'DerivativeGain', 0, 'MaxSteeringAngle', 30*pi/180);
[~, controllerStateHistory, ~, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 0.5], ...
	'lookAheadPID', referencePath, controllerParameters, testCase.VehicleParameters, 20, InitialControllerStates=[2 NaN NaN]);
assert(controllerStateHistory(1,1)==2);
assert(abs(steeringUsed(1) - (-0.05*2)) < 1E-12);   % on the path, so only the integral steers

%% TEST case: MaxLateralError stops a run that drifts away
figNum = 20005;
titleString = sprintf('TEST case: early stop past MaxLateralError');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = [0 0; 200 0];
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'IntegralGain', 0, ...
	'DerivativeGain', 0, 'MaxSteeringAngle', 30*pi/180);
% Starting 0.2 m left and heading 3 degrees further left: with a small
% P gain the vehicle drifts past 1 m before it turns back
[stateHistory, controllerStateHistory, t, steeringUsed, lateralOffsets] = fcn_VD_st2dofClosedLoopControllerRK4( ...
	[0 0 0 0.2 3*pi/180], 0.01, [0 5], 'lookAheadPID', referencePath, ...
	struct('LookAheadDistance', 5, 'ProportionalGain', -0.01, 'IntegralGain', 0, 'DerivativeGain', 0, 'MaxSteeringAngle', 30*pi/180), ...
	testCase.VehicleParameters, 20, MaxLateralError=1);
assert(t(end) < 5);
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);
assert(abs(vehicle.Y(end)) > 1);
assert(abs(vehicle.Y(end-1)) <= 1);
assert(isequal(size(controllerStateHistory,1), length(t), length(steeringUsed), length(lateralOffsets)));

% The same run with no limit goes to the end
[~, ~, t] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0.2 3*pi/180], 0.01, [0 5], 'lookAheadPID', referencePath, ...
	controllerParameters, testCase.VehicleParameters, 20);
assert(abs(t(end) - 5) < 1E-12);

%% TEST case: bad inputs stop with clear errors
figNum = 20006;
titleString = sprintf('TEST case: error messages');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
pParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5);
badCalls = { ...
	'fcn_VD_st2dofClosedLoopControllerRK4:badControllerStates', @() fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], ...
		'lookAheadP', [0 0; 100 0], pParameters, testCase.VehicleParameters, 20, InitialControllerStates=[1 2]); ...
	'fcn_VD_st2dofClosedLoopControllerRK4:badInterval', @() fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [1 0], ...
		'lookAheadP', [0 0; 100 0], pParameters, testCase.VehicleParameters, 20); ...
	'fcn_VD_controllerDriverPath:unknownType', @() fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], ...
		'noSuchController', [0 0; 100 0], pParameters, testCase.VehicleParameters, 20)};
for ith_call = 1:size(badCalls,1)
	errorID = '';
	try
		badCalls{ith_call,2}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, badCalls{ith_call,1}), 'Call %d gave ''%s'', expected ''%s''.', ith_call, errorID, badCalls{ith_call,1});
end


%% TEST case: SteeringSubsystem gives exactly the run of fcn_VD_st2dofClosedLoopRK4
figNum = 20008;
titleString = sprintf('TEST case: SteeringSubsystem equals the older closed loop, first and second order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
oldParameters = struct('LookAheadDistance', 10, 'SteeringGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
newParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
noActuatorStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 5], ...
	'lookAheadP', referencePath, newParameters, testCase.VehicleParameters, 20);
actuators = {@fcn_VD_controllerSubsystemSteeringFirstOrder, @fcn_VD_controllerSubsystemSteeringSecondOrder};
for ith_actuator = 1:numel(actuators)
	steeringSubsystem = struct('Function', actuators{ith_actuator}, 'Parameters', actuators{ith_actuator}("defaults"));
	[oldStates, ~, oldSteering, ~, oldCommanded] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 5], ...
		@fcn_VD_controllerDriverPathLookAhead, referencePath, oldParameters, testCase.VehicleParameters, 20, ...
		SteeringSubsystem=steeringSubsystem);
	[newStates, ~, ~, newSteering, ~, newCommanded] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 5], ...
		'lookAheadP', referencePath, newParameters, testCase.VehicleParameters, 20, SteeringSubsystem=steeringSubsystem);
	assert(max(abs(oldStates - newStates), [], 'all') < 1E-12);
	assert(max(abs(oldSteering - newSteering)) < 1E-12);
	assert(max(abs(oldCommanded - newCommanded)) < 1E-12);
	% The actuator did something: the run differs from the one without it
	assert(max(abs(newStates - noActuatorStates), [], 'all') > 1E-3);
	assert(max(abs(newSteering - newCommanded)) > 1E-3);
end

%% TEST case: without SteeringSubsystem, the command is the steering used; an early stop shortens it too
figNum = 20009;
titleString = sprintf('TEST case: steeringCommanded, and a bad SteeringSubsystem');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
wrongWay = struct('LookAheadDistance', 5, 'ProportionalGain', -0.01, 'MaxSteeringAngle', 30*pi/180);
[~, ~, t, steeringUsed, ~, steeringCommanded] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0.2 3*pi/180], 0.01, [0 5], ...
	'lookAheadP', [0 0; 200 0], wrongWay, testCase.VehicleParameters, 20, MaxLateralError=1);
assert(t(end) < 5);
assert(isequal(steeringUsed, steeringCommanded));
assert(numel(steeringCommanded)==numel(t));
errorID = '';
try
	fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], 'lookAheadP', [0 0; 200 0], wrongWay, ...
		testCase.VehicleParameters, 20, SteeringSubsystem=struct('Function', @sin));
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_st2dofClosedLoopControllerRK4:steeringSubsystem'));

%% TEST case: TireRelaxationLength gives exactly the run of fcn_VD_st2dofClosedLoopRK4
figNum = 20010;
titleString = sprintf('TEST case: TireRelaxationLength equals the older closed loop, alone and with an actuator');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
oldParameters = struct('LookAheadDistance', 10, 'SteeringGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
newParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
steeringSubsystem = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, ...
	'Parameters', fcn_VD_controllerSubsystemSteeringSecondOrder("defaults"));
noRelaxation = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 5], 'lookAheadP', referencePath, newParameters, loadedVehicle.vehicleParameters, 20);
relaxationChoices = {"rollingRadius", [], "rollingRadius", steeringSubsystem, [0.5 0.3], []};
for ith_choice = 1:2:numel(relaxationChoices)
	theseOptions = {'TireRelaxationLength', relaxationChoices{ith_choice}, 'SteeringSubsystem', relaxationChoices{ith_choice+1}};
	oldStates = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 5], @fcn_VD_controllerDriverPathLookAhead, referencePath, ...
		oldParameters, loadedVehicle.vehicleParameters, 20, theseOptions{:});
	newStates = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 5], 'lookAheadP', referencePath, ...
		newParameters, loadedVehicle.vehicleParameters, 20, theseOptions{:});
	assert(max(abs(oldStates - newStates), [], 'all') < 1E-12);
	assert(max(abs(newStates - noRelaxation), [], 'all') > 1E-4);   % it did something
end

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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
pParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5);
stateHistory = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], 'lookAheadP', [0 0; 100 0], ...
	pParameters, testCase.VehicleParameters, 20, FigNum=[]);
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);
assert(max(abs(vehicle.Y)) < 1E-12);   % on a straight path, it stays on it

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
pParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5);
stateHistory = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], 'lookAheadP', [0 0; 100 0], ...
	pParameters, testCase.VehicleParameters, 20, FigNum=-1);
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);
assert(max(abs(vehicle.Y)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'IntegralGain', 0.01, ...
	'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
Niterations = 2;

tic;
for ith_test = 1:Niterations
	stateHistory = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 2], 'lookAheadPID', referencePath, ...
		controllerParameters, testCase.VehicleParameters, 20, FigNum=[]);
end
slowMethod = toc;

tic;
for ith_test = 1:Niterations
	stateHistory = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 2], 'lookAheadPID', referencePath, ...
		controllerParameters, testCase.VehicleParameters, 20, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d runs of 2 s): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% An unknown controller name errors
	testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
	fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], 0.01, [0 1], 'noSuchController', [0 0; 100 0], ...
		struct(), testCase.VehicleParameters, 20);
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
