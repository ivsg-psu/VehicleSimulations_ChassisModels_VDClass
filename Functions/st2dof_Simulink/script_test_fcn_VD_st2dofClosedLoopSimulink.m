% script_test_fcn_VD_st2dofClosedLoopSimulink.m
% tests fcn_VD_st2dofClosedLoopSimulink.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st2dofClosedLoopSimulink
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * First write, as a placeholder (W038)
%   % * Real cases (W028): sizes, and agreement with the MATLAB twin
%   %   (fcn_VD_st2dofClosedLoopRK4) within fcn_VD_getTestTolerances
%   % * Shared settings moved into fcn_INTERNAL_sharedSettings, called
%   %   in each section, so every section passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs them one at a time).
%   %   VDCore W065.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * Moved from Functions/Controllers to Functions/st2dof_Simulink, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * States read by name (vehicle.Y), not by column number (W006)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * New case 20002: a steering actuator, against the MATLAB twin (SUB-Q003)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

% Shared settings (the Prius at 20 m/s, the look-ahead controller) come
% from fcn_INTERNAL_sharedSettings at the end of this script, called in
% each section, so every section also runs on its own.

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

%% DEMO case: start 1 m right of a straight path and drive onto it
figNum = 10001;
titleString = sprintf('DEMO case: start 1 m right of a straight path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
initialStates = [0 0 0 -1 0]; % [V r X Y Phi]
referencePath = [0 0; 500 0];

[stateTrajectory, t, steeringUsed] = fcn_VD_st2dofClosedLoopSimulink( ...
	initialStates, deltaT, [0 15], 'fcn_VD_controllerDriverPathLookAhead', ...
	referencePath, controllerParameters, vehicleParameters, U, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,2)==5);
assert(size(stateTrajectory,1)>=1);
assert(isequal(size(t),[size(stateTrajectory,1) 1]));
assert(isequal(size(steeringUsed),[size(stateTrajectory,1) 1]));

% Check variable values
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
assert(abs(vehicle.Y(end)) < 0.05);   % ends near the path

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

%% TEST case: agrees with the MATLAB twin on a straight path and a circle
figNum = 20001;
titleString = sprintf('TEST case: agrees with fcn_VD_st2dofClosedLoopRK4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
angles = linspace(0, 2*pi, 400)';
testPaths = {[0 0; 500 0], [50*sin(angles) 50-50*cos(angles)]};
testStarts = {[0 0 0 -1 0], [0 0 0 0 0]};
for ith_path = 1:numel(testPaths)
	[statesSIM, tSIM, steerSIM] = fcn_VD_st2dofClosedLoopSimulink(testStarts{ith_path}, deltaT, [0 10], ...
		'fcn_VD_controllerDriverPathLookAhead', testPaths{ith_path}, controllerParameters, vehicleParameters, U);
	[statesMAT, tMAT, steerMAT] = fcn_VD_st2dofClosedLoopRK4(testStarts{ith_path}, deltaT, [0 10], ...
		@fcn_VD_controllerDriverPathLookAhead, testPaths{ith_path}, controllerParameters, vehicleParameters, U);
	assert(isequal(size(statesSIM), size(statesMAT)));
	maxDifference = max([max(abs(tSIM - tMAT)); max(abs(statesSIM - statesMAT), [], 'all'); max(abs(steerSIM - steerMAT))]);
	fprintf(1,'   path %d: max difference MATLAB vs Simulink %.3e\n', ith_path, maxDifference);
	assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
end


%% TEST case: with a steering actuator, agrees with the MATLAB twin (SUB-Q003)
figNum = 20002;
titleString = sprintf('TEST case: SteeringSubsystem agrees with fcn_VD_st2dofClosedLoopRK4');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
actuatorFunctions = {@fcn_VD_controllerSubsystemSteeringFirstOrder, @fcn_VD_controllerSubsystemSteeringSecondOrder};
for ith_actuator = 1:numel(actuatorFunctions)
	steeringSubsystem = struct('Function', actuatorFunctions{ith_actuator}, 'Parameters', actuatorFunctions{ith_actuator}("defaults"));
	[statesSIM, ~, steerSIM, commandSIM] = fcn_VD_st2dofClosedLoopSimulink([0 0 0 -1 0], deltaT, [0 10], ...
		'fcn_VD_controllerDriverPathLookAhead', [0 0; 500 0], controllerParameters, vehicleParameters, U, SteeringSubsystem=steeringSubsystem);
	[statesMAT, ~, steerMAT, ~, commandMAT] = fcn_VD_st2dofClosedLoopRK4([0 0 0 -1 0], deltaT, [0 10], ...
		@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U, SteeringSubsystem=steeringSubsystem);
	maxDifference = max([max(abs(statesSIM - statesMAT), [], 'all'); max(abs(steerSIM - steerMAT)); max(abs(commandSIM - commandMAT))]);
	fprintf(1,'   actuator %d: max difference MATLAB vs Simulink %.3e\n', ith_actuator, maxDifference);
	assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));
	assert(max(abs(steerSIM - commandSIM)) > 1E-4);   % the actuator did something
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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
stateTrajectory = fcn_VD_st2dofClosedLoopSimulink([0 0 0 -1 0], deltaT, [0 1], ...
	'fcn_VD_controllerDriverPathLookAhead', [0 0; 500 0], controllerParameters, vehicleParameters, U, FigNum=-1);
assert(size(stateTrajectory,2)==5);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	% A controller given as a handle instead of a name
	[vehicleParameters, ~, ~, controllerParameters] = fcn_INTERNAL_sharedSettings();
	fcn_VD_st2dofClosedLoopSimulink([0 0 0 0 0], 0.01, [0 1], ...
		@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, 20);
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
function [vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings()
% The settings every section uses: the standard Prius at 20 m/s and its
% time step (fcn_VD_fillStandardTestCase), and the look-ahead controller.
standardCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = standardCase.VehicleParameters;
U = standardCase.U;
deltaT = standardCase.DeltaT;
controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
end % Ends fcn_INTERNAL_sharedSettings
