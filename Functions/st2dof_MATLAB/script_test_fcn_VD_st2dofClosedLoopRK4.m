% script_test_fcn_VD_st2dofClosedLoopRK4.m
% tests fcn_VD_st2dofClosedLoopRK4.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st2dofClosedLoopRK4
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * First write, as a placeholder (W038)
%   % * Real cases (W028)
%   % * Shared settings moved into fcn_INTERNAL_sharedSettings, called
%   %   in each section, so every section passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs them one at a time).
%   %   The FigNum=-1 case makes its own reference run. VDCore W065.
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * New TEST case for the MaxLateralError option (W019).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * Moved from Functions/Controllers to Functions/st2dof_MATLAB, name unchanged (W043, D065)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * States read by name (vehicle.Y), not by column number (W006)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Use the standard closed-loop paths from fcn_VD_fillStandardTestCase
%   once they exist (a corner at 10 m/s, a lane change at 20 and 30 m/s).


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

[stateTrajectory, t, steeringUsed, lateralOffsets] = fcn_VD_st2dofClosedLoopRK4( ...
	initialStates, deltaT, [0 15], @fcn_VD_controllerDriverPathLookAhead, ...
	referencePath, controllerParameters, vehicleParameters, U, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));
assert(isnumeric(lateralOffsets));

% Check variable sizes
numTimes = numel(0:deltaT:15);
assert(isequal(size(stateTrajectory),[numTimes 5]));
assert(isequal(size(t),[numTimes 1]));
assert(isequal(size(steeringUsed),[numTimes 1]));
assert(isequal(size(lateralOffsets),[numTimes 1]));

% Check variable values
assert(isequal(stateTrajectory(1,:), initialStates));
assert(steeringUsed(1) > 0);                         % right of the path: steer left
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);   % the states by name
assert(abs(vehicle.Y(end)) < 0.05);                  % ends near the path
assert(all(isfinite(stateTrajectory(:))));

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

%% TEST case: on the path, the vehicle stays on it exactly
figNum = 20001;
titleString = sprintf('TEST case: on the path, stays on it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
stateTrajectory = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U);
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);
assert(all([vehicle.V vehicle.r vehicle.Y vehicle.Phi]==0, 'all'));
assert(abs(vehicle.X(end) - U*5) < 1E-9);    % X = U*t

%% TEST case: mirror image, left start gives the mirrored trajectory
figNum = 20002;
titleString = sprintf('TEST case: left and right starts are mirror images');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
statesRight =fcn_VD_st2dofClosedLoopRK4([0 0 0 -1 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U);
statesLeft = fcn_VD_st2dofClosedLoopRK4([0 0 0 1 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U);
% V, r, Y and Phi change sign; X does not
right = fcn_VD_statesToStruct(statesRight, 'st2dof', FigNum=-1);
left = fcn_VD_statesToStruct(statesLeft, 'st2dof', FigNum=-1);
assert(max(abs([right.V right.r right.Y right.Phi] + [left.V left.r left.Y left.Phi]), [], 'all') < 1E-12);
assert(max(abs(right.X - left.X)) < 1E-12);

%% TEST case: follows a left-turning circle of radius 50 m
figNum = 20003;
titleString = sprintf('TEST case: follows a circle of radius 50 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
angles = linspace(0, 2*pi, 400)';
referencePath = [50*sin(angles) 50-50*cos(angles)];
[stateTrajectory, ~, steeringUsed] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 10], ...
	@fcn_VD_controllerDriverPathLookAhead, referencePath, controllerParameters, vehicleParameters, U);
% A proportional-only look-ahead controller settles OUTSIDE a curve: it
% needs a steady offset to make the steady steering (here about 2.9 m and
% 4.2 deg, measured 2026-12-02). That is the controller's real behavior,
% not a simulation error; integral action (W050's PID variants) removes it.
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);
radiusErrors = sqrt(vehicle.X.^2 + (vehicle.Y-50).^2) - 50;
assert(all(radiusErrors(end-100:end) > 2.5 & radiusErrors(end-100:end) < 3.3));  % settled, outside
assert(max(radiusErrors(end-100:end)) - min(radiusErrors(end-100:end)) < 0.2);   % steady
assert(mean(steeringUsed(end-100:end)) > 0);                                      % a left turn steers left

%% TEST case: a controller with only one output gives NaN offsets
figNum = 20004;
titleString = sprintf('TEST case: one-output controller');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
zeroController =@(vehicleState, referencePath, controllerParameters) 0;
[stateTrajectory, ~, steeringUsed, lateralOffsets] = fcn_VD_st2dofClosedLoopRK4([0 0 0 2 0], deltaT, [0 1], ...
	zeroController, [0 0; 500 0], controllerParameters, vehicleParameters, U);
assert(all(isnan(lateralOffsets)));
assert(all(steeringUsed==0));
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);
assert(all(vehicle.Y==2));

%% TEST case: MaxLateralError stops a failed run early, and only then
figNum = 20005;
titleString = sprintf('TEST case: MaxLateralError stops a failed run');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
% No steering at all, heading 0.1 rad off the path: drifts away and must stop
zeroController =@(vehicleState, referencePath, controllerParameters) 0;
[stateTrajectory, t, steeringUsed, lateralOffsets] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0.1], deltaT, [0 5], ...
	zeroController, [0 0; 500 0], controllerParameters, vehicleParameters, U, MaxLateralError=1);
assert(numel(t) < numel(0:deltaT:5));                          % stopped early
assert(isequal(size(stateTrajectory), [numel(t) 5]));
assert(numel(steeringUsed)==numel(t) && numel(lateralOffsets)==numel(t));
vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);
assert(abs(vehicle.Y(end)) > 1);                               % stopped past 1 m ...
assert(all(abs(vehicle.Y(1:end-1)) <= 1));                     % ... and not before
% A run that stays within the limit is the same as one without it
statesWithLimit = fcn_VD_st2dofClosedLoopRK4([0 0 0 -0.5 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U, MaxLateralError=1);
statesWithoutLimit = fcn_VD_st2dofClosedLoopRK4([0 0 0 -0.5 0], deltaT, [0 5], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U);
assert(isequal(statesWithLimit, statesWithoutLimit));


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

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
stateTrajectory = fcn_VD_st2dofClosedLoopRK4([0 0 0 -1 0], deltaT, [0 1], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U, FigNum=[]);
assert(size(stateTrajectory,2)==5);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

[vehicleParameters, U, deltaT, controllerParameters] = fcn_INTERNAL_sharedSettings();
stateTrajectory = fcn_VD_st2dofClosedLoopRK4([0 0 0 -1 0], deltaT, [0 1], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U, FigNum=[]);
stateTrajectoryFast = fcn_VD_st2dofClosedLoopRK4([0 0 0 -1 0], deltaT, [0 1], ...
	@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, U, FigNum=-1);
assert(isequal(stateTrajectoryFast, stateTrajectory));   % fast mode gives the same answer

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
	% An end time before the start time
	[vehicleParameters, ~, ~, controllerParameters] = fcn_INTERNAL_sharedSettings();
	fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [5 0], ...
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
