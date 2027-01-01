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
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * TEST cases 20006 to 20009 and a bad call for the new option
%   %   SteeringSubsystem (W010, D175): off changes nothing; a lag delays
%   %   the lane change; the rate and angle limits act; the time step
%   %   changes the path by millimeters. fcn_INTERNAL_sharedSettings also
%   %   gives the lane change and its lane width.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * TEST case 20010 for TireRelaxationLength (W131)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofClosedLoopRK4
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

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

%% TEST case: SteeringSubsystem off (the default) changes nothing
figNum = 20006;
titleString = sprintf('TEST case: SteeringSubsystem=[] is the same as no option');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters, lanePath] = fcn_INTERNAL_sharedSettings();
[statesPlain, tPlain, usedPlain, offsetsPlain, commandedPlain] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], ...
	@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U);
[statesOff, tOff, usedOff, offsetsOff] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], ...
	@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, SteeringSubsystem=[]);
assert(isequal(statesOff, statesPlain) && isequal(tOff, tPlain) && isequal(usedOff, usedPlain) && isequaln(offsetsOff, offsetsPlain));
% With no actuator, the tires get exactly what the controller asked for
assert(isequal(commandedPlain, usedPlain));

%% TEST case: a steering actuator makes the lane change later; a slower one, later still
figNum = 20007;
titleString = sprintf('TEST case: a first-order steering actuator delays the lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same driver and lane change, with no actuator and with first-order
% actuators of time constant 0.1, 0.2 and 0.3 s. The wheels trail the
% command, so the car reaches the middle of the two lanes later, the more
% so the slower the actuator. (Whether the PEAK error grows depends on the
% driver: a look-ahead driver that cuts the corner can even gain from a
% slightly slow actuator; see Documentation_VDClass_SteeringSubsystem.md. The st5dof
% and dt7dof tests check the peak error with a short-look-ahead driver.)
[vehicleParameters, U, deltaT, controllerParameters, lanePath, laneWidth] = fcn_INTERNAL_sharedSettings();
timeConstants = [0 0.1 0.2 0.3];
halfwayTimes = nan(size(timeConstants));
largestGaps = nan(size(timeConstants));
for ith_lag = 1:numel(timeConstants)
	steeringActuator = [];   % no actuator
	if timeConstants(ith_lag) > 0
		actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
		actuatorParameters.TimeConstant = timeConstants(ith_lag);
		steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
	end
	[stateTrajectory, t, steeringUsed, ~, steeringCommanded] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], ...
		@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, SteeringSubsystem=steeringActuator);
	vehicle = fcn_VD_statesToStruct(stateTrajectory, 'st2dof', FigNum=-1);
	halfwayTimes(ith_lag) = t(find(vehicle.Y >= laneWidth/2, 1));
	largestGaps(ith_lag) = max(abs(steeringCommanded - steeringUsed));
	fprintf(1,'   time constant %.1f s: reaches mid-lanes at %.2f s; largest command-to-wheel gap %.4f rad\n', ...
		timeConstants(ith_lag), halfwayTimes(ith_lag), largestGaps(ith_lag));
end
assert(all(diff(halfwayTimes) > 0));        % later with each slower actuator
assert(largestGaps(1) == 0);               % no actuator: the wheels get the command
assert(all(diff(largestGaps) > 0));         % the wheels trail the command more

%% TEST case: the actuator's rate and angle limits act
figNum = 20008;
titleString = sprintf('TEST case: the steering actuator''s rate and angle limits act');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A fast actuator (0.05 s) held to 0.01 rad of road-wheel angle and
% 0.05 rad/s: the controller asks for more than both, the tires never get
% more than either. Each step's angle is the actuator's mean over the
% step, so from step to step it moves at most the rate times deltaT.
[vehicleParameters, U, deltaT, controllerParameters, lanePath] = fcn_INTERNAL_sharedSettings();
actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
actuatorParameters.TimeConstant = 0.05;
actuatorParameters.MaxSteeringRate = 0.05;    % rad/s
actuatorParameters.MaxSteeringAngle = 0.01;   % rad
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
[~, ~, steeringUsed, ~, steeringCommanded] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], ...
	@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, SteeringSubsystem=steeringActuator);
fprintf(1,'   asked up to %.4f rad, got up to %.4f rad; fastest step %.4f rad/s\n', max(abs(steeringCommanded)), ...
	max(abs(steeringUsed)), max(abs(diff(steeringUsed)))/deltaT);
assert(max(abs(steeringCommanded)) > actuatorParameters.MaxSteeringAngle);   % asked for more ...
assert(max(abs(steeringUsed)) <= actuatorParameters.MaxSteeringAngle);       % ... got no more
assert(max(abs(diff(steeringUsed)))/deltaT <= actuatorParameters.MaxSteeringRate*(1 + 1E-9));
assert(abs(max(abs(steeringUsed)) - actuatorParameters.MaxSteeringAngle) < 1E-12);   % it reached the limit

%% TEST case: the answer does not hang on the time step
figNum = 20009;
titleString = sprintf('TEST case: with an actuator, a 10 times smaller time step changes the path by centimeters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The actuator is called once per step and its MEAN angle over the step is
% held (a zero-order hold), an approximation that is exact as deltaT goes
% to zero. A smaller step also samples the controller more often, which
% changes the path a little even with no actuator. Measured 2026-12-21
% (25 m/s, a lane change whose path peaks 5.3 to 6.2 m left): deltaT 0.01
% and 0.001 s differ by at most 1.6 cm with no actuator and 3.0 cm with a
% 0.2 s actuator. Limit: 5 cm (under 1 percent of the peak).
[vehicleParameters, ~, ~, controllerParameters, lanePath] = fcn_INTERNAL_sharedSettings();
actuatorParameters = fcn_VD_controllerSubsystemSteeringFirstOrder("defaults");
actuatorParameters.TimeConstant = 0.2;
largestDifferences = nan(1,2);
for ith_case = 1:2
	steeringActuator = [];   % first with no actuator, then with one
	if ith_case == 2
		steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, 'Parameters', actuatorParameters);
	end
	[statesCoarse, tCoarse] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 6], ...
		@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, 25, SteeringSubsystem=steeringActuator);
	[statesFine, tFine] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.001, [0 6], ...
		@fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, 25, SteeringSubsystem=steeringActuator);
	coarse = fcn_VD_statesToStruct(statesCoarse, 'st2dof', FigNum=-1);
	fine = fcn_VD_statesToStruct(statesFine, 'st2dof', FigNum=-1);
	largestDifferences(ith_case) = max(abs(coarse.Y - interp1(tFine, fine.Y, tCoarse)));
end
fprintf(1,'   largest difference in Y: %.4f m with no actuator, %.4f m with a 0.2 s actuator\n', largestDifferences);
assert(largestDifferences(2) < 0.05);


%% TEST case: TireRelaxationLength: off changes nothing; on, it matches the exact solution
figNum = 20010;
titleString = sprintf('TEST case: TireRelaxationLength, tire forces that relax over a rolling distance (W131)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicleParameters, U, deltaT, controllerParameters, lanePath] = fcn_INTERNAL_sharedSettings();
% (1) Off (the default) is the same as no option, bit for bit
statesPlain = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], @fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U);
statesOff = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 6], @fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, ...
	TireRelaxationLength=[]);
assert(isequal(statesOff, statesPlain));
% (2) A steering step against the exact answer (a second source): with the
% two relaxed axle forces as states the model is linear, so expm solves it
m = vehicleParameters.Mass; Izz = vehicleParameters.Izz;
L = vehicleParameters.DistancesWheelbase; b = vehicleParameters.DistancesCGFromRearAxle; a = L - b;
Cf = vehicleParameters.TireFrontCorneringCoefficient*m*9.81*b/L;   % N/rad, front axle
Cr = vehicleParameters.TireRearCorneringCoefficient*m*9.81*a/L;
stepAngle = 1*pi/180;
stepDriver = @(vehicleState, referencePath, parameters) parameters.StepAngle*(vehicleState.X >= 0.5*vehicleState.U);   % after 0.5 s
for speed = [5 20]
	for relaxationLength = [0.01 0.5 2]
		[states, t] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 3], stepDriver, [0 0; 100 0], struct('StepAngle', stepAngle), ...
			vehicleParameters, speed, TireRelaxationLength=relaxationLength);
		stepRow = find(states(:,3) >= 0.5*speed, 1);
		systemMatrix = [0 -speed 1/m 1/m; 0 0 a/Izz -b/Izz; ...
			-[Cf Cf*a 0 0]/relaxationLength - [0 0 speed 0]/relaxationLength; ...
			-[Cr -Cr*b 0 0]/relaxationLength - [0 0 0 speed]/relaxationLength];
		oneStep = expm([systemMatrix, [0; 0; Cf*speed/relaxationLength*stepAngle; 0]; zeros(1,5)]*0.01);
		exactState = [0; 0; 0; 0; 1];
		exactMotion = zeros(numel(t), 2);   % [V r]
		for ith_time = stepRow+1:numel(t)
			exactState = oneStep*exactState;
			exactMotion(ith_time,:) = exactState(1:2)';
		end
		assert(max(abs(states(:,1:2) - exactMotion), [], 'all') < 1E-5);
	end
end
% (3) "rollingRadius" is the axle's rolling radius
brushParameters = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
statesWord = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 3], @fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, ...
	TireRelaxationLength="rollingRadius");
statesNumber = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, [0 3], @fcn_VD_controllerDriverPathLookAhead, lanePath, controllerParameters, vehicleParameters, U, ...
	TireRelaxationLength=brushParameters.Re(:)');
assert(isequal(statesWord, statesNumber));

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

%% BUG case: a slow car must not swing for seconds when the tires relax (B016)
figNum = 90001;
titleString = sprintf('BUG case: the yaw rate settles at 5 m/s with TireRelaxationLength="rollingRadius"');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A 2-degree steering step through the 3.5 Hz actuator. With the first
% default, one tire circumference (2 m), the yaw rate passed its steady
% value by 43 percent and still swung 3 s later
vehicleParameters = fcn_INTERNAL_sharedSettings();
steeringActuator = struct('Function', @fcn_VD_controllerSubsystemSteeringSecondOrder, ...
	'Parameters', fcn_VD_controllerSubsystemSteeringSecondOrder("defaults"));
stepDriver = @(vehicleState, referencePath, parameters) parameters.StepAngle*(vehicleState.X >= 0.5*vehicleState.U);   % after 0.5 s
[states, t] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 4], stepDriver, [0 0; 100 0], struct('StepAngle', 2*pi/180), ...
	vehicleParameters, 5, SteeringSubsystem=steeringActuator, TireRelaxationLength="rollingRadius");
yawRatios = states(:,2)/states(end,2);
assert(max(yawRatios) < 1.1);
assert(all(abs(yawRatios(t >= 1) - 1) < 0.05));   % within 5 percent from 0.5 s after the step

%% Fail conditions
if 1==0
	% An end time before the start time
	[vehicleParameters, ~, ~, controllerParameters] = fcn_INTERNAL_sharedSettings();
	fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [5 0], ...
		@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, 20);
	% A SteeringSubsystem without its Parameters field
	fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], 0.01, [0 5], ...
		@fcn_VD_controllerDriverPathLookAhead, [0 0; 500 0], controllerParameters, vehicleParameters, 20, ...
		SteeringSubsystem=struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder));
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
function [vehicleParameters, U, deltaT, controllerParameters, lanePath, laneWidth] = fcn_INTERNAL_sharedSettings()
% The settings every section uses: the standard Prius at 20 m/s and its
% time step (fcn_VD_fillStandardTestCase), and the look-ahead controller;
% for the steering-actuator cases, the standard 60 m lane change with
% 150 m of straight road after it, and its lane width.
standardCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = standardCase.VehicleParameters;
U = standardCase.U;
deltaT = standardCase.DeltaT;
controllerParameters = struct('LookAheadDistance',10,'SteeringGain',0.02,'MaxSteeringAngle',pi/6);
[lanePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=60, FigNum=-1);
lanePath = [lanePath; lanePath(end,:) + [150 0]];
laneWidth = pathInfo.LaneWidth;
end % Ends fcn_INTERNAL_sharedSettings
