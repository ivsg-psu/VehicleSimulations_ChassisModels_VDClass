% script_test_fcn_VD_controllerDriverPath.m
% tests fcn_VD_controllerDriverPath.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_steeringController
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_steeringController
%   % * First write (W019, D015). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPath
%   % * Renamed from script_test_fcn_VD_steeringController and moved from Functions/Controllers to Functions/ControllersDriver (W064, D087, D102)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20013: lookAheadPCurvature equals lookAheadP on a straight and
%   % shortens its look-ahead on a 20 m bend; a bad MinLookAheadDistance
%   % stops with an error (W118)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_controllerDriverPath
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

%% DEMO case: P controller, vehicle 0.5 m left of a straight path
figNum = 10001;
titleString = sprintf('DEMO case: lookAheadP, vehicle 0.5 m left of a straight path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

referencePath = [0 0; 100 0];
vehicleState = struct('X', 10, 'Y', 0.5, 'Phi', 0);
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 30*pi/180);
[steeringAngle, controllerStateDerivatives, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadP', ...
	vehicleState, [], referencePath, controllerParameters, FigNum=figNum);

% Check variable types
assert(isnumeric(steeringAngle));
assert(isnumeric(controllerStateDerivatives));
assert(isstruct(controllerOutputs));

% Check variable sizes
assert(isequal(size(steeringAngle), [1 1]));
assert(isequal(size(controllerStateDerivatives), [1 0]));

% Check variable values: left of the path, so steer right (negative)
assert(abs(controllerOutputs.LateralOffset - 0.5) < 1E-12);
assert(abs(steeringAngle - (-0.1*0.5)) < 1E-12);
assert(isequal(controllerOutputs.LookAheadPoint, [15 0.5]));
assert(~controllerOutputs.Saturated);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: PID controller on the standard lane change, and what it needs
figNum = 10002;
titleString = sprintf('DEMO case: lookAheadPID on the standard lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

controllerInfo = fcn_VD_controllerDriverPath('lookAheadPID');
fprintf(1,'   %s has %d states (%s) and needs: %s\n', controllerInfo.Type, controllerInfo.NumStates, ...
	strjoin(controllerInfo.StateNames, ', '), strjoin(controllerInfo.ParameterNames, ', '));

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
vehicleState = struct('X', 70, 'Y', 0.2, 'Phi', 2*pi/180);
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'IntegralGain', 0.01, ...
	'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.01;
[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPID', ...
	vehicleState, [0.1 NaN NaN], referencePath, controllerParameters, deltaT, FigNum=figNum);

% Check variable sizes
assert(isequal(size(steeringAngle), [1 1]));
assert(isequal(size(nextControllerStates), [1 3]));

% Check variable values: the integral adds e*deltaT; the look-ahead point
% is remembered for the next derivative; the first call has no derivative
assert(abs(nextControllerStates(1) - (0.1 + controllerOutputs.LateralOffset*deltaT)) < 1E-12);
assert(isequal(nextControllerStates(2:3), controllerOutputs.LookAheadPoint));
assert(controllerOutputs.LateralRate==0);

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

%% TEST case: 'list' gives every controller name
figNum = 20001;
titleString = sprintf('TEST case: list of controller names');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

allNames = fcn_VD_controllerDriverPath('list');
assert(iscell(allNames));
assert(all(ismember({'lookAheadP','lookAheadPID','stateFeedback'}, allNames)));
% Every listed controller answers with its info
for ith_name = 1:numel(allNames)
	controllerInfo = fcn_VD_controllerDriverPath(allNames{ith_name});
	assert(strcmp(controllerInfo.Type, allNames{ith_name}));
	assert(numel(controllerInfo.InitialStates)==controllerInfo.NumStates);
end

%% TEST case: the type alone gives what the controller needs
figNum = 20002;
titleString = sprintf('TEST case: controller info');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerInfo = fcn_VD_controllerDriverPath('lookAheadP');
assert(controllerInfo.NumStates==0);
assert(isequal(size(controllerInfo.InitialStates), [1 0]));
assert(isequal(controllerInfo.ParameterNames, {'LookAheadDistance','ProportionalGain','MaxSteeringAngle'}));

controllerInfo = fcn_VD_controllerDriverPath("lookAheadPID");   % a string works too
assert(strcmp(controllerInfo.Type, 'lookAheadPID'));
assert(controllerInfo.NumStates==3);
assert(isequal(controllerInfo.StateNames, {'integralOfError','previousLookAheadX','previousLookAheadY'}));
assert(isequaln(controllerInfo.InitialStates, [0 NaN NaN]));
assert(all(ismember({'IntegralGain','DerivativeGain'}, controllerInfo.ParameterNames)));

%% TEST case: lookAheadP steers exactly as fcn_VD_controllerDriverPathLookAhead
figNum = 20003;
titleString = sprintf('TEST case: lookAheadP equals fcn_VD_controllerDriverPathLookAhead');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
oldParameters = struct('LookAheadDistance', 10, 'SteeringGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
newParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.0979, 'MaxSteeringAngle', 30*pi/180);
testPoses = [20 0.4 0; 60 1.0 0.05; 75 2.5 -0.03; 120 3.0 0.1; 30 -1 0.2];
for ith_pose = 1:size(testPoses,1)
	vehicleState = struct('X', testPoses(ith_pose,1), 'Y', testPoses(ith_pose,2), 'Phi', testPoses(ith_pose,3));
	oldSteering = fcn_VD_controllerDriverPathLookAhead(vehicleState, referencePath, oldParameters);
	newSteering = fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [], referencePath, newParameters);
	assert(abs(oldSteering - newSteering) < 1E-12);
end

%% TEST case: the PID's steering and next states, by hand
figNum = 20004;
titleString = sprintf('TEST case: PID steering and next states');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
vehicleState = struct('X', 10, 'Y', 0.3, 'Phi', 0);   % look-ahead point [15 0.3], error e = 0.3
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.2, 'IntegralGain', 0.05, ...
	'DerivativeGain', 0.03, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.1;
controllerStates = [0.4, 14.8, 0.25];   % integral of error, last look-ahead point
[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPID', ...
	vehicleState, controllerStates, referencePath, controllerParameters, deltaT);
lateralRate = (0.3 - 0.25)/deltaT;   % backward difference, 0.5 m/s to the left
assert(abs(controllerOutputs.LateralRate - lateralRate) < 1E-12);
assert(abs(steeringAngle - (-(0.2*0.3 + 0.05*0.4 + 0.03*lateralRate))) < 1E-12);
assert(max(abs(nextControllerStates - [0.4 + 0.3*deltaT, 15, 0.3])) < 1E-12);

%% TEST case: the derivative is of the vehicle's position, not of the error
figNum = 20010;
titleString = sprintf('TEST case: a sideways jump of the path gives no derivative spike');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same vehicle motion, measured against a path and against the same
% path jumped 1 m to the left: the error jumps by 1 m, the derivative
% (lateral rate) does not change
vehicleState = struct('X', 10, 'Y', 0.3, 'Phi', 0);
controllerParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.2, 'IntegralGain', 0, ...
	'DerivativeGain', 0.03, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.1;
[~, ~, outputsBefore] = fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 14.8 0.25], ...
	[0 0; 100 0], controllerParameters, deltaT);
[~, ~, outputsJumped] = fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 14.8 0.25], ...
	[0 1; 100 1], controllerParameters, deltaT);
assert(abs((outputsBefore.LateralOffset - outputsJumped.LateralOffset) - 1) < 1E-12);
assert(abs(outputsBefore.LateralRate - outputsJumped.LateralRate) < 1E-12);
assert(abs(outputsJumped.LateralRate - 0.5) < 1E-12);

%% TEST case: state feedback, by hand, with the heading error wrapped
figNum = 20011;
titleString = sprintf('TEST case: stateFeedback steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

controllerParameters = struct('LookAheadDistance', 0, 'ProportionalGain', 0.2, 'HeadingGain', 0.5, 'MaxSteeringAngle', 30*pi/180);
heading = 5*pi/180;
steeringAngle = fcn_VD_controllerDriverPath('stateFeedback', struct('X', 10, 'Y', 0.3, 'Phi', heading), [], ...
	[0 0; 100 0], controllerParameters);
assert(abs(steeringAngle - (-(0.2*0.3 + 0.5*heading))) < 1E-12);

% Driving along -X (path heading pi), vehicle heading -pi + 0.1: the
% heading error is 0.1 rad, not 0.1 - 2*pi
steeringAngle = fcn_VD_controllerDriverPath('stateFeedback', struct('X', 50, 'Y', 0, 'Phi', -pi + 0.1), [], ...
	[100 0; 0 0], controllerParameters);
assert(abs(steeringAngle - (-0.5*0.1)) < 1E-12);

%% TEST case: lookAheadPD's offset rate from the vehicle's states, by hand
figNum = 20012;
titleString = sprintf('TEST case: lookAheadPD offset rate');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Heading along the path: the look-ahead point moves sideways at V + L*r
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'DerivativeGain', 0.05, 'MaxSteeringAngle', 30*pi/180);
vehicleState = struct('X', 10, 'Y', 0.2, 'Phi', 0, 'U', 20, 'V', 0.1, 'r', 0.05);
[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPD', vehicleState, [], ...
	[0 0; 100 0], controllerParameters);
assert(isequal(size(nextControllerStates), [1 0]));
assert(abs(controllerOutputs.LateralRate - (0.1 + 10*0.05)) < 1E-12);
assert(abs(steeringAngle - (-(0.1*0.2 + 0.05*0.6))) < 1E-12);

% Heading 0.1 rad off the path, no sideways slip or yaw: the point moves
% sideways at U*sin(0.1)
vehicleState = struct('X', 10, 'Y', 0, 'Phi', 0.1, 'U', 20, 'V', 0, 'r', 0);
[~, ~, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPD', vehicleState, [], [0 0; 100 0], controllerParameters);
assert(abs(controllerOutputs.LateralRate - 20*sin(0.1)) < 1E-12);

% It needs U, V and r
errorID = '';
try
	fcn_VD_controllerDriverPath('lookAheadPD', struct('X', 10, 'Y', 0, 'Phi', 0), [], [0 0; 100 0], controllerParameters);
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_controllerDriverPath:missingField'));

%% TEST case: PID with Ki = Kd = 0 steers exactly as the P controller
figNum = 20005;
titleString = sprintf('TEST case: PID with no I or D equals P');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
vehicleState = struct('X', 52, 'Y', -1, 'Phi', -0.6);
pParameters = struct('LookAheadDistance', 3, 'ProportionalGain', 0.5, 'MaxSteeringAngle', 30*pi/180);
pidParameters = pParameters;
pidParameters.IntegralGain = 0;
pidParameters.DerivativeGain = 0;
pSteering = fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [], referencePath, pParameters);
pidSteering = fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [1.7 50 -3], referencePath, pidParameters, 0.01);
assert(abs(pSteering - pidSteering) < 1E-12);

%% TEST case: steering is limited, and Saturated says so
figNum = 20006;
titleString = sprintf('TEST case: steering limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
maxSteering = 30*pi/180;
controllerParameters = struct('LookAheadDistance', 0, 'ProportionalGain', 10, 'MaxSteeringAngle', maxSteering);
[steeringAngle, ~, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadP', ...
	struct('X', 10, 'Y', 2, 'Phi', 0), [], referencePath, controllerParameters);
assert(steeringAngle==-maxSteering);
assert(controllerOutputs.Saturated);
[steeringAngle, ~, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadP', ...
	struct('X', 10, 'Y', -2, 'Phi', 0), [], referencePath, controllerParameters);
assert(steeringAngle==maxSteering);
assert(controllerOutputs.Saturated);

%% TEST case: anti-windup stops the integral only when it would push further into the limit
figNum = 20007;
titleString = sprintf('TEST case: anti-windup');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
vehicleState = struct('X', 10, 'Y', 0.5, 'Phi', 0);   % e = 0.5 (left)
controllerParameters = struct('LookAheadDistance', 0, 'ProportionalGain', 10, 'IntegralGain', 1, ...
	'DerivativeGain', 0, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.1;

% Steering is at the RIGHT limit and the error pushes it further right:
% the integral stops
[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPID', ...
	vehicleState, [0 NaN NaN], referencePath, controllerParameters, deltaT);
assert(steeringAngle==-30*pi/180);
assert(controllerOutputs.Saturated);
assert(nextControllerStates(1)==0);

% Steering is at the LEFT limit (a large negative integral) and the error
% pulls it back: the integral keeps adding e*deltaT
[steeringAngle, nextControllerStates, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadPID', ...
	vehicleState, [-100 NaN NaN], referencePath, controllerParameters, deltaT);
assert(steeringAngle==30*pi/180);
assert(controllerOutputs.Saturated);
assert(abs(nextControllerStates(1) - (-100 + 0.5*deltaT)) < 1E-12);

%% TEST case: the look-ahead point follows the vehicle's heading
figNum = 20008;
titleString = sprintf('TEST case: look-ahead along the heading');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 30*pi/180);
heading = 10*pi/180;
[~, ~, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadP', ...
	struct('X', 20, 'Y', 0, 'Phi', heading), [], referencePath, controllerParameters);
assert(max(abs(controllerOutputs.LookAheadPoint - [20+10*cos(heading), 10*sin(heading)])) < 1E-12);
assert(abs(controllerOutputs.LateralOffset - 10*sin(heading)) < 1E-12);

% Look-ahead 0: the error is at the CG
controllerParameters.LookAheadDistance = 0;
[~, ~, controllerOutputs] = fcn_VD_controllerDriverPath('lookAheadP', ...
	struct('X', 20, 'Y', -0.7, 'Phi', heading), [], referencePath, controllerParameters);
assert(abs(controllerOutputs.LateralOffset - (-0.7)) < 1E-12);

%% TEST case: lookAheadPCurvature shortens its look-ahead in a bend
figNum = 20013;
titleString = sprintf('TEST case: lookAheadPCurvature on a straight and on a 20 m bend');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curveParameters = struct('LookAheadDistance', 15, 'MinLookAheadDistance', 4, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 30*pi/180);
pParameters = struct('LookAheadDistance', 15, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 30*pi/180);
% On a straight road it is lookAheadP exactly
referencePath = [0 0; 100 0];
vehicleState = struct('X', 20, 'Y', 0.6, 'Phi', 3*pi/180);
[curveSteering, ~, curveOutputs] = fcn_VD_controllerDriverPath('lookAheadPCurvature', vehicleState, [], referencePath, curveParameters);
[pSteering, ~, pOutputs] = fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [], referencePath, pParameters);
assert(abs(curveSteering - pSteering) < 1E-12);
assert(max(abs(curveOutputs.LookAheadPoint - pOutputs.LookAheadPoint)) < 1E-12);
% On a bend of radius 20 m (a car on it, heading along it), the path turns
% atan(15/20) = 0.64 rad toward the point 15 m straight ahead, so the
% look-ahead is 15/(1 + 0.64) = 9.1 m
bendAngles = linspace(-pi/2, pi/2, 400)';
referencePath = 20*[cos(bendAngles - pi/2) + 0, sin(bendAngles - pi/2) + 1];   % centre (0, 20), from (-20, 20) round through (0, 0)
referencePath = referencePath(referencePath(:,2) <= 20 & referencePath(:,1) >= -20, :);
vehicleState = struct('X', 0, 'Y', 0, 'Phi', 0);   % at the bottom of the circle, heading +X, the bend turning left
[~, ~, curveOutputs] = fcn_VD_controllerDriverPath('lookAheadPCurvature', vehicleState, [], referencePath, curveParameters);
usedLookAhead = norm(curveOutputs.LookAheadPoint - [0 0]);
fprintf(1,'   look-ahead used on the 20 m bend: %.2f m (15 m on a straight)\n', usedLookAhead);
assert(abs(usedLookAhead - 15/(1 + atan(15/20))) < 0.1);
% The shortest look-ahead holds
curveParameters.MinLookAheadDistance = 12;
[~, ~, curveOutputs] = fcn_VD_controllerDriverPath('lookAheadPCurvature', vehicleState, [], referencePath, curveParameters);
assert(abs(norm(curveOutputs.LookAheadPoint) - 12) < 1E-9);

%% TEST case: bad inputs stop with clear errors
figNum = 20009;
titleString = sprintf('TEST case: error messages');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
vehicleState = struct('X', 10, 'Y', 0, 'Phi', 0);
pParameters = struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5);
badCalls = { ...
	'fcn_VD_controllerDriverPath:unknownType',  @() fcn_VD_controllerDriverPath('noSuchController'); ...
	'fcn_VD_controllerDriverPath:badStates',    @() fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [1 2], referencePath, pParameters); ...
	'fcn_VD_controllerDriverPath:missingField', @() fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 NaN NaN], referencePath, pParameters, 0.01); ...
	'fcn_VD_controllerDriverPath:badDeltaT',    @() fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 NaN NaN], referencePath, ...
		struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'IntegralGain', 0, 'DerivativeGain', 0, 'MaxSteeringAngle', 0.5)); ...
	'fcn_VD_controllerDriverPath:missingField', @() fcn_VD_controllerDriverPath('lookAheadP', struct('X', 1, 'Y', 2), [], referencePath, pParameters); ...
	'fcn_VD_controllerDriverPath:badPath',      @() fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [], [0 0], pParameters); ...
	'fcn_VD_controllerDriverPath:badMinLookAhead', @() fcn_VD_controllerDriverPath('lookAheadPCurvature', vehicleState, [], referencePath, ...
		struct('LookAheadDistance', 5, 'MinLookAheadDistance', 6, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5))};
for ith_call = 1:size(badCalls,1)
	errorID = '';
	try
		badCalls{ith_call,2}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, badCalls{ith_call,1}), 'Call %d gave ''%s'', expected ''%s''.', ith_call, errorID, badCalls{ith_call,1});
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

steeringAngle = fcn_VD_controllerDriverPath('lookAheadP', struct('X', 10, 'Y', 0.5, 'Phi', 0), [], [0 0; 100 0], ...
	struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5), FigNum=[]);
assert(abs(steeringAngle + 0.05) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

steeringAngle = fcn_VD_controllerDriverPath('lookAheadP', struct('X', 10, 'Y', 0.5, 'Phi', 0), [], [0 0; 100 0], ...
	struct('LookAheadDistance', 5, 'ProportionalGain', 0.1, 'MaxSteeringAngle', 0.5), FigNum=-1);
assert(abs(steeringAngle + 0.05) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
vehicleState = struct('X', 70, 'Y', 0.2, 'Phi', 0.02);
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.1, 'IntegralGain', 0.01, ...
	'DerivativeGain', 0.02, 'MaxSteeringAngle', 30*pi/180);
Niterations = 200;

tic;
for ith_test = 1:Niterations
	steeringAngle = fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 69.9 0.19], referencePath, controllerParameters, 0.01, FigNum=[]);
end
slowMethod = toc;

tic;
for ith_test = 1:Niterations
	steeringAngle = fcn_VD_controllerDriverPath('lookAheadPID', vehicleState, [0 69.9 0.19], referencePath, controllerParameters, 0.01, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	fcn_VD_controllerDriverPath('noSuchController');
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
