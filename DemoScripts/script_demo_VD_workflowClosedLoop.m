% script_demo_VD_workflowClosedLoop.m
% The closed-loop workflow, one step at a time, told on ONE figure that
% fills in as the demo goes (the README's "How a simulation works"):
%
%   1. Maneuver    the reference path the vehicle must follow, and its speed
%   2. Driver      a steering controller looks ahead at the path and steers
%   3. Chassis     the st2dof vehicle, driven by that controller (closed loop:
%                  the vehicle's position goes back to the driver each step)
%   4. Assessment  how far off the path did it go, and was its steering
%                  something a real car could do?
%
% Each call is one block of a few lines, so it can be copied into your own
% script. To tune the driver's knobs, see Workflow 3a and 3b:
% script_demo_VD_trackOneSetting, script_demo_VD_tuneLookAhead.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowClosedLoop
%   % * First write (W033 round 2): menu item "Workflow 2 of 3", one
%   %   narrative figure (Sean, 2026-12-05 23:45)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowClosedLoop
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowClosedLoop
%   % * States read by name (vehicle.X), not by column number (W006)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
% The maneuver: a standard path (names: fcn_VD_fillStandardReferencePath)
% and a constant speed
pathName = 'laneChange';
speed = 20;                                  % m/s (about 45 mph)
% The driver: a controller by name (list: fcn_VD_controllerDriverPath('list'))
% and its knobs. These are a first guess, not tuned.
controllerType = 'lookAheadP';
controllerParameters = struct('LookAheadDistance', 10, ...   % m ahead of the CG
	'ProportionalGain', 0.05, ...                            % rad of steering per m of offset
	'MaxSteeringAngle', 30*pi/180);                          % rad, the steering's travel
% The grading: stay within 1 m of the path; steer at most 30 deg and
% 30 deg/s at the road wheels
maxLateralError = 1;                         % m
maxSteeringAngle = 30*pi/180;                % rad
maxSteeringRate = 30*pi/180;                 % rad/s
deltaT = 0.01;                               % s, the solver's (and the driver's) time step
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The one figure: the path on top, the error below
figWorkflow = figure(1); clf(figWorkflow);
set(figWorkflow, 'Name', 'Closed-loop workflow', 'NumberTitle', 'off');
% The story so far is written in the top strip, so it never covers the data
tilesWorkflow = tiledlayout(figWorkflow, 5, 1, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesWorkflow);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
pathAxes = nexttile(tilesWorkflow, [3 1]);
hold(pathAxes, 'on'); grid(pathAxes, 'on');
errorAxes = nexttile(tilesWorkflow);
hold(errorAxes, 'on'); grid(errorAxes, 'on');
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched to show the lane change)');
xlabel(errorAxes, 'Station along the path [m]'); ylabel(errorAxes, 'Lateral error [m]');

%% 1. Maneuver: where the vehicle must go
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(pathName, FigNum=-1);
% Add straight road after the path, so the vehicle can settle, and so the
% driver's look-ahead point stays on the path to the end
lastDirection = referencePath(end,:) - referencePath(end-1,:);
lastDirection = lastDirection/norm(lastDirection);
referencePath = [referencePath; referencePath(end,:) + (1:ceil(5*speed))'*lastDirection];

plot(pathAxes, referencePath(:,1), referencePath(:,2), 'k--', 'LineWidth', 1.5, 'DisplayName', 'reference path');
ylim(pathAxes, [min(referencePath(:,2)) - 1, max(referencePath(:,2)) + 1]);
legend(pathAxes, 'Location', 'southeast', 'Interpreter', 'none');
storyLines = {sprintf('1. Maneuver: %s, driven at %g m/s (%.0f mph). Dashed: the path to follow.', ...
	pathInfo.Name, speed, speed/0.44704)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. Driver: a look-ahead steering controller
% Each time step, the controller finds the point LookAheadDistance ahead of
% the vehicle, measures how far that point is from the path, and steers
% ProportionalGain times that offset back toward it.
controllerInfo = fcn_VD_controllerDriverPath(controllerType);
fprintf(1, '\nThe driver: %s, knobs: %s\n', controllerInfo.Type, strjoin(controllerInfo.ParameterNames, ', '));
storyLines{end+1} = sprintf('2. Driver: %s, looks %g m ahead, steers %g rad per m of offset there.', ...
	controllerType, controllerParameters.LookAheadDistance, controllerParameters.ProportionalGain);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Chassis: the st2dof vehicle, closed loop
% The vehicle starts on the path, at rest sideways: states [V r X Y Phi] =
% 0. Stop a little before the path's end so the look-ahead stays on it.
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
endTime = floor((pathLength - controllerParameters.LookAheadDistance - 2)/speed/deltaT)*deltaT;
[stateHistory, ~, timeHistory, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 endTime], ...
	controllerType, referencePath, controllerParameters, vehicleParameters, speed, FigNum=-1);
% The states by name (vehicle.X, vehicle.Y, ...) instead of by column
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);

plot(pathAxes, vehicle.X, vehicle.Y, 'b-', 'LineWidth', 2, 'DisplayName', 'vehicle (CG), st2dof');
storyLines{end+1} = sprintf('3. Chassis: st2dof follows the driver''s steering for %.1f s. Blue: where it went.', endTime);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. Assessment: is it good enough?
% The lateral error is the sideways distance from the path at each point.
% The tests: the error stays within maxLateralError, and the steering stays
% within what a driver or actuator can do.
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
assessmentTests = struct( ...
	'AssessmentStartTime', {-inf, -inf, -inf}, ...
	'AssessmentEndTime',   {inf, inf, inf}, ...
	'AssessmentThreshold', {maxLateralError, maxSteeringAngle, maxSteeringRate}, ...
	'AssessmentSignal',    {'lateralError', 'steeringAngle', 'steeringRate'});
testResults = fcn_VD_driverAssessment(referencePath, [timeHistory vehicle.X vehicle.Y], assessmentTests, ...
	SteeringHistory=[timeHistory steeringUsed], FigNum=-1);
flagPassAll = all([testResults.FlagPass]);

% The allowed band, the error, and its worst point
stationRange = [min(stations) max(stations)];
fill(errorAxes, stationRange([1 2 2 1]), maxLateralError*[-1 -1 1 1], [0.85 0.95 0.85], ...
	'EdgeColor', 'none', 'DisplayName', sprintf('allowed (within %g m)', maxLateralError));
plot(errorAxes, stations, lateralErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'lateral error (+ = left)');
[~, worstIndex] = max(abs(lateralErrors));
plot(errorAxes, stations(worstIndex), lateralErrors(worstIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'largest error');
plot(pathAxes, vehicle.X(worstIndex), vehicle.Y(worstIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'largest error');
legend(errorAxes, 'Location', 'southeast');

fprintf(1, '\nAssessment of %s on %s at %g m/s:\n', controllerType, pathName, speed);
for ith_test = 1:numel(testResults)
	fprintf(1, '   %-14s %-4s largest |value| %.3g (limit %.3g)\n', testResults(ith_test).Signal, ...
		fcn_INTERNAL_passText(testResults(ith_test).FlagPass), testResults(ith_test).MaxAbsValue, ...
		assessmentTests(ith_test).AssessmentThreshold);
end
storyLines{end+1} = sprintf(['4. Assessment: largest error %.2f m (limit %g m); steering up to %.1f deg ' ...
	'and %.1f deg/s (limits %g, %g). Result: %s.'], errorSummary.MaxAbs, maxLateralError, ...
	testResults(2).MaxAbsValue*180/pi, testResults(3).MaxAbsValue*180/pi, maxSteeringAngle*180/pi, ...
	maxSteeringRate*180/pi, fcn_INTERNAL_passText(flagPassAll));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
storyLines{end+1} ='Next: change the knobs (Settings, EDIT HERE) and run again, or search them: script_demo_VD_trackOneSetting, then script_demo_VD_tuneLookAhead.';
fcn_INTERNAL_tellStory(storyText, storyLines, 0);
title(pathAxes, sprintf('Closed-loop workflow: %s drives st2dof on the %s path: %s', controllerType, pathInfo.Name, ...
	fcn_INTERNAL_passText(flagPassAll)), 'Interpreter', 'none');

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

%% fcn_INTERNAL_tellStory
function fcn_INTERNAL_tellStory(storyText, storyLines, pauseSeconds)
% Shows the story so far on the figure and prints its newest line, then
% waits so it can be read
set(storyText, 'String', storyLines);
fprintf(1, '%s\n', storyLines{end});
drawnow;
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_tellStory

%% fcn_INTERNAL_passText
function textOut = fcn_INTERNAL_passText(flagPass)
% 'PASS' or 'FAIL'
if flagPass
	textOut = 'PASS';
else
	textOut = 'FAIL';
end
end % Ends fcn_INTERNAL_passText
