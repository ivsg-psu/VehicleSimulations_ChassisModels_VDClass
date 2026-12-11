% script_demo_VD_assessment.m
% Assessment: was a run good enough? One closed-loop run (the same as
% Workflow 2: a look-ahead driver on the lane change at 20 m/s) is judged
% by six tests, each a threshold on one signal inside a time window (one
% is strict on purpose, so it fails):
%
%   where the vehicle was    fcn_VD_errorAssessment, Signal='lateralError'
%   when it got there        fcn_VD_errorAssessment, Signal='arrivalTimeError'
%   how hard it steered      fcn_VD_inputAssessment, Signal='steeringAngle'
%                            and 'steeringRate'
%   all tests in one call    fcn_VD_driverAssessment
%
% One figure fills in as the demo goes and ends on the money plot: how
% close each test came to its limit.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_assessment
%   % * First write (W033): menu item "Assessment", one narrative figure
%   %   (L010)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_assessment
%   % * States read by name (vehicle.X), not by column number (W006)

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% Settings (EDIT HERE)
% The run: the same maneuver, driver and knobs as Workflow 2
% (script_demo_VD_workflowClosedLoop)
pathName = 'laneChange';
speed = 20;                                  % m/s
controllerType = 'lookAheadP';
controllerParameters = struct('LookAheadDistance', 10, 'ProportionalGain', 0.05, 'MaxSteeringAngle', 30*pi/180);
deltaT = 0.01;                               % s
% The tests: a threshold and a time window each (-inf, inf: the whole run)
maxLateralError = 1;                         % m, the whole run
tightLateralError = 0.25;                    % m, the whole run: a stricter grader
settledLateralError = 0.05;                  % m, in the last settleSeconds of the run
settleSeconds = 2;                           % s
maxArrivalTimeError = 0.1;                   % s, the whole run
maxSteeringAngle = 30*pi/180;                % rad (D020)
maxSteeringRate = 30*pi/180;                 % rad/s (D020)
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The run to judge (closed loop, as in Workflow 2)
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(pathName, FigNum=-1);
% Straight road after the path, so the vehicle can settle
lastDirection = referencePath(end,:) - referencePath(end-1,:);
lastDirection = lastDirection/norm(lastDirection);
referencePath = [referencePath; referencePath(end,:) + (1:ceil(5*speed))'*lastDirection];
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
pathStations = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
endTime = floor((pathStations(end) - controllerParameters.LookAheadDistance - 2)/speed/deltaT)*deltaT;
[stateHistory, ~, timeHistory, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 endTime], ...
	controllerType, referencePath, controllerParameters, vehicleParameters, speed, FigNum=-1);
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);   % the states by name
measuredTrajectory = [timeHistory vehicle.X vehicle.Y];   % [t X Y] of the CG (README C8)
steeringHistory = [timeHistory steeringUsed];             % [t steering angle]
% When the vehicle SHOULD be at each point: the path driven at the speed
referenceTrajectory = [pathStations/speed referencePath];

%% The one figure: four signals, then how close each test came to its limit
figAssessment = figure(1); clf(figAssessment);
set(figAssessment, 'Name', 'Assessment', 'NumberTitle', 'off');
tilesAssessment = tiledlayout(figAssessment, 7, 2, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesAssessment, [1 2]);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 9, 'Interpreter', 'none');
lateralAxes = nexttile(tilesAssessment, [2 1]);
arrivalAxes = nexttile(tilesAssessment, [2 1]);
angleAxes = nexttile(tilesAssessment, [2 1]);
rateAxes = nexttile(tilesAssessment, [2 1]);
signalAxes = [lateralAxes arrivalAxes angleAxes rateAxes];
for ith_axes = 1:numel(signalAxes)
	hold(signalAxes(ith_axes), 'on'); grid(signalAxes(ith_axes), 'on');
	xlabel(signalAxes(ith_axes), 'Time [s]');
	xlim(signalAxes(ith_axes), [0 endTime]);
end
ylabel(lateralAxes, 'Lateral error [m]'); ylabel(arrivalAxes, 'Arrival-time error [s]');
ylabel(angleAxes, 'Steering angle [deg]'); ylabel(rateAxes, 'Steering rate [deg/s]');

storyLines = {sprintf(['The run: %s drives st2dof on the %s path at %g m/s for %.1f s (Workflow 2). ' ...
	'Each test: a limit on one signal, inside a time window (green: allowed).'], controllerType, ...
	pathInfo.Name, speed, endTime)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 1. Where it was: lateral error, whole run and settled at the end
[flagPassLateral, ~, maxLateral, errorTime, lateralErrors] = fcn_VD_errorAssessment(referencePath, ...
	measuredTrajectory, -inf, inf, maxLateralError, FigNum=-1);
settleStart = endTime - settleSeconds;
[flagPassSettled, ~, maxSettled] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, ...
	settleStart, inf, settledLateralError, FigNum=-1);
[flagPassTight, timeTightFail] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, ...
	-inf, inf, tightLateralError, FigNum=-1);
fcn_INTERNAL_drawWindow(lateralAxes, 0, endTime, maxLateralError, sprintf('within %g m', maxLateralError));
fcn_INTERNAL_drawWindow(lateralAxes, settleStart, endTime, settledLateralError, ...
	sprintf('settled: within %g m', settledLateralError));
plot(lateralAxes, [0 endTime NaN 0 endTime], tightLateralError*[1 1 NaN -1 -1], 'r--', 'LineWidth', 1, ...
	'DisplayName', sprintf('strict: within %g m', tightLateralError));
plot(lateralAxes, errorTime, lateralErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'lateral error');
if ~flagPassTight
	[~, failIndex] = min(abs(errorTime - timeTightFail));
	plot(lateralAxes, timeTightFail, lateralErrors(failIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 2, ...
		'DisplayName', 'first failure (strict)');
end
legend(lateralAxes, 'Location', 'northwest', 'FontSize', 7);   % clear of the error, which starts at zero
storyLines{end+1} = sprintf(['1. Where: fcn_VD_errorAssessment(path, [t X Y], start, end, limit). Largest error %.2f m: ' ...
	'limit %g m %s; strict limit %g m %s%s. Last %g s: %.3f m (limit %g): %s.'], maxLateral, maxLateralError, ...
	fcn_INTERNAL_passText(flagPassLateral), tightLateralError, fcn_INTERNAL_passText(flagPassTight), ...
	fcn_INTERNAL_failTimeText(timeTightFail), settleSeconds, maxSettled, settledLateralError, ...
	fcn_INTERNAL_passText(flagPassSettled));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. When it got there: arrival-time error against a reference TRAJECTORY
[flagPassArrival, ~, maxArrival, arrivalTime, arrivalErrors] = fcn_VD_errorAssessment(referenceTrajectory, ...
	measuredTrajectory, -inf, inf, maxArrivalTimeError, FlagReferenceIsTrajectory=true, ...
	Signal='arrivalTimeError', FigNum=-1);
fcn_INTERNAL_drawWindow(arrivalAxes, 0, endTime, maxArrivalTimeError, sprintf('within %g s', maxArrivalTimeError));
plot(arrivalAxes, arrivalTime, arrivalErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'measured - expected time');
legend(arrivalAxes, 'Location', 'southwest', 'FontSize', 7);
storyLines{end+1} = sprintf(['2. When: the same call with a trajectory [t X Y] and Signal=''arrivalTimeError''. ' ...
	'Largest %.3f s (limit %g s): %s. At constant speed on the path, it arrives on time; a driver who ' ...
	'slowed down would fail here and still pass test 1.'], maxArrival, maxArrivalTimeError, ...
	fcn_INTERNAL_passText(flagPassArrival));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. How hard it steered: angle and rate, the INPUT to the vehicle
[flagPassAngle, ~, maxAngle, angleTime, angleValues] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, ...
	maxSteeringAngle, Signal='steeringAngle', FigNum=-1);
[flagPassRate, ~, maxRate, rateTime, rateValues] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, ...
	maxSteeringRate, Signal='steeringRate', FigNum=-1);
fcn_INTERNAL_drawWindow(angleAxes, 0, endTime, maxSteeringAngle*180/pi, sprintf('within %g deg', maxSteeringAngle*180/pi));
plot(angleAxes, angleTime, angleValues*180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'steering angle');
fcn_INTERNAL_drawWindow(rateAxes, 0, endTime, maxSteeringRate*180/pi, sprintf('within %g deg/s', maxSteeringRate*180/pi));
plot(rateAxes, rateTime, rateValues*180/pi, 'b-', 'LineWidth', 1.5, 'DisplayName', 'steering rate');
% Zoom on the signals: the limits are far outside them
ylim(angleAxes, 1.5*max(abs(angleValues*180/pi))*[-1 1]);
ylim(rateAxes, 1.5*max(abs(rateValues*180/pi))*[-1 1]);
legend(angleAxes, 'Location', 'southwest', 'FontSize', 7);
legend(rateAxes, 'Location', 'southwest', 'FontSize', 7);
storyLines{end+1} = sprintf(['3. How hard: fcn_VD_inputAssessment([t steering], start, end, limit, Signal=...). ' ...
	'Angle up to %.1f deg (limit %g): %s. Rate up to %.1f deg/s (limit %g): %s.'], maxAngle*180/pi, ...
	maxSteeringAngle*180/pi, fcn_INTERNAL_passText(flagPassAngle), maxRate*180/pi, maxSteeringRate*180/pi, ...
	fcn_INTERNAL_passText(flagPassRate));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. All six in one call, and how close each came to its limit
% The tests are a structure array, one element each, so the rules for
% passing are in plain view (fcn_VD_driverAssessment's header)
assessmentTests = struct( ...
	'AssessmentStartTime', {-inf, -inf, settleStart, -inf, -inf, -inf}, ...
	'AssessmentEndTime',   {inf, inf, inf, inf, inf, inf}, ...
	'AssessmentThreshold', {maxLateralError, tightLateralError, settledLateralError, maxArrivalTimeError, ...
	                        maxSteeringAngle, maxSteeringRate}, ...
	'AssessmentSignal',    {'lateralError', 'lateralError', 'lateralError', 'arrivalTimeError', ...
	                        'steeringAngle', 'steeringRate'});
testResults = fcn_VD_driverAssessment(referenceTrajectory, measuredTrajectory, assessmentTests, ...
	FlagReferenceIsTrajectory=true, SteeringHistory=steeringHistory, FigNum=-1);
flagPassAll = all([testResults.FlagPass]);
fractionOfLimit = [testResults.MaxAbsValue]./[assessmentTests.AssessmentThreshold];
testLabels = {sprintf('lateral, %g m', maxLateralError), sprintf('lateral, strict %g m', tightLateralError), ...
	sprintf('lateral, last %g s', settleSeconds), 'arrival time', 'steering angle', 'steering rate'};

moneyAxes = nexttile(tilesAssessment, [2 2]);
hold(moneyAxes, 'on'); grid(moneyAxes, 'on');
barHandle = barh(moneyAxes, fractionOfLimit, 'FaceColor', 'flat');
passColor = [0.30 0.70 0.30]; failColor = [0.85 0.20 0.20];
for ith_test = 1:numel(testResults)
	if testResults(ith_test).FlagPass
		barHandle.CData(ith_test,:) = passColor;
	else
		barHandle.CData(ith_test,:) = failColor;
	end
end
xline(moneyAxes, 1, 'k-', 'LineWidth', 2);
set(moneyAxes, 'YTick', 1:numel(testLabels), 'YTickLabel', testLabels, 'YDir', 'reverse');
xlim(moneyAxes, [0 max(1.2, 1.1*max(fractionOfLimit))]);
xlabel(moneyAxes, 'Largest |value| / limit   (past 1 = FAIL)');
title(moneyAxes, sprintf('fcn_VD_driverAssessment: %d tests, %d passed: %s', numel(testResults), ...
	sum([testResults.FlagPass]), fcn_INTERNAL_passText(flagPassAll)), 'Interpreter', 'none');
[closestFraction, closestTest] = max(fractionOfLimit);
storyLines{end+1} = sprintf(['4. All at once: results = fcn_VD_driverAssessment(trajectory, [t X Y], tests, SteeringHistory=...). ' ...
	'Worst: %s, at %.0f%% of its limit. Overall: %s (every test must pass). Below: each test''s share of its limit.'], ...
	testLabels{closestTest}, 100*closestFraction, fcn_INTERNAL_passText(flagPassAll));
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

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

%% fcn_INTERNAL_drawWindow
function fcn_INTERNAL_drawWindow(axesHandle, startTime, endTime, threshold, labelText)
% Shades the allowed band, from -threshold to +threshold, over the window
fill(axesHandle, [startTime endTime endTime startTime], threshold*[-1 -1 1 1], [0.85 0.95 0.85], ...
	'EdgeColor', [0.4 0.7 0.4], 'FaceAlpha', 0.6, 'DisplayName', labelText);
end % Ends fcn_INTERNAL_drawWindow

%% fcn_INTERNAL_failTimeText
function textOut = fcn_INTERNAL_failTimeText(timeOfFirstFail)
% ' (first at 4.2 s)' after a failure, nothing after a pass
if isnan(timeOfFirstFail)
	textOut = '';
else
	textOut = sprintf(' (first at %.1f s)', timeOfFirstFail);
end
end % Ends fcn_INTERNAL_failTimeText

%% fcn_INTERNAL_passText
function textOut = fcn_INTERNAL_passText(flagPass)
% 'PASS' or 'FAIL'
if flagPass
	textOut = 'PASS';
else
	textOut = 'FAIL';
end
end % Ends fcn_INTERNAL_passText
