%% script_demo_VD_assessment
% Demo: assessment, was a run good enough? One closed-loop run (the same
% as Workflow 2: a look-ahead driver on the lane change at 20 m/s) is
% judged by six tests, each a threshold on one signal inside a time window
% (one is strict on purpose, so it fails):
%
%   where the vehicle was    fcn_VD_errorAssessment, Signal='lateralError'
%   when it got there        fcn_VD_errorAssessment, Signal='arrivalTimeError'
%   how hard it steered      fcn_VD_inputAssessment, Signal='steeringAngle'
%                            and 'steeringRate'
%   all tests in one call    fcn_VD_driverAssessment
%
% It ends on the money plot: how close each test came to its limit.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_assessment
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 6; script_demo_VD_assessment
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, speeds in m/s, times in s, steering in rad and
% rad/s with deg and deg/s beside them.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % the run, where, when, how hard, all at once, summary); each test
%   % gets the whole plot area instead of a quarter of it; each panel
%   % redraws its scene from scratch, so the reader can step back and
%   % forward; demoStartPanel opens it at a chosen panel. The story strip
%   % and demoPauseSeconds are gone; the narration wraps (D158); legends
%   % sit under the plot or where there is no data (W093).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_assessment
%   % * The lateral error plotted is r - y (README C2: + when the vehicle
%   %   is RIGHT of the path; W130)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels that
%   % show its points

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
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
secondsPerStep = 4;                          % how long each panel shows while playing (long lines)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_driverAssessment','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: assessment, judging one run with six pass/fail tests', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The run to judge (closed loop, as in Workflow 2)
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

% 1. Where it was: lateral error, whole run, strict, and settled at the end
[flagPassLateral, ~, maxLateral, errorTime, lateralErrors] = fcn_VD_errorAssessment(referencePath, ...
	measuredTrajectory, -inf, inf, maxLateralError, FigNum=-1);
settleStart = endTime - settleSeconds;
[flagPassSettled, ~, maxSettled] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, ...
	settleStart, inf, settledLateralError, FigNum=-1);
[flagPassTight, timeTightFail] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, ...
	-inf, inf, tightLateralError, FigNum=-1);

% 2. When it got there: arrival-time error against a reference TRAJECTORY
[flagPassArrival, ~, maxArrival, arrivalTime, arrivalErrors] = fcn_VD_errorAssessment(referenceTrajectory, ...
	measuredTrajectory, -inf, inf, maxArrivalTimeError, FlagReferenceIsTrajectory=true, ...
	Signal='arrivalTimeError', FigNum=-1);

% 3. How hard it steered: angle and rate, the INPUT to the vehicle
[flagPassAngle, ~, maxAngle, angleTime, angleValues] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, ...
	maxSteeringAngle, Signal='steeringAngle', FigNum=-1);
[flagPassRate, ~, maxRate, rateTime, rateValues] = fcn_VD_inputAssessment(steeringHistory, -inf, inf, ...
	maxSteeringRate, Signal='steeringRate', FigNum=-1);

% 4. All six in one call, and how close each came to its limit. The tests
% are a structure array, one element each, so the rules for passing are in
% plain view (fcn_VD_driverAssessment's header)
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
[closestFraction, closestTest] = max(fractionOfLimit);

% What the drawing function needs, in one structure
sceneData.ReferencePath = referencePath;
sceneData.Vehicle = vehicle;
sceneData.EndTime = endTime;
sceneData.ErrorTime = errorTime;
sceneData.LateralErrors = lateralErrors;
sceneData.MaxLateralError = maxLateralError;
sceneData.TightLateralError = tightLateralError;
sceneData.SettledLateralError = settledLateralError;
sceneData.SettleStart = settleStart;
sceneData.FlagPassTight = flagPassTight;
sceneData.TimeTightFail = timeTightFail;
sceneData.ArrivalTime = arrivalTime;
sceneData.ArrivalErrors = arrivalErrors;
sceneData.MaxArrivalTimeError = maxArrivalTimeError;
sceneData.AngleTime = angleTime;
sceneData.AngleValues = angleValues;
sceneData.RateTime = rateTime;
sceneData.RateValues = rateValues;
sceneData.MaxSteeringAngle = maxSteeringAngle;
sceneData.MaxSteeringRate = maxSteeringRate;
sceneData.FractionOfLimit = fractionOfLimit;
sceneData.FlagPass = [testResults.FlagPass];
sceneData.TestLabels = testLabels;
sceneData.TitleText = sprintf('fcn_VD_driverAssessment: %d tests, %d passed: %s', numel(testResults), ...
	sum([testResults.FlagPass]), fcn_INTERNAL_passText(flagPassAll));

%% The panels: one per step of the story
% Each panel's drawing function draws its scene from scratch, so any panel
% can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): how is a run judged good enough? Each test is a limit on one signal, inside a time window. The run of steering controller example 2 is judged six ways, each with its own call, then all at once with one call.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): the run: %s drives st2dof on the %s path at %g m/s for %.1f s (steering controller example 2). ' ...
	'In the next panels, green is what each test allows.'], controllerType, pathInfo.Name, speed, endTime)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: Where: fcn_VD_errorAssessment(path, [t X Y], start, end, limit). Largest error %.2f m: ' ...
	'limit %g m %s; strict limit %g m %s%s. Last %g s: %.3f m (limit %g m): %s.'], maxLateral, maxLateralError, ...
	fcn_INTERNAL_passText(flagPassLateral), tightLateralError, fcn_INTERNAL_passText(flagPassTight), ...
	fcn_INTERNAL_failTimeText(timeTightFail), settleSeconds, maxSettled, settledLateralError, ...
	fcn_INTERNAL_passText(flagPassSettled))}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: When: the same call with a trajectory [t X Y] and Signal=''arrivalTimeError''. ' ...
	'Largest %.3f s (limit %g s): %s. At constant speed on the path, it arrives on time; a driver who ' ...
	'slowed down would fail here and still pass the first test of panel 3.'], maxArrival, maxArrivalTimeError, ...
	fcn_INTERNAL_passText(flagPassArrival))}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: How hard: fcn_VD_inputAssessment([t steering], start, end, limit, Signal=...). ' ...
	'Angle up to %.3f rad, %.1f deg (limit %.3g rad): %s. Rate up to %.3f rad/s, %.1f deg/s (limit %.3g rad/s): %s. ' ...
	'(Zoomed in: the limits are far outside.)'], ...
	maxAngle, maxAngle*180/pi, maxSteeringAngle, fcn_INTERNAL_passText(flagPassAngle), maxRate, maxRate*180/pi, ...
	maxSteeringRate, fcn_INTERNAL_passText(flagPassRate))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: All at once: results = fcn_VD_driverAssessment(trajectory, [t X Y], tests, SteeringHistory=...). ' ...
	'Each bar: a test''s largest value as a share of its limit. Worst: %s, at %.0f%% of its limit. Overall: %s (every test must pass).'], ...
	testLabels{closestTest}, 100*closestFraction, fcn_INTERNAL_passText(flagPassAll))}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7 (summary): the same run passes %d of %d tests and fails overall (%s, panel 6): a run does not pass or fail, ' ...
	'it passes or fails a test, and a test is a signal, a limit and a window.'], sum([testResults.FlagPass]), ...
	numel(testResults), fcn_INTERNAL_passText(flagPassAll)); ...
	'Notice: the bars show not only which tests failed, but how close each came (panel 6).'}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_assessment', StartPanel=startPanel);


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

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, ~)
% Draws one stage's scene (1 the goal: the path alone; 2 the run; 3 the
% lateral error tests; 4 the arrival-time test; 5 the steering tests, two
% tiles; 6 every test as a share of its limit, a tile with room for its
% labels). Most stages use the navigator's axes, whose legend it places
% under the plot.
stepLines = {};
endTime = sceneData.EndTime;
grid(demoAxes, 'on');
switch stage
	case {1, 2}
		referencePath = sceneData.ReferencePath;
		plot(demoAxes, referencePath(:,1), referencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 5, 'DisplayName', 'reference path');
		if stage == 2
			plot(demoAxes, sceneData.Vehicle.X, sceneData.Vehicle.Y, 'b-', 'LineWidth', 2, 'DisplayName', 'vehicle (CG), st2dof');
		end
		xlim(demoAxes, [min(referencePath(:,1)) max(referencePath(:,1))]);
		ylim(demoAxes, [min(referencePath(:,2)) - 1, max(referencePath(:,2)) + 1]);
		xlabel(demoAxes, 'X [m]'); ylabel(demoAxes, 'Y [m]  (stretched)');
		legend(demoAxes);
	case 3
		fcn_INTERNAL_drawWindow(demoAxes, 0, endTime, sceneData.MaxLateralError, sprintf('within %g m', sceneData.MaxLateralError));
		fcn_INTERNAL_drawWindow(demoAxes, sceneData.SettleStart, endTime, sceneData.SettledLateralError, ...
			sprintf('settled: within %g m', sceneData.SettledLateralError));
		plot(demoAxes, [0 endTime NaN 0 endTime], sceneData.TightLateralError*[1 1 NaN -1 -1], 'r-', 'LineWidth', 1, ...
			'DisplayName', sprintf('strict: within %g m', sceneData.TightLateralError));
		plot(demoAxes, sceneData.ErrorTime, sceneData.LateralErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'lateral error');
		if ~sceneData.FlagPassTight
			[~, failIndex] = min(abs(sceneData.ErrorTime - sceneData.TimeTightFail));
			plot(demoAxes, sceneData.TimeTightFail, sceneData.LateralErrors(failIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 2, ...
				'DisplayName', 'first failure (strict)');
		end
		xlim(demoAxes, [0 endTime]);
		ylim(demoAxes, 1.2*sceneData.MaxLateralError*[-1 1]);
		xlabel(demoAxes, 'Time [s]'); ylabel(demoAxes, 'Lateral error r - y [m] (+ = right)');
		legend(demoAxes);
	case 4
		fcn_INTERNAL_drawWindow(demoAxes, 0, endTime, sceneData.MaxArrivalTimeError, sprintf('within %g s', sceneData.MaxArrivalTimeError));
		plot(demoAxes, sceneData.ArrivalTime, sceneData.ArrivalErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'measured - expected time');
		xlim(demoAxes, [0 endTime]);
		ylim(demoAxes, 1.3*sceneData.MaxArrivalTimeError*[-1 1]);
		xlabel(demoAxes, 'Time [s]'); ylabel(demoAxes, 'Arrival-time error [s]');
		legend(demoAxes);
	case 5
		[angleAxes, rateAxes] = fcn_INTERNAL_makeTiles(demoAxes, [0 0 0 0]);
		% In radians, degrees on the right (card #44, D187)
		fcn_INTERNAL_drawWindow(angleAxes, 0, endTime, sceneData.MaxSteeringAngle, ...
			sprintf('within %.3g rad (%g deg)', sceneData.MaxSteeringAngle, sceneData.MaxSteeringAngle*180/pi));
		plot(angleAxes, sceneData.AngleTime, sceneData.AngleValues, 'b-', 'LineWidth', 1.5, 'DisplayName', 'steering angle');
		fcn_INTERNAL_drawWindow(rateAxes, 0, endTime, sceneData.MaxSteeringRate, ...
			sprintf('within %.3g rad/s (%g deg/s)', sceneData.MaxSteeringRate, sceneData.MaxSteeringRate*180/pi));
		plot(rateAxes, sceneData.RateTime, sceneData.RateValues, 'b-', 'LineWidth', 1.5, 'DisplayName', 'steering rate');
		% Zoom on the signals (the limits are far outside them), with room
		% below for the legend
		angleMax = max(abs(sceneData.AngleValues));
		rateMax = max(abs(sceneData.RateValues));
		ylim(angleAxes, angleMax*[-2.4 1.4]);
		ylim(rateAxes, rateMax*[-2.4 1.4]);
		xlim(angleAxes, [0 endTime]); xlim(rateAxes, [0 endTime]);
		xlabel(rateAxes, 'Time [s]');
		ylabel(angleAxes, 'Steering angle [rad]'); ylabel(rateAxes, 'Steering rate [rad/s]');
		fcn_VD_plotAddDegreeAxis(angleAxes, FigNum=-1);
		fcn_VD_plotAddDegreeAxis(rateAxes, FigNum=-1);
		legend(angleAxes, 'Location', 'south', 'FontSize', 8, 'NumColumns', 2);
		legend(rateAxes, 'Location', 'south', 'FontSize', 8, 'NumColumns', 2);
	case 6
		% A tile in the navigator's place, moved right to leave room for
		% the tests' names
		barAxes = fcn_INTERNAL_makeTiles(demoAxes, [0.12 0 -0.12 0]);
		barHandle = barh(barAxes, sceneData.FractionOfLimit, 'FaceColor', 'flat');
		passColor = [0.30 0.70 0.30]; failColor = [0.85 0.20 0.20];
		for ith_test = 1:numel(sceneData.FractionOfLimit)
			if sceneData.FlagPass(ith_test)
				barHandle.CData(ith_test,:) = passColor;
			else
				barHandle.CData(ith_test,:) = failColor;
			end
		end
		xline(barAxes, 1, 'k-', 'LineWidth', 2);
		set(barAxes, 'YTick', 1:numel(sceneData.TestLabels), 'YTickLabel', sceneData.TestLabels, 'YDir', 'reverse');
		xlim(barAxes, [0 max(1.2, 1.1*max(sceneData.FractionOfLimit))]);
		xlabel(barAxes, 'Largest |value| / limit   (past 1 = FAIL; green pass, red fail)');
		title(barAxes, sceneData.TitleText, 'Interpreter', 'none');
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function [firstAxes, secondAxes] = fcn_INTERNAL_makeTiles(demoAxes, boxChange)
% One or two tiles in the place of the navigator's axes, its plot box
% changed by boxChange ([left bottom width height], normalized): with one
% output, one tile; with two, two tiles one above the other. The
% navigator deletes every axes tagged 'demoPanels_tile' before the next
% step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition') + boxChange;
set(demoAxes, 'Visible', 'off');
if nargout < 2
	firstAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', plotBox);
	hold(firstAxes, 'on'); grid(firstAxes, 'on');
	return
end
gapHeight = 0.05;
tileHeight = (plotBox(4) - gapHeight)/2;
firstAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2)+tileHeight+gapHeight plotBox(3) tileHeight]);
secondAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) plotBox(3) tileHeight]);
hold(firstAxes, 'on'); grid(firstAxes, 'on');
hold(secondAxes, 'on'); grid(secondAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles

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
