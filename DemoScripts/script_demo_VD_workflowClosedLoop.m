%% script_demo_VD_workflowClosedLoop
% Demo: the closed-loop workflow, one step at a time (the README's "How a
% simulation works"):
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
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_workflowClosedLoop
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_workflowClosedLoop
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, speeds in m/s (with mph once), times in s,
% steering in deg and deg/s; the gain in rad of steering per m of offset.
%
% This script was written on 2026_12_05 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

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
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % maneuver, driver, chassis, assessment, summary); each panel redraws
%   % the scene from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. The story strip and
%   % demoPauseSeconds are gone; the driver's knobs and the assessment's
%   % table, printed before, are now in the panels' narration (nothing is
%   % printed); the narration wraps (D158); the driver panel marks the
%   % look-ahead point; legends sit where there is no data (W093).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No "Press the x button" closing line: the navigation is plain
%   % enough without it (Sean, D187, Q222 A, as MF26 for demo 2)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_workflowClosedLoop
%   % * The lateral error plotted is r - y (README C2: + when the vehicle
%   %   is RIGHT of the path; W130)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panel that
%   % shows its point

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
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
secondsPerStep = 3;                          % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st2dofClosedLoopControllerRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Steering controller example 2, a driver follows a path, closed loop', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% 1. Maneuver: where the vehicle must go
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath(pathName, FigNum=-1);
% Add straight road after the path, so the vehicle can settle, and so the
% driver's look-ahead point stays on the path to the end
lastDirection = referencePath(end,:) - referencePath(end-1,:);
lastDirection = lastDirection/norm(lastDirection);
referencePath = [referencePath; referencePath(end,:) + (1:ceil(5*speed))'*lastDirection];

% 2. Driver: a look-ahead steering controller. Each time step, the
% controller finds the point LookAheadDistance ahead of the vehicle,
% measures how far that point is from the path, and steers
% ProportionalGain times that offset back toward it.
controllerInfo = fcn_VD_controllerDriverPath(controllerType);

% 3. Chassis: the st2dof vehicle, closed loop. The vehicle starts on the
% path, at rest sideways: states [V r X Y Phi] = 0. Stop a little before
% the path's end so the look-ahead stays on it.
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
endTime = floor((pathLength - controllerParameters.LookAheadDistance - 2)/speed/deltaT)*deltaT;
[stateHistory, ~, timeHistory, steeringUsed] = fcn_VD_st2dofClosedLoopControllerRK4([0 0 0 0 0], deltaT, [0 endTime], ...
	controllerType, referencePath, controllerParameters, vehicleParameters, speed, FigNum=-1);
% The states by name (vehicle.X, vehicle.Y, ...) instead of by column
vehicle = fcn_VD_statesToStruct(stateHistory, 'st2dof', FigNum=-1);

% 4. Assessment: is it good enough? The lateral error is the sideways
% distance from the path at each point. The tests: the error stays within
% maxLateralError, and the steering stays within what a driver or
% actuator can do.
[lateralErrors, stations, errorSummary] = fcn_VD_pathTrackingError([vehicle.X vehicle.Y], referencePath, FigNum=-1);
assessmentTests = struct( ...
	'AssessmentStartTime', {-inf, -inf, -inf}, ...
	'AssessmentEndTime',   {inf, inf, inf}, ...
	'AssessmentThreshold', {maxLateralError, maxSteeringAngle, maxSteeringRate}, ...
	'AssessmentSignal',    {'lateralError', 'steeringAngle', 'steeringRate'});
testResults = fcn_VD_driverAssessment(referencePath, [timeHistory vehicle.X vehicle.Y], assessmentTests, ...
	SteeringHistory=[timeHistory steeringUsed], FigNum=-1);
flagPassAll = all([testResults.FlagPass]);
[~, worstIndex] = max(abs(lateralErrors));

% What the drawing function needs, in one structure
sceneData.ReferencePath = referencePath;
sceneData.Vehicle = vehicle;
sceneData.LookAheadDistance = controllerParameters.LookAheadDistance;
sceneData.Stations = stations;
sceneData.LateralErrors = lateralErrors;
sceneData.WorstIndex = worstIndex;
sceneData.MaxLateralError = maxLateralError;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): what changes when a driver watches the path and corrects the steering every step? Steering controller example 2: maneuver, driver, chassis, and back to the driver (the loop), then an assessment.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 2: Maneuver: %s, driven at %g m/s (%.0f mph). Gray: the path to follow (a path, not steering planned in advance).', ...
	pathInfo.Name, speed, speed/0.44704)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 3: Driver: %s, looks %g m ahead (the triangle, from the car''s start), steers %g rad per m of offset there.', ...
	controllerType, controllerParameters.LookAheadDistance, controllerParameters.ProportionalGain); ...
	sprintf('Its knobs (fcn_VD_controllerDriverPath(''%s'')): %s.', controllerInfo.Type, strjoin(controllerInfo.ParameterNames, ', '))}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 4: Chassis: st2dof follows the driver''s steering for %.1f s; its position goes back to the driver each step. Blue: where it went.', endTime)}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: Assessment (below): largest error %.2f m (limit %g m, circle); steering up to %.1f deg ' ...
	'and %.1f deg/s (limits %g deg, %g deg/s). Result: %s.'], errorSummary.MaxAbs, maxLateralError, ...
	testResults(2).MaxAbsValue*180/pi, testResults(3).MaxAbsValue*180/pi, maxSteeringAngle*180/pi, ...
	maxSteeringRate*180/pi, fcn_INTERNAL_passText(flagPassAll))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6 (summary): %s drives st2dof onto the new lane, %.2f m off at worst: %s (panel 5). The same st2dof missed the lane ' ...
	'open loop (steering controller example 1); the driver keeps correcting.'], controllerType, errorSummary.MaxAbs, fcn_INTERNAL_passText(flagPassAll)); ...
	'Next: change the knobs (Settings, EDIT HERE) and run again, or search them: script_demo_VD_trackOneSetting, then script_demo_VD_tuneLookAhead.'}, ...
	1, secondsPerStep, drawStage(5))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_workflowClosedLoop', StartPanel=startPanel);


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
% Draws the scene up to a stage (1 nothing yet; 2 the path; 3 the driver's
% look-ahead; 4 where st2dof went; 5 the lateral error and its band) into
% two tiles that take the place of demoAxes: the path on top, the error
% below.
stepLines = {};
referencePath = sceneData.ReferencePath;
vehicle = sceneData.Vehicle;
[pathAxes, errorAxes] = fcn_INTERNAL_makeTiles(demoAxes, 0.6);
xlabel(pathAxes, 'X [m]'); ylabel(pathAxes, 'Y [m]  (stretched)');
xlabel(errorAxes, 'Station along the path [m]'); ylabel(errorAxes, 'Lateral error [m]');
xlim(pathAxes, [min(referencePath(:,1)) max(referencePath(:,1))]);
ylim(pathAxes, [min(referencePath(:,2)) - 1, max(referencePath(:,2)) + 1]);
xlim(errorAxes, [min(sceneData.Stations) max(sceneData.Stations)]);
% Room under the allowed band for the legend, so it never covers the error
ylim(errorAxes, sceneData.MaxLateralError*[-2.6 1.3]);

if stage >= 2
	plot(pathAxes, referencePath(:,1), referencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 5, 'DisplayName', 'reference path');
end
if stage == 3
	% The driver at the start: the car, and the point it looks at
	lookAheadIndex = find(cumsum([0; sqrt(sum(diff(referencePath).^2, 2))]) >= sceneData.LookAheadDistance, 1, 'first');
	plot(pathAxes, vehicle.X(1), vehicle.Y(1), 'bo', 'MarkerFaceColor', 'b', 'DisplayName', 'the car (CG) at the start');
	plot(pathAxes, referencePath(lookAheadIndex,1), referencePath(lookAheadIndex,2), 'k^', 'MarkerFaceColor', 'y', ...
		'MarkerSize', 8, 'DisplayName', sprintf('the point %g m ahead', sceneData.LookAheadDistance));
end
if stage >= 4
	plot(pathAxes, vehicle.X, vehicle.Y, 'b-', 'LineWidth', 2, 'DisplayName', 'vehicle (CG), st2dof');
end
if stage >= 5
	worstIndex = sceneData.WorstIndex;
	stationRange = [min(sceneData.Stations) max(sceneData.Stations)];
	fill(errorAxes, stationRange([1 2 2 1]), sceneData.MaxLateralError*[-1 -1 1 1], [0.85 0.95 0.85], ...
		'EdgeColor', 'none', 'DisplayName', sprintf('allowed (within %g m)', sceneData.MaxLateralError));
	plot(errorAxes, sceneData.Stations, sceneData.LateralErrors, 'b-', 'LineWidth', 1.5, 'DisplayName', 'lateral error r - y (+ = right)');
	plot(errorAxes, sceneData.Stations(worstIndex), sceneData.LateralErrors(worstIndex), 'ro', 'MarkerSize', 8, ...
		'LineWidth', 2, 'DisplayName', 'largest error');
	plot(pathAxes, vehicle.X(worstIndex), vehicle.Y(worstIndex), 'ro', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'largest error');
	legend(errorAxes, 'Location', 'south', 'FontSize', 8, 'NumColumns', 3);
end
if stage >= 2
	% (upper left: the path is still on the first lane there)
	legend(pathAxes, 'Location', 'northwest', 'FontSize', 8, 'Interpreter', 'none');
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function [topAxes, bottomAxes] = fcn_INTERNAL_makeTiles(demoAxes, topShare)
% Two tiles in the place of the navigator's axes, one above the other; the
% top one takes topShare of the height. The navigator deletes every axes
% tagged 'demoPanels_tile' before the next step, and shows its own axes
% again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapHeight = 0.07;
topHeight = (plotBox(4) - gapHeight)*topShare;
bottomHeight = (plotBox(4) - gapHeight)*(1 - topShare);
topAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2)+bottomHeight+gapHeight plotBox(3) topHeight]);
bottomAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) plotBox(3) bottomHeight]);
hold(topAxes, 'on'); grid(topAxes, 'on');
hold(bottomAxes, 'on'); grid(bottomAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_passText
function textOut = fcn_INTERNAL_passText(flagPass)
% 'PASS' or 'FAIL'
if flagPass
	textOut = 'PASS';
else
	textOut = 'FAIL';
end
end % Ends fcn_INTERNAL_passText
