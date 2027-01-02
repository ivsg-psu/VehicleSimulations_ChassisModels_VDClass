%% script_demo_VD_trackOneSetting
% Demo: Workflow 3a, one controller setting, simulated and scored. A car
% with a look-ahead steering controller drives a sharp lane change (45 m
% long at 25 m/s) on dt7dof (brush tires, mu 0.75, no ABS); a drive
% torque holds the speed. The run is animated (the car, its look-ahead
% point, the error the controller sees), and reduced to two numbers: its
% peak lateral error and its peak steering rate. Those two numbers are one
% dot on the trade-off plane, which Workflow 3b
% (script_demo_VD_tuneLookAhead) fills with many settings.
%
% Told in assertion-evidence style (D078): each panel's narration states
% what the figure shows. Case and look: D073, D075, D077; this demo's
% steps: W054, Sean 2026-12-06/07.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_trackOneSetting
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_trackOneSetting
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. The drive is one
% panel with a step per frame; the blue marks on the progress bar jump to
% the peak error and the peak steering rate. It ends when the reader
% presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, times in s, steering rates in rad/s
% with deg/s beside them.
%
% This script was written on 2026_12_07 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_07 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * First write (W054), from the scratch prototype claudeRun_W054_story
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * The planned drive torque now comes from the library,
%   %   fcn_VD_controllerDriverSpeedPlannedTorque (W058); same numbers
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * States read by name (vehicle.X, vehicle.U), not by column number
%   %   (W006)
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * The window stays where the user put it when the demo is run again
%   %   (fcn_VD_demoFigure, W106, D137)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the run is computed
%   % first, then played as panels by fcn_VD_demoPanels (goal, setup, the
%   % controller, the drive as one animated panel with marks at the peak
%   % error and peak rate, graded versus seen, the two numbers, the dot,
%   % summary). Each step redraws the scene from scratch, so the reader
%   % can step back and forward; the navigator owns the figure, so
%   % fcn_VD_demoFigure is no longer called. The road legend sits above
%   % the road, clear of the lanes (W093); the result is told in the
%   % panels, not printed.
% - The car is the library's stick figure, fcn_VD_plotVehicleStickFigure
%   % (double track, as the dt7dof it drives), in place of the demo's own
%   % body box and the older fcn_VD_plotStickFigure2DOFBicycleModel (W093)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_trackOneSetting
%   % * Shows the CG's lateral offset (README C2: + to the LEFT), the
%   %   negative of fcn_VD_pathTrackingError's error r - y, so its plots
%   %   and numbers are unchanged (W130)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, the axes' units in square brackets, and
%   % the summary names the panels that show its points

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)


%% Settings for this demo (EDIT HERE)
speed = 25;                          % m/s
laneChangeLength = 45;               % m: one period of the steering sine
lookAheadTime = 0.75;                % s: look-ahead distance = speed x time
proportionalGain = 10^(-1.25);       % rad of steering per m of look-ahead error (a point of Workflow 3b's grid)
maxErrorLimit = 1;                   % m: lane departure
maxRateLimit = 30;                   % deg/s: steering actuator
deltaT = 0.01;                       % s
endTime = 8;                         % s: the lane change and about 100 m after it
steeringDrawGain = 5;                % the front wheel is drawn turned 5x, so a 1 degree steer can be seen
secondsPerStep = 4;                  % how long each still panel shows while playing
secondsPerFrame = 0.1;               % how long each frame of the drive shows
samplesPerFrame = 10;                % one frame of the drive every 10 samples (0.1 s of the run)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt7dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Steering controller example 3, one controller setting, simulated and scored', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
fprintf(1, 'Simulating the lane change on dt7dof, twice (to plan the drive torque that holds the speed; about 5 s)...\n');
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=laneChangeLength, FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 120*[1 0]];   % straight road after it
laneWidth = pathInfo.LaneWidth;
sinePeriod = laneChangeLength/speed;
lookAheadDistance = speed*lookAheadTime;
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', lookAheadDistance, 'ProportionalGain', proportionalGain, 'MaxSteeringAngle', 30*pi/180));
[states, timeHistory, steering, runResults] = fcn_INTERNAL_holdSpeed(speed, deltaT, endTime, controller, vehicleParameters);
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);   % the states by name: vehicle.X, vehicle.U, ...
xy = [vehicle.X vehicle.Y];
heading = vehicle.Phi;
lookAheadOffsets = runResults.LateralOffset;
% The CG's lateral offset (README C2: + when LEFT of the path), the same
% sense as the controller's look-ahead offset beside it: the negative of
% the tracking error r - y
[cgTrackingErrors, stations] = fcn_VD_pathTrackingError(xy, referencePath, FigNum=-1);
cgOffsets = -cgTrackingErrors;
numPoints = min([numel(timeHistory), numel(steering), numel(cgOffsets), numel(lookAheadOffsets)]);
timeHistory = timeHistory(1:numPoints); steering = steering(1:numPoints); cgOffsets = cgOffsets(1:numPoints);
stations = stations(1:numPoints); lookAheadOffsets = lookAheadOffsets(1:numPoints);
xy = xy(1:numPoints,:); heading = heading(1:numPoints);
steeringRates = [0; abs(diff(steering)./diff(timeHistory))]*180/pi;   % deg/s
[peakError, peakErrorIndex] = max(abs(cgOffsets));
[peakRate, peakRateIndex] = max(steeringRates);
speedRange = [min(vehicle.U) max(vehicle.U)];
[~, frozenIndex] = max(abs(lookAheadOffsets));   % the controller, shown where its error is largest

% The drive's frames: every samplesPerFrame samples, up to station 200 m;
% marks at the frames nearest the peak error and the peak steering rate
stationLimits = [0 200];
lastShownIndex = find(stations <= stationLimits(2), 1, 'last');
frameIndices = 1:samplesPerFrame:lastShownIndex;
[~, peakErrorFrame] = min(abs(frameIndices - peakErrorIndex));
[~, peakRateFrame] = min(abs(frameIndices - peakRateIndex));
driveMarks = unique([peakErrorFrame peakRateFrame]);

% What the drawing function needs, in one structure
sceneData.ReferencePath = referencePath;
sceneData.LaneWidth = laneWidth;
sceneData.XY = xy;
sceneData.Heading = heading;
sceneData.Steering = steering;
sceneData.TimeHistory = timeHistory;
sceneData.Stations = stations;
sceneData.CGOffsets = cgOffsets;
sceneData.LookAheadOffsets = lookAheadOffsets;
sceneData.SteeringRates = steeringRates;
sceneData.LookAheadDistance = lookAheadDistance;
sceneData.VehicleParameters = vehicleParameters;   % the car's sizes, for its stick figure
sceneData.SteeringDrawGain = steeringDrawGain;
sceneData.FrozenIndex = frozenIndex;
sceneData.FrameIndices = frameIndices;
sceneData.PeakError = peakError;
sceneData.PeakErrorIndex = peakErrorIndex;
sceneData.PeakRate = peakRate;
sceneData.PeakRateIndex = peakRateIndex;
sceneData.MaxErrorLimit = maxErrorLimit;
sceneData.MaxRateLimit = maxRateLimit;
sceneData.StationLimits = stationLimits;
% Look and feel (the same as Workflow 3b, D077)
sceneData.ErrorColor = [0.9 0.15 0.15];
sceneData.RateColor = [0.15 0.35 0.95];
sceneData.LookAheadColor = [0.95 0.55 0.0];
sceneData.ZoneAlpha = 0.25;          % 75 percent see-through

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
setupLine = sprintf(['Panel 2 (setup): lane change at %g m/s, %.1f second period, dt7dof with no ABS, mu 0.75 (dry road). ', ...
	'Look-ahead %.2f s (%.1f m), gain %.3f rad/m; a drive torque holds the speed (%.1f m/s to %.1f m/s).'], speed, sinePeriod, ...
	lookAheadTime, lookAheadDistance, proportionalGain, speedRange(1), speedRange(2));
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): simulate one controller setting: a car with a look-ahead steering controller drives a ' ...
	'sharp lane change at highway speed, and the run is reduced to two numbers.']}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({setupLine}, 1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: the controller looks %.1f m ahead (orange dot) and steers in proportion to how far that ' ...
	'point is off the path (orange bar). Shown where that error is largest; the plots below stop at the same moment.'], ...
	lookAheadDistance)}, 1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({['Panel 4: as the car drives, the simulation records its error and its steering at every step ' ...
	'(the camera follows the car; the blue marks on the progress bar jump to the peak error and the peak steering rate).']}, ...
	numel(frameIndices), secondsPerFrame, drawStage(3), driveMarks); ...
	fcn_INTERNAL_makePanel({['Panel 5: the controller acts on the look-ahead error (orange), but the car is graded on its error at ' ...
	'the CG (black): the controller sees the curve coming before the car gets there.']}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: the run is reduced to two numbers (stars): its peak lateral error (%.2f m, inside the ' ...
	'%g m band) and its peak steering rate (%.3f rad/s, %.1f deg/s, below the %.2f rad/s, %g deg/s, limit).'], peakError, maxErrorLimit, ...
	peakRate*pi/180, peakRate, maxRateLimit*pi/180, maxRateLimit)}, 1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({['Panel 7: the max magnitudes of lateral error and steering rate mark a point in the trade-off plane for ' ...
	'this controller and setting; the next demo (steering controller example 4) fills the plane across different controller settings.']}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 8 (summary): a whole simulation becomes one dot: peak lateral error %.2f m, peak steering ' ...
	'rate %.3f rad/s (%.1f deg/s) (panel 6); it is in the white corner, so it passes both limits (panel 7).'], peakError, peakRate*pi/180, peakRate); ...
	'Notice: grading happens at the CG, not on the controller''s own error, so a controller cannot grade itself (panel 5).'}, ...
	1, secondsPerStep, drawStage(6))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_trackOneSetting', StartPanel=startPanel);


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
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps (optional)
% are the steps worth jumping to, shown as blue ticks on the progress bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
if nargin < 5
	markSteps = [];
end
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_holdSpeed
function [states, timeHistory, steering, runResults] = fcn_INTERNAL_holdSpeed(speed, deltaT, endTime, controller, vehicleParameters)
% The speed is held by a planned drive torque: a first run coasts and
% shows how the car slows; the torque that cancels that slowing
% (fcn_VD_controllerDriverSpeedPlannedTorque, a driver speed controller)
% drives the second run. The same in script_demo_VD_tuneLookAhead, so both
% demos give the same numbers.
timeGrid = (0:deltaT:endTime)';
torqueSchedule = zeros(size(timeGrid));
for ith_pass = 1:2
	[states, timeHistory, inputsUsed, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], ...
		[timeGrid zeros(size(timeGrid)) torqueSchedule], vehicleParameters, 'SteeringController', controller, 'FigNum', -1);
	if ith_pass == 1 && runResults.EndReason == "end of time"
		coastingRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
		plannedTorque = fcn_VD_controllerDriverSpeedPlannedTorque(timeHistory, coastingRun.U, runResults.Vehicle, ...
			OutputTimes=timeGrid, FigNum=-1);
		torqueSchedule = plannedTorque(:,2);
	elseif ith_pass == 1
		break;   % it spun out while coasting: keep that run
	end
end
steering = inputsUsed(:,1);
end % Ends fcn_INTERNAL_holdSpeed

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage into four tiles that take the place of
% demoAxes: the road on top; the lateral error, the steering rate and the
% trade-off plane below. Stages: 1 the case (the car at the start); 2 the
% controller, frozen where its look-ahead error is largest; 3 the drive,
% one frame per step, the camera on the car; 4 the whole run, graded
% versus seen; 5 the two peaks; 6 the dot on the trade-off plane.
stepLines = {};
[roadAxes, errorAxes, rateAxes, planeAxes] = fcn_INTERNAL_makeTiles(demoAxes);
laneWidth = sceneData.LaneWidth;
lookAheadColor = sceneData.LookAheadColor;

% Which sample the car is drawn at, how far the plots below are filled,
% and the road window
switch stage
	case 1
		carIndex = 1;
		lastIndex = 1;
		roadRange = [-5 195];
	case 2
		carIndex = sceneData.FrozenIndex;
		lastIndex = carIndex;
		roadRange = sceneData.XY(carIndex,1) + [-15 35];
	case 3
		carIndex = sceneData.FrameIndices(stepIndex);
		lastIndex = carIndex;
		roadRange = sceneData.XY(carIndex,1) + [-15 35];
		stepLines = {sprintf('t = %.1f s, station %.0f m: offset at the CG %+.2f m (+ = left), steering rate %.3f rad/s (%.1f deg/s)', ...
			sceneData.TimeHistory(carIndex), sceneData.Stations(carIndex), sceneData.CGOffsets(carIndex), ...
			sceneData.SteeringRates(carIndex)*pi/180, sceneData.SteeringRates(carIndex))};
	otherwise
		carIndex = [];
		lastIndex = numel(sceneData.Stations);
		roadRange = [-5 195];
end

% The road: its edges, the painted strips between the lanes (US: 10 ft
% painted, 30 ft gap), the reference path, the trail, the car
plot(roadAxes, [-50 400 NaN -50 400], [-0.5 -0.5 NaN 1.5 1.5]*laneWidth, '-', 'Color', [0.6 0.6 0.6], ...
	'LineWidth', 1, 'HandleVisibility', 'off');
dashStarts = -50:(40*0.3048):400;
dashX = reshape([dashStarts; dashStarts + 10*0.3048; nan(size(dashStarts))], 1, []);
plot(roadAxes, dashX, 0.5*laneWidth*ones(size(dashX)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2, 'HandleVisibility', 'off');
plot(roadAxes, sceneData.ReferencePath(:,1), sceneData.ReferencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 5, ...
	'DisplayName', 'reference path');
if lastIndex > 1
	plot(roadAxes, sceneData.XY(1:lastIndex,1), sceneData.XY(1:lastIndex,2), 'k-', 'LineWidth', 2, ...
		'DisplayName', 'path the CG drove');
end
if ~isempty(carIndex)
	fcn_INTERNAL_drawCar(roadAxes, sceneData, carIndex, stage >= 2);
end
if stage >= 5
	plot(roadAxes, sceneData.XY(sceneData.PeakErrorIndex,1), sceneData.XY(sceneData.PeakErrorIndex,2), 'p', ...
		'Color', sceneData.ErrorColor, 'MarkerFaceColor', sceneData.ErrorColor, 'MarkerSize', 13, ...
		'DisplayName', 'where the peak error happened');
end
fcn_INTERNAL_roadWindow(roadAxes, roadRange, laneWidth);
xlabel(roadAxes, 'X [m]');
if stage ~= 3
	% (no legend in the drive's frames: it is slow to build; the still
	% panels around it give it)
	legend(roadAxes, 'Location', 'north', 'NumColumns', 3, 'FontSize', 7, 'AutoUpdate', 'off');
end

% Lateral error along the path, with the error zones
stationLimits = sceneData.StationLimits;
set(errorAxes, 'XLim', stationLimits, 'YLim', [-1.5 1.5], 'Layer', 'top');
for zoneSign = [1 -1]
	patch(errorAxes, stationLimits([1 2 2 1]), zoneSign*sceneData.MaxErrorLimit*[1 1 2 2], sceneData.ErrorColor, ...
		'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
plot(errorAxes, sceneData.Stations(1:lastIndex), sceneData.LookAheadOffsets(1:lastIndex), '-', 'Color', lookAheadColor, ...
	'LineWidth', 1.5, 'DisplayName', 'look-ahead (controller)');
plot(errorAxes, sceneData.Stations(1:lastIndex), sceneData.CGOffsets(1:lastIndex), 'k-', 'LineWidth', 2, ...
	'DisplayName', 'CG (graded)');
if stage >= 5
	plot(errorAxes, sceneData.Stations(sceneData.PeakErrorIndex), sceneData.CGOffsets(sceneData.PeakErrorIndex), 'p', ...
		'Color', sceneData.ErrorColor, 'MarkerFaceColor', sceneData.ErrorColor, 'MarkerSize', 11, 'HandleVisibility', 'off');
end
xlabel(errorAxes, 'Station [m]'); ylabel(errorAxes, 'Lateral offset [m]');
title(errorAxes, 'Lateral offset (+ = left)', 'FontSize', 8);
if stage ~= 3
	% (lower right lies in the red zone, where no run of this demo goes)
	legend(errorAxes, 'Location', 'southeast', 'FontSize', 6, 'AutoUpdate', 'off');
end

% Steering rate along the path, with the rate zone. The rates are kept in
% deg/s (the limit is set in deg/s, a test robot's unit); they are drawn in
% rad/s, with deg/s on the right (card #44, D187)
toRadians = pi/180;
rateAxisTop = 40*toRadians;
set(rateAxes, 'XLim', stationLimits, 'YLim', [0 rateAxisTop], 'Layer', 'top');
patch(rateAxes, stationLimits([1 2 2 1]), [sceneData.MaxRateLimit*toRadians*[1 1] rateAxisTop*[1 1]], ...
	sceneData.RateColor, 'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none');
plot(rateAxes, sceneData.Stations(1:lastIndex), sceneData.SteeringRates(1:lastIndex)*toRadians, '-', 'Color', [0 0.45 0.75], 'LineWidth', 2);
if stage >= 5
	plot(rateAxes, sceneData.Stations(sceneData.PeakRateIndex), sceneData.PeakRate*toRadians, 'p', 'Color', sceneData.RateColor, ...
		'MarkerFaceColor', sceneData.RateColor, 'MarkerSize', 11);
end
xlabel(rateAxes, 'Station [m]'); ylabel(rateAxes, '|Steering rate| [rad/s]');
title(rateAxes, 'Steering rate (road wheel)', 'FontSize', 8);

% The trade-off plane (Workflow 3b's look)
planeXLimits = [0.1 3]; planeYLimits = [1 100]*toRadians;
set(planeAxes, 'XScale', 'log', 'YScale', 'log', 'XLim', planeXLimits, 'YLim', planeYLimits, ...
	'Layer', 'top', 'XTick', [0.1 0.3 1 3], 'YTick', [0.02 0.05 0.1 0.2 0.5 1]);
set(planeAxes, 'XTickLabel', compose('%g', get(planeAxes, 'XTick')), 'YTickLabel', compose('%g', get(planeAxes, 'YTick')));
patch(planeAxes, [sceneData.MaxErrorLimit planeXLimits(2) planeXLimits(2) sceneData.MaxErrorLimit], planeYLimits([1 1 2 2]), ...
	sceneData.ErrorColor, 'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none');
patch(planeAxes, planeXLimits([1 2 2 1]), [sceneData.MaxRateLimit*toRadians*[1 1] planeYLimits(2)*[1 1]], ...
	sceneData.RateColor, 'FaceAlpha', sceneData.ZoneAlpha, 'EdgeColor', 'none');
if stage >= 6
	plot(planeAxes, [planeXLimits(1) sceneData.PeakError sceneData.PeakError], ...
		[sceneData.PeakRate*toRadians*[1 1] planeYLimits(1)], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.8);
	plot(planeAxes, sceneData.PeakError, sceneData.PeakRate*toRadians, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
end
xlabel(planeAxes, 'Peak |error| [m]'); ylabel(planeAxes, 'Peak |rate| [rad/s]');
title(planeAxes, 'Trade-off plane (right axis: [deg/s])', 'FontSize', 8);
% (short labels: the three tiles sit close together)
fcn_VD_plotAddDegreeAxis(rateAxes, Label='[deg/s]', FigNum=-1);
degreePlaneAxes = fcn_VD_plotAddDegreeAxis(planeAxes, Label=' ', FigNum=-1);   % its unit is in the title: the plane sits at the figure's edge
set(degreePlaneAxes, 'YTick', [1 3 10 30 100]);   % the ticks the plane had in deg/s
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawCar
function fcn_INTERNAL_drawCar(roadAxes, sceneData, index, flagShowLookAhead)
% The car as the library's stick figure (W093, the one drawing every demo
% uses: dt7dof, so four wheels, the front pair turned), and (if asked) the
% look-ahead point and its offset from the path, at one sample
xy = sceneData.XY;
heading = sceneData.Heading;
lookAheadColor = sceneData.LookAheadColor;
carColor = [0 0.45 0.75];
carStates = struct('X', xy(index,1), 'Y', xy(index,2), 'Phi', heading(index), 'SteeringAngles', [sceneData.Steering(index) 0]);
carDetails = struct('BodyType', "doubleTrack", 'AngleDrawGain', sceneData.SteeringDrawGain, 'Color', carColor, ...
	'AxesHandle', roadAxes, 'BodyHeading', heading(index));
stickHandles = fcn_VD_plotVehicleStickFigure(sceneData.VehicleParameters, carStates, PlotDetails=carDetails);
set(struct2array(rmfield(stickHandles, 'Axes')), 'HandleVisibility', 'off');
% One legend entry for the whole car
plot(roadAxes, NaN, NaN, '-', 'Color', carColor, 'LineWidth', 2.5, ...
	'DisplayName', sprintf('vehicle (front wheels drawn %gx turned)', sceneData.SteeringDrawGain));
if flagShowLookAhead
	% The look-ahead point (as fcn_VD_controllerDriverPath finds it) and
	% the nearest point of the path, every 0.1 m
	referencePath = sceneData.ReferencePath;
	aimPoint = xy(index,:) + sceneData.LookAheadDistance*[cos(heading(index)) sin(heading(index))];
	pathStationsHere = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
	densePath = interp1(pathStationsHere, referencePath, (0:0.1:pathStationsHere(end))');
	[~, nearestIndex] = min(sum((densePath - aimPoint).^2, 2));
	plot(roadAxes, [xy(index,1) aimPoint(1)], [xy(index,2) aimPoint(2)], '-', 'Color', lookAheadColor, 'LineWidth', 1, ...
		'HandleVisibility', 'off');
	plot(roadAxes, aimPoint(1), aimPoint(2), 'o', 'Color', lookAheadColor, 'MarkerFaceColor', lookAheadColor, 'MarkerSize', 6, ...
		'DisplayName', sprintf('look-ahead point, %.1f m ahead', sceneData.LookAheadDistance));
	plot(roadAxes, [densePath(nearestIndex,1) aimPoint(1)], [densePath(nearestIndex,2) aimPoint(2)], '-', ...
		'Color', lookAheadColor, 'LineWidth', 3, 'DisplayName', 'look-ahead error (what the controller sees)');
end
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_roadWindow
function fcn_INTERNAL_roadWindow(roadAxes, xRange, laneWidth)
% Shows xRange of road. A short window (the camera on the car) is at equal
% scale; a long one (the whole maneuver) stretches Y so the road fills the
% tile, and the Y label says so. Above the road there is room for the
% legend, so it never covers a lane.
set(roadAxes, 'XLim', xRange, 'YLim', [-0.8 2.9]*laneWidth);
if diff(xRange) <= 60
	set(roadAxes, 'DataAspectRatio', [1 1 1]);
	ylabel(roadAxes, 'Y [m]');
else
	set(roadAxes, 'DataAspectRatioMode', 'auto');
	ylabel(roadAxes, 'Y [m] (stretched)');
end
end % Ends fcn_INTERNAL_roadWindow

%% fcn_INTERNAL_makeTiles
function [roadAxes, errorAxes, rateAxes, planeAxes] = fcn_INTERNAL_makeTiles(demoAxes)
% Four tiles in the plot area, in place of the navigator's axes: the road
% across the top, three small plots below it. They also use the band the
% navigator keeps for a legend under its axes, since the tiles carry
% their own legends. The navigator deletes every axes tagged
% 'demoPanels_tile' before the next step, and shows its own axes again
% (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Visible', 'off');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
figurePixels = getpixelposition(demoFigure);
areaBottom = (170 + 2 + 42)/figurePixels(4);        % above the control strip, with room for tick labels
areaTop = plotBox(2) + plotBox(4);
areaHeight = areaTop - areaBottom;
roadHeight = 0.50*areaHeight;
smallHeight = 0.34*areaHeight;
leftEdge = 0.08;
areaWidth = 0.89;
roadAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', 8, ...
	'InnerPosition', [leftEdge areaTop-roadHeight areaWidth roadHeight]);
smallGap = 0.075;
smallWidth = (areaWidth - 2*smallGap)/3;
errorAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', 7, ...
	'InnerPosition', [leftEdge areaBottom smallWidth smallHeight]);
rateAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', 7, ...
	'InnerPosition', [leftEdge+smallWidth+smallGap areaBottom smallWidth smallHeight]);
planeAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'FontSize', 7, ...
	'InnerPosition', [leftEdge+2*(smallWidth+smallGap) areaBottom smallWidth smallHeight]);
for thisAxes = [roadAxes errorAxes rateAxes planeAxes]
	hold(thisAxes, 'on'); grid(thisAxes, 'on'); box(thisAxes, 'on');
end
end % Ends fcn_INTERNAL_makeTiles
