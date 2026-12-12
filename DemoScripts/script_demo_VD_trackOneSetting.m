% script_demo_VD_trackOneSetting.m
% Workflow 3a: one controller setting, simulated and scored. A car with a
% look-ahead steering controller drives a sharp lane change (45 m long at
% 25 m/s) on dt7dof (brush tires, mu 0.75, no ABS); a drive torque holds
% the speed. The run is animated (the car, its look-ahead point, the
% error the controller sees), and reduced to two numbers: its peak
% lateral error and its peak steering rate. Those two numbers are one dot
% on the trade-off plane, which Workflow 3b (script_demo_VD_tuneLookAhead)
% fills with many settings.
%
% Told in assertion-evidence style (D078): each step's title states what
% the figure shows. Case and look: D073, D075, D077; this demo's steps:
% W054, Sean 2026-12-06/07.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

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

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Settings (EDIT HERE)
speed = 25;                          % m/s
laneChangeLength = 45;               % m: one period of the steering sine
lookAheadTime = 0.75;                % s: look-ahead distance = speed x time
proportionalGain = 10^(-1.25);       % rad of steering per m of look-ahead error (a point of Workflow 3b's grid)
maxErrorLimit = 1;                   % m: lane departure
maxRateLimit = 30;                   % deg/s: steering actuator
deltaT = 0.01;                       % s
endTime = 8;                         % s: the lane change and about 100 m after it
steeringDrawGain = 5;                % the front wheel is drawn turned 5x, so a 1 degree steer can be seen
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 4;
end

%% The case and the run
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
[cgErrors, stations] = fcn_VD_pathTrackingError(xy, referencePath, FigNum=-1);
numPoints = min([numel(timeHistory), numel(steering), numel(cgErrors), numel(lookAheadOffsets)]);
timeHistory = timeHistory(1:numPoints); steering = steering(1:numPoints); cgErrors = cgErrors(1:numPoints);
stations = stations(1:numPoints); lookAheadOffsets = lookAheadOffsets(1:numPoints);
xy = xy(1:numPoints,:); heading = heading(1:numPoints);
steeringRates = [0; abs(diff(steering)./diff(timeHistory))]*180/pi;   % deg/s
[peakError, peakErrorIndex] = max(abs(cgErrors));
[peakRate, peakRateIndex] = max(steeringRates);
speedRange = [min(vehicle.U) max(vehicle.U)];

% The car's size, from the vehicle file: a (CG to front axle), b (CG to
% rear axle), the bumpers and the width
cgToRearAxle = vehicleParameters.DistancesCGFromRearAxle;
cgToFrontAxle = vehicleParameters.DistancesWheelbase - cgToRearAxle;
bodySize = struct('CGToFrontBumper', cgToFrontAxle + vehicleParameters.DistancesFrontOverhang, ...
	'CGToRearBumper', cgToRearAxle + vehicleParameters.DistancesRearOverhang, 'Width', vehicleParameters.DistancesWidth);
stickVehicle = struct('a', cgToFrontAxle, 'b', cgToRearAxle);

%% Look and feel (the same as Workflow 3b, D077)
errorColor = [0.9 0.15 0.15];
rateColor = [0.15 0.35 0.95];
lookAheadColor = [0.95 0.55 0.0];
zoneAlpha = 0.25;                    % 75 percent see-through
goalText = 'Simulating one controller setting: ';
setupText = sprintf(['Lane change at %g m/s, %.1f second period, dt7dof with no ABS, mu 0.75 (dry road). ', ...
	'Look-ahead %.2f s (%.1f m), gain %.3f rad/m; drive torque holds the speed.'], speed, sinePeriod, lookAheadTime, ...
	lookAheadDistance, proportionalGain);
stationLimits = [0 200];

%% The one figure: road view on top; error, rate and the plane below
figDemo = fcn_VD_demoFigure("Workflow 3a: one controller setting", WindowSize=[1400 900]);   % the titles are sized for this
tilesDemo = tiledlayout(figDemo, 5, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
roadAxes = nexttile(tilesDemo, 1, [3 3]);
errorAxes = nexttile(tilesDemo, 10, [2 1]);
rateAxes = nexttile(tilesDemo, 11, [2 1]);
planeAxes = nexttile(tilesDemo, 12, [2 1]);

% Road view: edges solid, the line between the lanes dashed (US: 10 ft
% painted, 30 ft gap), the reference path, the car and its look-ahead
hold(roadAxes, 'on'); box(roadAxes, 'on');
set(roadAxes, 'FontSize', 11);
plot(roadAxes, [-50 400 NaN -50 400], [-0.5 -0.5 NaN 1.5 1.5]*laneWidth, '-', 'Color', [0.6 0.6 0.6], ...
	'LineWidth', 1, 'HandleVisibility', 'off');
dashStarts = -50:(40*0.3048):400;
dashX = reshape([dashStarts; dashStarts + 10*0.3048; nan(size(dashStarts))], 1, []);
plot(roadAxes, dashX, 0.5*laneWidth*ones(size(dashX)), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2, 'HandleVisibility', 'off');
pathHandle = plot(roadAxes, referencePath(:,1), referencePath(:,2), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5, ...
	'DisplayName', 'reference path');
trailHandle = plot(roadAxes, NaN, NaN, 'k-', 'LineWidth', 2, 'DisplayName', 'path the CG drove');
bodyHandle = patch(roadAxes, NaN, NaN, [0.85 0.85 0.85], 'FaceAlpha', 0.5, 'EdgeColor', [0.45 0.45 0.45], ...
	'LineWidth', 1.5, 'HandleVisibility', 'off');
carHandle = plot(roadAxes, NaN, NaN, '-', 'Color', [0 0.45 0.75], 'LineWidth', 2.5, ...
	'DisplayName', sprintf('vehicle (front wheel drawn %gx turned)', steeringDrawGain));
aimLineHandle = plot(roadAxes, NaN, NaN, ':', 'Color', lookAheadColor, 'LineWidth', 1.5, 'HandleVisibility', 'off');
aimHandle = plot(roadAxes, NaN, NaN, 'o', 'Color', lookAheadColor, 'MarkerFaceColor', lookAheadColor, 'MarkerSize', 7, ...
	'DisplayName', sprintf('look-ahead point, %.1f m ahead', lookAheadDistance));
offsetHandle = plot(roadAxes, NaN, NaN, '-', 'Color', lookAheadColor, 'LineWidth', 3, ...
	'DisplayName', 'look-ahead error (what the controller sees)');
peakErrorRoadHandle = plot(roadAxes, NaN, NaN, 'p', 'Color', errorColor, 'MarkerFaceColor', errorColor, 'MarkerSize', 16, ...
	'DisplayName', 'where the peak error happened');
xlabel(roadAxes, 'X [m]');
roadLegendItems = [pathHandle trailHandle carHandle aimHandle offsetHandle peakErrorRoadHandle];
fcn_INTERNAL_roadWindow(roadAxes, [-5 195], laneWidth);

% Lateral error along the path, with the error zones
hold(errorAxes, 'on'); grid(errorAxes, 'on'); box(errorAxes, 'on');
set(errorAxes, 'XLim', stationLimits, 'YLim', [-1.5 1.5], 'FontSize', 10, 'Layer', 'top');
for zoneSign = [1 -1]
	patch(errorAxes, stationLimits([1 2 2 1]), zoneSign*maxErrorLimit*[1 1 2 2], errorColor, ...
		'FaceAlpha', zoneAlpha, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end
lookAheadErrorLine = plot(errorAxes, NaN, NaN, '-', 'Color', lookAheadColor, 'LineWidth', 1.5, 'DisplayName', 'look-ahead (controller)');
cgErrorLine = plot(errorAxes, NaN, NaN, 'k-', 'LineWidth', 2, 'DisplayName', 'CG (graded)');
peakErrorMarker = plot(errorAxes, NaN, NaN, 'p', 'Color', errorColor, 'MarkerFaceColor', errorColor, 'MarkerSize', 14);
xlabel(errorAxes, 'Station along the path [m]'); ylabel(errorAxes, 'Lateral error [m] (+ = left)');
title(errorAxes, 'Lateral error', 'FontSize', 11);
legend(errorAxes, [cgErrorLine lookAheadErrorLine], 'Location', 'southeast', 'FontSize', 9, 'AutoUpdate', 'off');

% Steering rate along the path, with the rate zone
hold(rateAxes, 'on'); grid(rateAxes, 'on'); box(rateAxes, 'on');
rateAxisTop = 40;
set(rateAxes, 'XLim', stationLimits, 'YLim', [0 rateAxisTop], 'FontSize', 10, 'Layer', 'top');
patch(rateAxes, stationLimits([1 2 2 1]), [maxRateLimit maxRateLimit rateAxisTop rateAxisTop], rateColor, ...
	'FaceAlpha', zoneAlpha, 'EdgeColor', 'none');
rateLine = plot(rateAxes, NaN, NaN, '-', 'Color', [0 0.45 0.75], 'LineWidth', 2);
peakRateMarker = plot(rateAxes, NaN, NaN, 'p', 'Color', rateColor, 'MarkerFaceColor', rateColor, 'MarkerSize', 14);
xlabel(rateAxes, 'Station along the path [m]'); ylabel(rateAxes, '|Steering rate| [deg/s]');
title(rateAxes, 'Steering rate (road wheel)', 'FontSize', 11);

% The trade-off plane (Workflow 3b's look)
hold(planeAxes, 'on'); grid(planeAxes, 'on'); box(planeAxes, 'on');
planeXLimits = [0.1 3]; planeYLimits = [1 100];
set(planeAxes, 'XScale', 'log', 'YScale', 'log', 'XLim', planeXLimits, 'YLim', planeYLimits, 'FontSize', 10, ...
	'Layer', 'top', 'XTick', [0.1 0.3 1 3], 'YTick', [1 3 10 30 100]);
set(planeAxes, 'XTickLabel', compose('%g', get(planeAxes, 'XTick')), 'YTickLabel', compose('%g', get(planeAxes, 'YTick')));
patch(planeAxes, [maxErrorLimit planeXLimits(2) planeXLimits(2) maxErrorLimit], planeYLimits([1 1 2 2]), errorColor, ...
	'FaceAlpha', zoneAlpha, 'EdgeColor', 'none');
patch(planeAxes, planeXLimits([1 2 2 1]), [maxRateLimit maxRateLimit planeYLimits(2) planeYLimits(2)], rateColor, ...
	'FaceAlpha', zoneAlpha, 'EdgeColor', 'none');
planeDot = plot(planeAxes, NaN, NaN, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
planeGuides = plot(planeAxes, NaN, NaN, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
xlabel(planeAxes, 'Peak |lateral error| [m]'); ylabel(planeAxes, 'Peak |steering rate| [deg/s]');
title(planeAxes, 'Trade-off plane', 'FontSize', 11);

drawState = @(index) fcn_INTERNAL_drawCar(index, xy, heading, steering, lookAheadDistance, referencePath, ...
	stickVehicle, bodySize, steeringDrawGain, carHandle, bodyHandle, aimHandle, aimLineHandle, offsetHandle);
% The trail and the two panels, filled up to one sample
drawPanels = @(lastIndex) set([cgErrorLine; lookAheadErrorLine; rateLine; trailHandle], {'XData', 'YData'}, ...
	{stations(1:lastIndex), cgErrors(1:lastIndex); stations(1:lastIndex), lookAheadOffsets(1:lastIndex); ...
	stations(1:lastIndex), steeringRates(1:lastIndex); xy(1:lastIndex,1), xy(1:lastIndex,2)});

%% Step 1: the case
drawState(1);
set([aimHandle aimLineHandle offsetHandle], 'Visible', 'off');
fcn_INTERNAL_showLegend(roadAxes, roadLegendItems);
fcn_INTERNAL_narrate(tilesDemo, [goalText 'a car with a look-ahead steering controller drives a sharp lane change ' ...
	'at highway speed'], setupText, demoPauseSeconds);

%% Step 2: the controller (frozen where the look-ahead error is largest)
[~, frozenIndex] = max(abs(lookAheadOffsets));
drawState(frozenIndex);
set([aimHandle aimLineHandle offsetHandle], 'Visible', 'on');
drawPanels(frozenIndex);   % the panels below stop at the same moment (Sean 00:32)
fcn_INTERNAL_showLegend(roadAxes, roadLegendItems);
fcn_INTERNAL_roadWindow(roadAxes, xy(frozenIndex,1) + [-15 35], laneWidth);
fcn_INTERNAL_narrate(tilesDemo, [goalText sprintf(['the controller looks %.1f m ahead and steers in proportion ' ...
	'to how far that point is off the path'], lookAheadDistance)], setupText, demoPauseSeconds);

%% Step 3: the drive (animated; the camera follows the car)
fcn_INTERNAL_narrate(tilesDemo, [goalText 'as the car drives, the simulation records its error and its steering ' ...
	'at every step'], setupText, 0);
lastShownIndex = find(stations <= stationLimits(2), 1, 'last');
for thisIndex = 1:10:lastShownIndex
	drawState(thisIndex);
	drawPanels(thisIndex);
	fcn_INTERNAL_roadWindow(roadAxes, xy(thisIndex,1) + [-15 35], laneWidth);
	drawnow;
	if demoPauseSeconds > 0
		pause(0.03);
	end
end
fcn_INTERNAL_narrate(tilesDemo, [goalText 'as the car drives, the simulation records its error and its steering ' ...
	'at every step'], setupText, demoPauseSeconds);

%% Step 4: what the controller acts on versus what the car is graded on
set([aimHandle aimLineHandle offsetHandle carHandle bodyHandle], 'Visible', 'off');
drawPanels(numPoints);
fcn_INTERNAL_showLegend(roadAxes, roadLegendItems);
fcn_INTERNAL_roadWindow(roadAxes, [-5 195], laneWidth);
fcn_INTERNAL_narrate(tilesDemo, [goalText 'the controller acts on the look-ahead error (orange), but the car is ' ...
	'graded on its error at the CG (black)'], setupText, demoPauseSeconds);

%% Step 5: the run as two numbers
set(peakErrorMarker, 'XData', stations(peakErrorIndex), 'YData', cgErrors(peakErrorIndex));
set(peakRateMarker, 'XData', stations(peakRateIndex), 'YData', peakRate);
set(peakErrorRoadHandle, 'XData', xy(peakErrorIndex,1), 'YData', xy(peakErrorIndex,2));
fcn_INTERNAL_showLegend(roadAxes, roadLegendItems);
fcn_INTERNAL_narrate(tilesDemo, [goalText sprintf(['the run is reduced to two numbers: its peak lateral error ' ...
	'(%.2f m) and its peak steering rate (%.1f deg/s)'], peakError, peakRate)], setupText, demoPauseSeconds);

%% Step 6: one dot on the trade-off plane (title: Sean 00:32)
set(planeDot, 'XData', peakError, 'YData', peakRate);
set(planeGuides, 'XData', [planeXLimits(1) peakError peakError], 'YData', [peakRate peakRate planeYLimits(1)]);
fcn_INTERNAL_narrate(tilesDemo, [goalText 'the max magnitudes of lateral error and steering rate mark a point ' ...
	'in the trade-off plane for this controller and setting; the next demo fills the plane across different ' ...
	'controller settings.'], setupText, 0);
fprintf(1, 'Peak lateral error %.3f m, peak steering rate %.2f deg/s; speed held at %.2f to %.2f m/s.\n', ...
	peakError, peakRate, speedRange(1), speedRange(2));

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

%% fcn_INTERNAL_drawCar
function fcn_INTERNAL_drawCar(index, xy, heading, steering, lookAheadDistance, referencePath, ...
	stickVehicle, bodySize, steeringDrawGain, carHandle, bodyHandle, aimHandle, aimLineHandle, offsetHandle)
% The body outline, the stick figure, the look-ahead point and its offset
% from the path, at one sample
[~, carPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(stickVehicle, [xy(index,:) heading(index)], ...
	[steeringDrawGain*steering(index); 0], false, -1);
set(carHandle, 'XData', carPoints(:,1), 'YData', carPoints(:,2));
% Body corners in the car's own frame (x forward, y left), turned and moved
bodyCorners = [bodySize.CGToFrontBumper bodySize.Width/2; -bodySize.CGToRearBumper bodySize.Width/2; ...
	-bodySize.CGToRearBumper -bodySize.Width/2; bodySize.CGToFrontBumper -bodySize.Width/2];
rotation = [cos(heading(index)) -sin(heading(index)); sin(heading(index)) cos(heading(index))];
bodyCorners = (rotation*bodyCorners')' + xy(index,:);
set(bodyHandle, 'XData', bodyCorners(:,1), 'YData', bodyCorners(:,2));
% The look-ahead point (as fcn_VD_controllerDriverPath finds it) and the
% nearest point of the path, every 0.1 m
aimPoint = xy(index,:) + lookAheadDistance*[cos(heading(index)) sin(heading(index))];
pathStationsHere = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
densePath = interp1(pathStationsHere, referencePath, (0:0.1:pathStationsHere(end))');
[~, nearestIndex] = min(sum((densePath - aimPoint).^2, 2));
set(aimHandle, 'XData', aimPoint(1), 'YData', aimPoint(2));
set(aimLineHandle, 'XData', [xy(index,1) aimPoint(1)], 'YData', [xy(index,2) aimPoint(2)]);
set(offsetHandle, 'XData', [densePath(nearestIndex,1) aimPoint(1)], 'YData', [densePath(nearestIndex,2) aimPoint(2)]);
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_roadWindow
function fcn_INTERNAL_roadWindow(roadAxes, xRange, laneWidth)
% Shows xRange of road. A short window (the camera on the car) is at equal
% scale; a long one (the whole maneuver) stretches Y so the road fills the
% panel, and the Y label says so.
set(roadAxes, 'XLim', xRange, 'YLim', [-1 2]*laneWidth);
if diff(xRange) <= 60
	set(roadAxes, 'DataAspectRatio', [1 1 1]);
	ylabel(roadAxes, 'Y [m]');
else
	set(roadAxes, 'DataAspectRatioMode', 'auto');
	ylabel(roadAxes, 'Y [m] (stretched)');
end
end % Ends fcn_INTERNAL_roadWindow

%% fcn_INTERNAL_showLegend
function fcn_INTERNAL_showLegend(roadAxes, legendItems)
% The road legend lists only what is showing
showing = arrayfun(@(item) strcmp(item.Visible, 'on') && any(~isnan(item.XData(:))), legendItems);
legend(roadAxes, legendItems(showing), 'Location', 'northeast', 'FontSize', 10, 'AutoUpdate', 'off');
end % Ends fcn_INTERNAL_showLegend

%% fcn_INTERNAL_narrate
function fcn_INTERNAL_narrate(tilesDemo, assertionText, subtitleText, pauseSeconds)
% The step's assertion as the figure's title (always two lines, so the
% plots never move), the setup below it; printed too; then a pause
titleLines = fcn_INTERNAL_wrap(assertionText, 122);   % about 10.6 pixels per character at 17 pt, 1400 pixels wide
if numel(titleLines) < 2
	titleLines{2} = ' ';
end
tilesDemo.Title.String = titleLines;
tilesDemo.Title.FontSize = 17;
tilesDemo.Title.FontWeight = 'bold';
tilesDemo.Subtitle.String = subtitleText;
tilesDemo.Subtitle.FontSize = 12;
fprintf(1, '%s\n', assertionText);
drawnow;
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_narrate

%% fcn_INTERNAL_wrap
function lines = fcn_INTERNAL_wrap(text, maxCharacters)
% Splits text into lines of at most maxCharacters, at spaces
words = strsplit(text, ' ');
lines = words(1);
for ith_word = 2:numel(words)
	candidate = [lines{end} ' ' words{ith_word}];
	if numel(candidate) <= maxCharacters
		lines{end} = candidate;
	else
		lines{end+1} = words{ith_word}; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_wrap
