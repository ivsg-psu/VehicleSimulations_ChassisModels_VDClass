%% script_demo_VD_plotting
% Demo: every fcn_VD_plot* time-history function on ONE run. A driver (a
% look-ahead steering controller) takes dt7dof through a lane change at
% 20 m/s and brakes lightly halfway through, over a wet patch, so every
% signal moves. Then each plotting function draws into a tile, one group
% of them per panel:
%
%   where it went and how fast  fcn_VD_plotTrajectory, ...TimeLongitudinalVelocity,
%                               ...TimeLateralVelocity
%   how it turned               ...TimeYawRate, ...TimeYaw
%   what the driver did         ...TimeSteeringInputs, ...TimeWheelTorque
%   what the body felt          ...TimeLongitudinalAcceleration, ...TimeLateralAcceleration
%   the wheels                  ...TimeWheelSpeed, ...TimeWheelSlip
%   the tires                   ...TimeSlipAngle, ...TimeNormalForce,
%                               ...TimeLongitudinalTireForce, ...TimeLateralTireForce,
%                               ...TimeAligningMoment, ...TimeFriction
%
% The point to take away: the last input of every one of them is EITHER a
% figure number (as before: its own figure) OR an axes handle (a tile or a
% subplot of your own figure, W051), for example
%   fcn_VD_plotTimeYawRate(timeHistory, yawRate, yawRateAxes)
%
% dt7dof returns the states, inputs, accelerations and the friction under
% each wheel. The tire signals (slips, loads, forces) are found again
% after the run, step by step, by the same dt7dof tire functions.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_plotting
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_plotting
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: SI, as the plotting functions label them (m, m/s, N, N-m), angles
% in rad with deg on the right axis.
%
% This script was written on 2026_12_08 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * First write (W051, W033 menu item "Plotting"): one narrative figure
%   %   (L010), every plotting function drawing into a tile
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * States read by name (vehicle.r, vehicle.X), not by column number
%   %   (W006); the closing story line shows the named form
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the run and the tire
%   % signals are computed first, then played as panels by
%   % fcn_VD_demoPanels, one group of plotting functions per panel (each in
%   % a tile big enough to read), then a summary listing all 17; each panel
%   % redraws from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. Every legend now sits to
%   % the right of its tile, off the data (W093). The story strip and
%   % demoPauseSeconds are gone; the narration wraps (D158).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - No "Press the x button" closing line: the navigation is plain
%   % enough without it (Sean, D187, Q222 A, as MF26 for demo 2)

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - dt7dof's wheels in README C5's order FL RL RR FR (W018, D223): the
%   wheel speeds, the steered slots [1; 0; 0; 1] and the narration's
%   wheel lists follow the new order, as do the fcn_VD_plotTime* legends
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * The aligning moment gets the wheel slip too (W141)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_plotting
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number, a unit on every number, and the summary names the panels that
%   % show its points

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


%% Settings for this demo (EDIT HERE)
speed = 20;                          % m/s at the start
lookAheadTime = 0.75;                % s: look-ahead distance = speed x time
proportionalGain = 10^(-1.25);       % rad of steering per m of look-ahead error
brakeTorque = -1000;                 % N-m, all four wheels together (negative brakes)
brakeStart = 2;                      % s
brakeEnd = 3.5;                      % s
patchFriction = 0.5;                 % a wet patch on a dry road...
patchStart = 50;                     % m along the path: ...where the braking starts
patchLength = 20;                    % m
deltaT = 0.01;                       % s
endTime = 6;                         % s
secondsPerStep = 4;                  % how long each panel shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_plotTimeYawRate','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: every plotting function on one run', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: the one run (dt7dof, closed-loop steering, open-loop braking)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=-1);
referencePath = [referencePath; referencePath(end,:) + 150*[1 0]];   % straight road after it
controller = struct('Type', 'lookAheadP', 'ReferencePath', referencePath, 'Parameters', ...
	struct('LookAheadDistance', speed*lookAheadTime, 'ProportionalGain', proportionalGain, 'MaxSteeringAngle', 30*pi/180));
% [time steering totalTorque]: the steering column is not used (the driver steers)
inputsVsTime = [0 0 0; brakeStart 0 0; brakeStart+deltaT 0 brakeTorque; brakeEnd 0 brakeTorque; ...
	brakeEnd+deltaT 0 0; endTime 0 0];
% The road: dry, with one wet patch across the lane (the friction under
% each wheel is looked up every step, and returned)
roadSurface = fcn_VD_fillStandardRoadSurface('icePatch', LowFriction=patchFriction, PatchStart=patchStart, ...
	PatchLength=patchLength, ReferencePath=referencePath, FigNum=-1);
[states, timeHistory, inputsUsed, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], ...
	inputsVsTime, vehicleParameters, SteeringController=controller, RoadSurface=roadSurface, FigNum=-1);
% The outputs share one time grid (trimmed to the shortest, to be safe)
numPoints = min([size(states,1), numel(timeHistory), size(inputsUsed,1), size(runResults.Acceleration,1), ...
	size(runResults.FrictionAtWheels,1)]);
states = states(1:numPoints,:);
timeHistory = timeHistory(1:numPoints);
inputsUsed = inputsUsed(1:numPoints,:);
bodyAcceleration = runResults.Acceleration(1:numPoints,:);     % [ax ay], m/s^2
frictionAtWheels = runResults.FrictionAtWheels(1:numPoints,:);  % [FL RL RR FR] (README C5)
% The states by name (vehicle.U, vehicle.X, ...), instead of by column
vehicle = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);
wheelSpeeds = [vehicle.omegaFL vehicle.omegaRL vehicle.omegaRR vehicle.omegaFR];   % rad/s, [FL RL RR FR]

% The tire signals, found again from the run, one step at a time: the
% same tire functions dt7dof is built from; the loads use the previous
% step's accelerations, as in the model
brushVehicle = runResults.Vehicle;
flatRoad = struct('grade', 0, 'bank_angle', 0);
slipAngles = zeros(numPoints, 4);
wheelSlips = zeros(numPoints, 4);
normalForces = zeros(numPoints, 4);
longitudinalTireForces = zeros(numPoints, 4);
lateralTireForces = zeros(numPoints, 4);
aligningMoments = zeros(numPoints, 4);
for ith_point = 1:numPoints
	U = vehicle.U(ith_point); V = vehicle.V(ith_point); r = vehicle.r(ith_point);
	wheelOmega = wheelSpeeds(ith_point,:)';
	steeringAngles = inputsUsed(ith_point,1)*[1; 0; 0; 1];   % front wheels (FL, FR: slots 1 and 4) steer
	frictionHere = frictionAtWheels(ith_point,:)';
	thisSlipAngle = fcn_VD_wheelsSlipAngles(U, V, r, steeringAngles, brushVehicle);
	thisWheelSlip = fcn_VD_wheelsSlipRatios(U, V, r, wheelOmega, steeringAngles, brushVehicle);
	thisNormalForce = fcn_VD_wheelsNormalForces(bodyAcceleration(max(ith_point-1,1),1:2)', brushVehicle, flatRoad, 'both');
	thisTireForce = fcn_VD_tireBrushForces(thisSlipAngle, thisWheelSlip, thisNormalForce, frictionHere, brushVehicle);
	slipAngles(ith_point,:) = thisSlipAngle';
	wheelSlips(ith_point,:) = thisWheelSlip';
	normalForces(ith_point,:) = thisNormalForce';
	longitudinalTireForces(ith_point,:) = thisTireForce(:,1)';
	lateralTireForces(ith_point,:) = thisTireForce(:,2)';
	aligningMoments(ith_point,:) = fcn_VD_tireBrushAligningMoments(thisSlipAngle, thisNormalForce, frictionHere, brushVehicle, thisWheelSlip)';
end

% What the drawing function needs, in one structure
sceneData.TimeHistory = timeHistory;
sceneData.Vehicle = vehicle;
sceneData.ReferencePath = referencePath;
sceneData.InputsUsed = inputsUsed;
sceneData.BodyAcceleration = bodyAcceleration;
sceneData.WheelSpeeds = wheelSpeeds;
sceneData.WheelSlips = wheelSlips;
sceneData.SlipAngles = slipAngles;
sceneData.NormalForces = normalForces;
sceneData.LongitudinalTireForces = longitudinalTireForces;
sceneData.LateralTireForces = lateralTireForces;
sceneData.AligningMoments = aligningMoments;
sceneData.FrictionAtWheels = frictionAtWheels;

%% The panels: one per group of plotting functions
% Each panel's drawing function draws its group from scratch, so any
% panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Panel 1 (goal): which plotting functions are there, and how are they used together? One run is drawn by all 17 fcn_VD_plot* time-history functions, a group per panel, each in a tile.'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2 (setup): Where and how fast: a look-ahead driver takes dt7dof through the %s path at %g m/s, ' ...
	'braking (%g N-m) from %g s to %g s over a wet patch; %d steps. fcn_VD_plotTrajectory([X Y], axes), with the gray reference ' ...
	'path added to the same axes; U falls from %.1f m/s to %.1f m/s while braking.'], pathInfo.Name, speed, brakeTorque, ...
	brakeStart, brakeEnd, numPoints, vehicle.U(1), min(vehicle.U))}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: How it turned, and what the driver did: yaw rate up to %.1f deg/s; steering ' ...
	'up to %.1f deg; the brake torque, split over the four wheels.'], max(abs(vehicle.r))*180/pi, ...
	max(abs(inputsUsed(:,1)))*180/pi)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: What the body felt, and the wheels: ax down to %.2f m/s^2, ay up to %.2f m/s^2; ' ...
	'wheel slip down to %.3f while braking (four lines: FL RL RR FR).'], min(bodyAcceleration(:,1)), ...
	max(abs(bodyAcceleration(:,2))), min(wheelSlips(:)))}, ...
	1, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: The tires: slip angles up to %.2f deg, loads from %.0f N to %.0f N, and the longitudinal ' ...
	'forces they make (braking from 2 s to 3.5 s).'], max(abs(slipAngles(:)))*180/pi, min(normalForces(:)), max(normalForces(:)))}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: The tires: the lateral forces and aligning moments of the lane change; the friction under ' ...
	'each wheel, %.2f, drops to %.2f on the wet patch (front wheels first, then rear).'], ...
	max(frictionAtWheels(:)), min(frictionAtWheels(:)))}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({['Panel 7 (summary): to use any of them, the last input is a figure number (its own figure, as before) or an axes handle ' ...
	'(a tile, as in panels 2 to 6): fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, yawRateAxes), with vehicle = fcn_VD_statesToStruct(states, ''dt7dof'').']; ...
	'Notice: the four-wheel signals always have four lines, FL RL RR FR (counterclockwise from the front left, seen from above), in that order (panels 3 to 6).'}, ...
	1, secondsPerStep, drawStage(7))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_plotting', StartPanel=startPanel);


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
% Draws one group of plotting functions into tiles that take the place of
% demoAxes: 1 the goal (the groups, as a list), 2 where and how fast, 3
% how it turned and what the driver did, 4 the body and the wheels, 5 and
% 6 the tires, 7 the summary (all 17 functions, as a list).
stepLines = {};
timeHistory = sceneData.TimeHistory;
vehicle = sceneData.Vehicle;
% Two columns of tiles, each with room to its right for its legend
twoByTwo = [0 0.56 0.34 0.40; 0.59 0.56 0.34 0.40; 0 0 0.34 0.40; 0.59 0 0.34 0.40];
switch stage
	case 1
		textAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0 1 1]);
		fcn_INTERNAL_textOnly(textAxes);
		groupNames = {'Where it went and how fast (3 functions)', ...
			'How it turned, and what the driver did (4)', ...
			'What the body felt, and the wheels (4)', ...
			'The tires: slip angles, loads, forces, aligning moments, friction (6)', ...
			'', 'Each function is given a tile''s axes as its last input.'};
		text(textAxes, 0.05, 0.85, groupNames, 'VerticalAlignment', 'top', 'FontSize', 12);

	case 2
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0.56 0.90 0.40; 0 0 0.37 0.40; 0.53 0 0.37 0.40]);
		fcn_VD_plotTrajectory([vehicle.X vehicle.Y], tileAxes(1));
		referenceLine = plot(tileAxes(1), sceneData.ReferencePath(:,1), sceneData.ReferencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 5, 'DisplayName', 'reference path');
		uistack(referenceLine, 'bottom');   % wide and gray, under the driven path
		axis(tileAxes(1), 'normal');   % the lane change is long and narrow: stretch it to see it
		xlim(tileAxes(1), [0 max(vehicle.X)]);
		ylim(tileAxes(1), [min(vehicle.Y) - 1, max(vehicle.Y) + 1]);
		fcn_VD_plotTimeLongitudinalVelocity(timeHistory, vehicle.U, tileAxes(2));
		fcn_VD_plotTimeLateralVelocity(timeHistory, vehicle.V, tileAxes(3));
		fcn_INTERNAL_tidyTiles(tileAxes, {'fcn_VD_plotTrajectory', 'fcn_VD_plotTimeLongitudinalVelocity', ...
			'fcn_VD_plotTimeLateralVelocity'});

	case 3
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, twoByTwo);
		fcn_VD_plotTimeYawRate(timeHistory, vehicle.r, tileAxes(1));
		fcn_VD_plotTimeYaw(timeHistory, vehicle.Phi, tileAxes(2));
		fcn_VD_plotTimeSteeringInputs(timeHistory, sceneData.InputsUsed(:,1), tileAxes(3));
		fcn_VD_plotTimeWheelTorque(timeHistory, sceneData.InputsUsed(:,2:5), tileAxes(4));
		fcn_INTERNAL_tidyTiles(tileAxes, {'fcn_VD_plotTimeYawRate', 'fcn_VD_plotTimeYaw', ...
			'fcn_VD_plotTimeSteeringInputs', 'fcn_VD_plotTimeWheelTorque'});

	case 4
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, twoByTwo);
		fcn_VD_plotTimeLongitudinalAcceleration(timeHistory, sceneData.BodyAcceleration(:,1), tileAxes(1));
		fcn_VD_plotTimeLateralAcceleration(timeHistory, sceneData.BodyAcceleration(:,2), tileAxes(2));
		fcn_VD_plotTimeWheelSpeed(timeHistory, sceneData.WheelSpeeds, tileAxes(3));
		fcn_VD_plotTimeWheelSlip(timeHistory, sceneData.WheelSlips, tileAxes(4));
		fcn_INTERNAL_tidyTiles(tileAxes, {'fcn_VD_plotTimeLongitudinalAcceleration', 'fcn_VD_plotTimeLateralAcceleration', ...
			'fcn_VD_plotTimeWheelSpeed', 'fcn_VD_plotTimeWheelSlip'});

	case 5
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, twoByTwo(1:3,:));
		fcn_VD_plotTimeSlipAngle(timeHistory, sceneData.SlipAngles, tileAxes(1));
		fcn_VD_plotTimeNormalForce(timeHistory, sceneData.NormalForces, tileAxes(2));
		fcn_VD_plotTimeLongitudinalTireForce(timeHistory, sceneData.LongitudinalTireForces, tileAxes(3));
		fcn_INTERNAL_tidyTiles(tileAxes, {'fcn_VD_plotTimeSlipAngle', 'fcn_VD_plotTimeNormalForce', ...
			'fcn_VD_plotTimeLongitudinalTireForce'});

	case 6
		tileAxes = fcn_INTERNAL_makeTiles(demoAxes, twoByTwo(1:3,:));
		fcn_VD_plotTimeLateralTireForce(timeHistory, sceneData.LateralTireForces, tileAxes(1));
		fcn_VD_plotTimeAligningMoment(timeHistory, sceneData.AligningMoments, tileAxes(2));
		fcn_VD_plotTimeFriction(timeHistory, sceneData.FrictionAtWheels, tileAxes(3));
		fcn_INTERNAL_tidyTiles(tileAxes, {'fcn_VD_plotTimeLateralTireForce', 'fcn_VD_plotTimeAligningMoment', ...
			'fcn_VD_plotTimeFriction'});

	otherwise
		% The summary: the catalog, by group, as a student would look it up
		textAxes = fcn_INTERNAL_makeTiles(demoAxes, [0 0 1 1]);
		fcn_INTERNAL_textOnly(textAxes);
		catalogLeft = {'\bfWhere and how fast\rm', 'fcn\_VD\_plotTrajectory', 'fcn\_VD\_plotTimeLongitudinalVelocity', ...
			'fcn\_VD\_plotTimeLateralVelocity', '', '\bfHow it turned\rm', 'fcn\_VD\_plotTimeYawRate', 'fcn\_VD\_plotTimeYaw', '', ...
			'\bfWhat the driver did\rm', 'fcn\_VD\_plotTimeSteeringInputs', 'fcn\_VD\_plotTimeWheelTorque'};
		catalogRight = {'\bfWhat the body felt\rm', 'fcn\_VD\_plotTimeLongitudinalAcceleration', ...
			'fcn\_VD\_plotTimeLateralAcceleration', '', '\bfThe wheels\rm', 'fcn\_VD\_plotTimeWheelSpeed', ...
			'fcn\_VD\_plotTimeWheelSlip', '', '\bfThe tires\rm', 'fcn\_VD\_plotTimeSlipAngle', 'fcn\_VD\_plotTimeNormalForce', ...
			'fcn\_VD\_plotTimeLongitudinalTireForce', 'fcn\_VD\_plotTimeLateralTireForce', 'fcn\_VD\_plotTimeAligningMoment', ...
			'fcn\_VD\_plotTimeFriction'};
		text(textAxes, 0.02, 0.98, catalogLeft, 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
		text(textAxes, 0.52, 0.98, catalogRight, 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'tex');
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_makeTiles
function tileAxes = fcn_INTERNAL_makeTiles(demoAxes, tileRects)
% Tiles in the place of the navigator's axes, one per row of tileRects,
% [left bottom width height] as fractions of the navigator's plot box.
% The space right of a tile is left for its legend. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next step, and shows its
% own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
numTiles = size(tileRects, 1);
tileAxes = gobjects(numTiles, 1);
for ith_tile = 1:numTiles
	thisRect = tileRects(ith_tile,:);
	tileAxes(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
		'PositionConstraint', 'innerposition', 'InnerPosition', ...
		[plotBox(1)+thisRect(1)*plotBox(3) plotBox(2)+thisRect(2)*plotBox(4) thisRect(3)*plotBox(3) thisRect(4)*plotBox(4)]);
	hold(tileAxes(ith_tile), 'on');
	grid(tileAxes(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles

%% fcn_INTERNAL_tidyTiles
function fcn_INTERNAL_tidyTiles(tileAxes, functionNames)
% The plotting functions use large fonts, sized for a figure of their own;
% in a tile they are made smaller, and each tile is titled with the
% function that drew it. A legend with one line is removed (the title
% says it); any other goes just right of its tile, so it never covers the
% data (W093). The tile's Tag is set again, in case a
% plotting function reset its axes, so the navigator always deletes it.
for ith_tile = 1:numel(tileAxes)
	axesHandle = tileAxes(ith_tile);
	set(axesHandle, 'Tag', 'demoPanels_tile', 'FontSize', 7);
	set(axesHandle.XLabel, 'FontSize', 8);
	set(axesHandle.YLabel, 'FontSize', 8);
	title(axesHandle, functionNames{ith_tile}, 'FontSize', 8, 'Interpreter', 'none');
	legendHandle = axesHandle.Legend;
	if ~isempty(legendHandle) && numel(legendHandle.String) <= 1
		% One line: the tile's title already says what it is
		delete(legendHandle);
	elseif ~isempty(legendHandle)
		set(legendHandle, 'FontSize', 7, 'Location', 'none', 'Units', 'normalized');
		set(axesHandle, 'Units', 'normalized');
		plotBox = get(axesHandle, 'InnerPosition');
		legendBox = get(legendHandle, 'Position');
		set(legendHandle, 'Position', [plotBox(1)+plotBox(3)+0.01, plotBox(2)+plotBox(4)-legendBox(4), legendBox(3), legendBox(4)]);
	end
end
% The same for the axes with degrees at the right of some tiles
% (fcn_VD_plotAddDegreeAxis makes them, with hidden handles)
degreeAxes = findall(ancestor(tileAxes(1), 'figure'), 'Type', 'axes', 'Tag', 'demoPanels_tile', 'HandleVisibility', 'off');
set(degreeAxes, 'FontSize', 7);
for ith_axes = 1:numel(degreeAxes)
	set([degreeAxes(ith_axes).XLabel degreeAxes(ith_axes).YLabel], 'FontSize', 8);
end
end % Ends fcn_INTERNAL_tidyTiles

%% fcn_INTERNAL_textOnly
function fcn_INTERNAL_textOnly(textAxes)
% Makes the axes a blank page for text, from 0 to 1 both ways: no ticks,
% no box, no background. The axes stay visible (not axis off), so a
% picture made from the figure's visible axes keeps the text.
xlim(textAxes, [0 1]); ylim(textAxes, [0 1]);
set(textAxes, 'XTick', [], 'YTick', [], 'XColor', 'none', 'YColor', 'none', 'Color', 'none', 'Box', 'off');
grid(textAxes, 'off');
end % Ends fcn_INTERNAL_textOnly
