%% script_demo_VD_frictionFromMoment
% Demo: reading the road's friction from a tire's aligning moment, the
% twist a cornering tire puts on its steering axis.
% Panel 1: how a moment tells the friction, and why braking must be taken
% into account. Panel 2: a car (dt7dof) that corners, then also brakes:
% the friction read by an estimator that ignores the wheel slip, and by
% one that takes it into account, against the true friction. Panel 3: a map
% of steering against friction: where the method works, and the two places
% where it does not.
%
% The estimator is fcn_VD_tireBrushFrictionFromMoment, with and
% without its optional input wheel_slip; with it, the answer comes from
% fcn_VD_tireBrushFrictionFromMoment (W142). Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_frictionFromMoment.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_frictionFromMoment
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_frictionFromMoment
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: moments in N-m, speeds in m/s, times in s, and angles in rad (and
% deg); friction and wheel slip are ratios, without a unit.
%
% This script was written on 2026_12_22 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_frictionFromMoment
%   % * First write (W142, Q345 A, D270)
%   % * Panel 3 is now a map of where the method works, in place of three
%   %   failure cases, one of them with a tire stiffer sideways than
%   %   lengthwise, which no normal tire is (Sean, D275)
%   % * Its results are stored in Data and loaded, so it starts at once
%   %   (Sean, 11:10 PM; D275)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_frictionFromMoment
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_frictionFromMoment
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts
%   %   with its number, a unit on every number, and no "[-]" after the
%   %   names of ratios

% TO-DO:
%
% (none)



%% Settings for this demo (EDIT HERE)
trueFriction = 0.9;                  % the road, in panels 1 and 2
speed = 20;                          % m/s, at the start of panel 2
steeringAngle = 2*pi/180;            % rad, road-wheel angle held through panel 2
brakeTorque = -1500;                 % N-m on all four wheels together: about 0.4 g
brakeTime = 3;                       % s, when the braking starts
endTime = 6;                         % s
deltaT = 0.01;                       % s
momentError = 0.05;                  % the measuring error tried in panel 2: 5 percent of the moment
exampleSlipAngle = 0.02;             % rad (1.1 deg), the tire of panel 1
exampleWheelSlip = -0.025;           % the braking slip of panel 1 (2.5 percent)
exampleLoad = 4000;                  % N, on the tire of panel 1
mapSpeed = 20;                       % m/s, panel 3: steady cornering at this speed, not braking
mapSteering = (0.25:0.25:8)*pi/180;  % rad, the steering angles of the map
mapFrictions = 0.05:0.05:1;          % its road frictions
sensorError = [0.05 0.5];            % the map's measuring error: 5 percent of the moment plus 0.5 N-m (assumed)
secondsPerStep = 6;                  % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_tireBrushFrictionFromMoment','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Reading the road''s friction from a tire''s aligning moment', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
% Computed once and stored in Data; loaded after that, so the demo starts at
% once. It is computed again when a setting below or the vehicle differs, or
% when demoRecompute is set to true first (after a change in the library)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
runsFile = fullfile('Data', 'demoData_frictionFromMoment.mat');
resultSettings = struct('trueFriction', trueFriction, 'speed', speed, 'steeringAngle', steeringAngle, 'brakeTorque', brakeTorque,  ...
	'brakeTime', brakeTime, 'endTime', endTime, 'deltaT', deltaT, 'momentError', momentError,  ...
	'exampleSlipAngle', exampleSlipAngle, 'exampleWheelSlip', exampleWheelSlip, 'exampleLoad', exampleLoad,  ...
	'mapSpeed', mapSpeed, 'mapSteering', mapSteering, 'mapFrictions', mapFrictions,  ...
	'sensorError', sensorError, ...
	'vehicleParameters', loadedVehicle.vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
sceneData = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, Recompute=flagRecompute);

%% The panels: one per step of the story
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1: how a tire tells the friction: cornering, it twists its steering axis (the aligning moment). ' ...
	'A sensor in the steering can measure that, and how large it is depends on the road.']}, 3, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: a car (dt7dof) turns at %g m/s and from %g s also brakes, about 0.4 g. The friction read ' ...
	'at its front left tire, on a road with a friction of %.1f.'], speed, brakeTime, trueFriction)}, 3, secondsPerStep, drawStage(2))];
panels(end+1) = fcn_INTERNAL_makePanel({sprintf(['Panel 3: where to use it: the same car cornering steadily at %g m/s, not braking, at every steering angle on ' ...
	'every road. The moment is measured with an error of %.0f%% plus %g N-m.'], mapSpeed, 100*sensorError(1), sensorError(2))}, ...
	3, secondsPerStep, drawStage(3));

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_frictionFromMoment', StartPanel=startPanel);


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

%% fcn_INTERNAL_computeResults
function sceneData = fcn_INTERNAL_computeResults(settings)
% Everything the panels show, from the settings at the top of this script
trueFriction = settings.trueFriction;
speed = settings.speed;
steeringAngle = settings.steeringAngle;
brakeTorque = settings.brakeTorque;
brakeTime = settings.brakeTime;
endTime = settings.endTime;
deltaT = settings.deltaT;
momentError = settings.momentError;
exampleSlipAngle = settings.exampleSlipAngle;
exampleWheelSlip = settings.exampleWheelSlip;
exampleLoad = settings.exampleLoad;
mapSpeed = settings.mapSpeed;
mapSteering = settings.mapSteering;
mapFrictions = settings.mapFrictions;
sensorError = settings.sensorError;
vehicleParameters = settings.vehicleParameters;

tires = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);   % per wheel, FL RL RR FR
frontTire = struct('Ca', tires.Ca(1), 'Cx', tires.Cx(1), 'contact_patch_length', tires.contact_patch_length(1), ...
	'friction_ratio', tires.friction_ratio);

% 1. One front tire: its moment against slip angle on three roads, and
% against friction at one slip angle, coasting and braking
slipAngles = linspace(0, 0.12, 200)';
exampleFrictions = [0.3 0.6 trueFriction];
momentsBySlip = zeros(numel(slipAngles), numel(exampleFrictions));
for ith_friction = 1:numel(exampleFrictions)
	momentsBySlip(:,ith_friction) = fcn_INTERNAL_moment(slipAngles, exampleLoad, exampleFrictions(ith_friction), frontTire, 0);
end
frictions = linspace(0.05, 1.8, 500)';
momentsCoasting = fcn_INTERNAL_moment(exampleSlipAngle, exampleLoad, frictions, frontTire, 0);
momentsBraking = fcn_INTERNAL_moment(exampleSlipAngle, exampleLoad, frictions, frontTire, exampleWheelSlip);
measuredCoasting = fcn_INTERNAL_moment(exampleSlipAngle, exampleLoad, trueFriction, frontTire, 0);
measuredBraking = fcn_INTERNAL_moment(exampleSlipAngle, exampleLoad, trueFriction, frontTire, exampleWheelSlip);
% The braking tire's moment, read as if it were not braking, then correctly
readIgnoring = fcn_VD_tireBrushFrictionFromMoment(exampleSlipAngle, exampleLoad, measuredBraking, 0, frontTire);
readCorrectly = fcn_VD_tireBrushFrictionFromMoment(exampleSlipAngle, exampleLoad, measuredBraking, exampleWheelSlip, frontTire);

% 2. The car: it steers into a turn, then also brakes. From its states come
% each tire's slips and load; from those, the moments a sensor would read
times = (0:deltaT:endTime)';
inputsVsTime = [times, steeringAngle*min(times/0.5, 1), brakeTorque*min(max((times - brakeTime)/0.3, 0), 1)];
[states, runTimes, inputsUsed, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], deltaT, [0 endTime], inputsVsTime, ...
	vehicleParameters, FrictionCoefficient=trueFriction, FigNum=-1);
car = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);      % the states by name
numTimes = numel(runTimes);
wheelSpeeds = [car.omegaFL car.omegaRL car.omegaRR car.omegaFR];
levelRoad = struct('grade', 0, 'bank_angle', 0);
carSlipAngles = nan(numTimes,4); carWheelSlips = nan(numTimes,4); carMoments = nan(numTimes,4);
readings = struct('Ignoring', nan(numTimes,4), 'Aware', nan(numTimes,4), 'Low', nan(numTimes,4), 'High', nan(numTimes,4));
for ith_time = 2:numTimes
	wheelAngles = [inputsUsed(ith_time,1); 0; 0; inputsUsed(ith_time,1)];
	alpha = fcn_VD_wheelsSlipAngles(car.U(ith_time), car.V(ith_time), car.r(ith_time), wheelAngles, tires);
	kappa = fcn_VD_wheelsSlipRatios(car.U(ith_time), car.V(ith_time), car.r(ith_time), wheelSpeeds(ith_time,:)', wheelAngles, tires);
	loads = fcn_VD_wheelsNormalForces(runResults.Acceleration(ith_time-1,1:2)', tires, levelRoad, 'both');
	moments = fcn_VD_tireBrushAligningMoments(alpha, loads, trueFriction*ones(4,1), tires, kappa);
	carSlipAngles(ith_time,:) = alpha'; carWheelSlips(ith_time,:) = kappa'; carMoments(ith_time,:) = moments';
	% The estimator, not told of the wheel slip, then told; then with the
	% moment measured a little too small and too large
	readings.Ignoring(ith_time,:) = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, moments, [], tires)';
	readings.Aware(ith_time,:) = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, moments, kappa, tires)';
	readings.Low(ith_time,:) = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, (1 - momentError)*moments, kappa, tires)';
	readings.High(ith_time,:) = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, (1 + momentError)*moments, kappa, tires)';
end
isBraking = runTimes > brakeTime + 0.5;
ignoringAtEnd = readings.Ignoring(end,1);                      % front left
worstAwareError = max(abs(readings.Aware(runTimes > 1,1) - trueFriction));

% 3. Where it works: steady cornering of the same car, for every steering
% angle on every road, and how far off the friction read is when the moment
% is measured with sensorError
corneringMap = fcn_INTERNAL_mapCornering(mapSpeed, mapSteering, mapFrictions, sensorError, vehicleParameters, tires);

% What the drawing function needs, in one structure
sceneData = struct('SlipAngles', slipAngles, 'ExampleFrictions', exampleFrictions, 'MomentsBySlip', momentsBySlip, ...
	'Frictions', frictions, 'MomentsCoasting', momentsCoasting, 'MomentsBraking', momentsBraking, 'MeasuredCoasting', measuredCoasting, ...
	'MeasuredBraking', measuredBraking, 'ReadIgnoring', readIgnoring, 'ReadCorrectly', readCorrectly, 'TrueFriction', trueFriction, ...
	'ExampleSlipAngle', exampleSlipAngle, 'ExampleWheelSlip', exampleWheelSlip, 'Times', runTimes, 'WheelSlips', carWheelSlips, ...
	'Moments', carMoments, 'Readings', readings, 'BrakeTime', brakeTime, 'IgnoringAtEnd', ignoringAtEnd, 'MomentError', momentError, ...
	'WorstAwareError', worstAwareError, 'Map', corneringMap, 'MapSpeed', mapSpeed, 'SensorError', sensorError);
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_moment
function moments = fcn_INTERNAL_moment(slipAngles, load, frictions, tire, wheelSlip)
% The aligning moment of one tire, for a list of slip angles or a list of
% frictions. The single-track function works on two tires at a time, so
% each case is given to it twice and read once.
numCases = max(numel(slipAngles), numel(frictions));
slipAngles = slipAngles(:).*ones(numCases,1);
frictions = frictions(:).*ones(numCases,1);
moments = zeros(numCases, 1);
for ith_case = 1:numCases
	pair = fcn_VD_tireBrushAligningMoments(slipAngles(ith_case)*[1;1], load*[1;1], frictions(ith_case)*[1;1], tire, wheelSlip*[1;1]);
	moments(ith_case) = pair(1);
end
end % Ends fcn_INTERNAL_moment

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch. The same colors throughout: gray the true
% friction, orange a reading that ignores the wheel slip, blue one that
% takes it into account
colors = struct('True', [0.6 0.6 0.6], 'Ignoring', [0.85 0.33 0.10], 'Aware', [0 0.45 0.74]);
switch stage
	case 1
		stepLines = fcn_INTERNAL_drawPrinciple(demoAxes, sceneData, stepIndex, colors);
	case 2
		stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex, colors);
	otherwise
		stepLines = fcn_INTERNAL_drawMap(demoAxes, sceneData, stepIndex);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawPrinciple
function stepLines = fcn_INTERNAL_drawPrinciple(demoAxes, sceneData, stepIndex, colors)
% Panel 1. Left: the moment against slip angle on three roads. Right (from
% step 2): the moment each friction would give at one slip angle
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
roadColors = [0.45 0.75 0.95; 0.55 0.55 0.55; 0 0 0];
for ith_friction = 1:numel(sceneData.ExampleFrictions)
	plot(tiles(1), sceneData.SlipAngles, sceneData.MomentsBySlip(:,ith_friction), '-', 'LineWidth', 2, 'Color', roadColors(ith_friction,:), ...
		'DisplayName', sprintf('friction %.1f', sceneData.ExampleFrictions(ith_friction)));
end
plot(tiles(1), sceneData.ExampleSlipAngle, sceneData.MeasuredCoasting, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 8, 'DisplayName', 'this tire');
xlabel(tiles(1), 'Slip angle [rad]'); ylabel(tiles(1), 'Aligning moment [N-m]');
title(tiles(1), 'One front tire, not braking', 'FontSize', 10);
legend(tiles(1), 'Location', 'northeast', 'FontSize', 8);
ylim(tiles(1), [0 1.5*max(sceneData.MomentsBySlip(:))]);
xlabel(tiles(2), 'Friction coefficient'); ylabel(tiles(2), 'Aligning moment [N-m]');
title(tiles(2), sprintf('At a slip angle of %.3f rad', sceneData.ExampleSlipAngle), 'FontSize', 10);
xlim(tiles(2), sceneData.Frictions([1 end])'); ylim(tiles(2), get(tiles(1), 'YLim'));
switch stepIndex
	case 1
		set(tiles(2), 'Visible', 'off'); set(findall(tiles(2), 'Type', 'text'), 'Visible', 'off');
		stepLines = {'At the same slip angle, a road with more friction gives a larger moment: at the black dot, only a friction of 0.9 fits.'};
	case 2
		plot(tiles(2), sceneData.Frictions, sceneData.MomentsCoasting, 'k-', 'LineWidth', 2, 'DisplayName', 'moment, not braking');
		fcn_INTERNAL_plotReading(tiles(2), sceneData.TrueFriction, sceneData.MeasuredCoasting, [0 0 0], sprintf('reads %.2f', sceneData.TrueFriction));
		legend(tiles(2), 'Location', 'northwest', 'FontSize', 8);
		stepLines = {'So read it backward: go from the measured moment across to the curve, then down to the friction.'};
	otherwise
		plot(tiles(2), sceneData.Frictions, sceneData.MomentsCoasting, '-', 'LineWidth', 2, 'Color', colors.Ignoring, 'DisplayName', 'curve ignoring the braking');
		plot(tiles(2), sceneData.Frictions, sceneData.MomentsBraking, '-', 'LineWidth', 2, 'Color', colors.Aware, ...
			'DisplayName', sprintf('curve for %.1f%% braking slip', -100*sceneData.ExampleWheelSlip));
		fcn_INTERNAL_plotReading(tiles(2), sceneData.ReadIgnoring, sceneData.MeasuredBraking, colors.Ignoring, sprintf('reads %.2f', sceneData.ReadIgnoring));
		fcn_INTERNAL_plotReading(tiles(2), sceneData.ReadCorrectly, sceneData.MeasuredBraking, colors.Aware, sprintf('reads %.2f', sceneData.ReadCorrectly));
		legend(tiles(2), 'Location', 'northwest', 'FontSize', 8);
		stepLines = {sprintf(['Braking changes the curve. The same road, %.1f%% braking slip: read off the old curve, the moment says ' ...
			'%.2f; off the right one, %.2f.'], -100*sceneData.ExampleWheelSlip, sceneData.ReadIgnoring, sceneData.ReadCorrectly)};
end
end % Ends fcn_INTERNAL_drawPrinciple

%% fcn_INTERNAL_plotReading
function fcn_INTERNAL_plotReading(axesHandle, friction, moment, color, label)
% A reading: across from the moment axis, down to the friction axis
plot(axesHandle, [0 friction friction], [moment moment 0], '-', 'Color', color, 'LineWidth', 1.2, 'HandleVisibility', 'off');
plot(axesHandle, friction, moment, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 7, 'DisplayName', label);
end % Ends fcn_INTERNAL_plotReading

%% fcn_INTERNAL_drawCar
function stepLines = fcn_INTERNAL_drawCar(demoAxes, sceneData, stepIndex, colors)
% Panel 2, front left tire: its wheel slip, its moment, and the friction
% read from the moment, which gets half of the space
tiles = fcn_INTERNAL_makeTiles(demoAxes, 3, 1);
topBox = get(tiles(1), 'InnerPosition'); bottomBox = get(tiles(3), 'InnerPosition');
fullHeight = topBox(2) + topBox(4) - bottomBox(2);
heights = [0.13 0.13 0.48]*fullHeight;
bottoms = bottomBox(2) + [0.87 0.61 0]*fullHeight;
for ith_tile = 1:3
	set(tiles(ith_tile), 'InnerPosition', [topBox(1) bottoms(ith_tile) topBox(3) heights(ith_tile)]);
end
times = sceneData.Times;
plot(tiles(1), times, sceneData.WheelSlips(:,1), 'k-', 'LineWidth', 2);
plot(tiles(2), times, abs(sceneData.Moments(:,1)), 'k-', 'LineWidth', 2);
plot(tiles(3), times([1 end]), sceneData.TrueFriction*[1 1], '-', 'LineWidth', 6, 'Color', colors.True, 'DisplayName', 'true friction');
if stepIndex == 3
	isRead = isfinite(sceneData.Readings.Low(:,1)) & isfinite(sceneData.Readings.High(:,1)) & times > 0.5;
	bandTimes = times(isRead);
	fill(tiles(3), [bandTimes; flipud(bandTimes)], [sceneData.Readings.Low(isRead,1); flipud(sceneData.Readings.High(isRead,1))], ...
		colors.Aware, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', sprintf('if the moment is measured %.0f%% wrong', 100*sceneData.MomentError));
end
if stepIndex ~= 3
	plot(tiles(3), times, sceneData.Readings.Ignoring(:,1), '-', 'LineWidth', 2, 'Color', colors.Ignoring, 'DisplayName', 'read, ignoring the wheel slip');
end
if stepIndex >= 2
	plot(tiles(3), times, sceneData.Readings.Aware(:,1), '-', 'LineWidth', 2, 'Color', colors.Aware, 'DisplayName', 'read, with the wheel slip');
end
titles = {'Wheel slip, negative: braking', 'Aligning moment, size [N-m]', 'Friction against time [s]'};
for ith_tile = 1:3
	title(tiles(ith_tile), titles{ith_tile}, 'FontSize', 9);
	xlim(tiles(ith_tile), times([1 end]));
end
ylim(tiles(1), [-0.035 0.005]); set(tiles(1), 'YTick', [-0.03 0]); ylim(tiles(2), [0 1.2*max(abs(sceneData.Moments(:,1)))]); ylim(tiles(3), [0.4 2.2]);
legend(tiles(3), 'Location', 'northwest', 'FontSize', 8);
switch stepIndex
	case 1
		stepLines = {sprintf(['An estimator that ignores the wheel slip, as in the paper it comes from: right while cornering, wrong ' ...
			'once the car brakes. It ends at %.1f.'], sceneData.IgnoringAtEnd)};
	case 2
		stepLines = {['Told the wheel slip, it stays on the true friction. (The moment here comes from the same tire model, so this ' ...
			'checks the calculation, not a real tire.)']};
	otherwise
		isLate = times > times(end) - 0.1;
		stepLines = {sprintf(['How much a measuring error matters: with the moment %.0f%% too small or too large, it reads between %.2f ' ...
			'and %.2f at the end of the braking.'], 100*sceneData.MomentError, min(sceneData.Readings.Low(isLate,1)), max(sceneData.Readings.High(isLate,1)))};
end
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_mapCornering
function corneringMap = fcn_INTERNAL_mapCornering(speed, steeringAngles, frictions, sensorError, vehicleParameters, tires)
% dt7dof turning steadily at every steering angle (columns) on every road
% (rows): what the outer front tire's moment says about the friction when
% the moment is measured with an error, and what share of its contact
% patch slides
speedParameters = fcn_VD_controllerDriverSpeedProportional("defaults", vehicleParameters);
speedParameters.TargetSpeed = speed;
speedKeeper = struct('Function', @fcn_VD_controllerDriverSpeedProportional, 'Parameters', speedParameters);
levelRoad = struct('grade', 0, 'bank_angle', 0);
corneringMap = struct('SteeringAngles', steeringAngles, 'Frictions', frictions, ...
	'ReadingErrors', nan(numel(frictions), numel(steeringAngles)), 'SlidingShares', nan(numel(frictions), numel(steeringAngles)));
turnTime = 5;                                                  % s: a 1 s turn-in, then steady
for ith_friction = 1:numel(frictions)
	friction = frictions(ith_friction);
	for ith_angle = 1:numel(steeringAngles)
		steering = steeringAngles(ith_angle);
		[states, ~, ~, runResults] = fcn_VD_dt7dofRK4([speed 0 0 0 0 0], 0.01, [0 turnTime], [0 0 0; 1 steering 0; turnTime steering 0], ...
			vehicleParameters, FrictionCoefficient=friction, TorqueController=speedKeeper, FigNum=-1);
		car = fcn_VD_statesToStruct(states(end,:), 'dt7dof', FigNum=-1);
		wheelAngles = [steering; 0; 0; steering];
		alpha = fcn_VD_wheelsSlipAngles(car.U, car.V, car.r, wheelAngles, tires);
		kappa = fcn_VD_wheelsSlipRatios(car.U, car.V, car.r, [car.omegaFL; car.omegaRL; car.omegaRR; car.omegaFR], wheelAngles, tires);
		loads = fcn_VD_wheelsNormalForces(runResults.Acceleration(end-1,1:2)', tires, levelRoad, 'both');
		moments = fcn_VD_tireBrushAligningMoments(alpha, loads, friction*ones(4,1), tires, kappa);
		% The share of the patch that slides: 1 when all of it does
		outer = 4;                                             % front right, in this left turn
		elasticForce = hypot(tires.Cx(outer)*kappa(outer), tires.Ca(outer)*tan(alpha(outer)))/(1 + kappa(outer));
		corneringMap.SlidingShares(ith_friction, ith_angle) = min(elasticForce/(3*friction*loads(outer)), 1);
		% The moment measured too small, then too large
		if 0 ~= moments(outer)
			error_Nm = sensorError(1)*abs(moments) + sensorError(2);
			readLow = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, moments - sign(moments).*error_Nm, kappa, tires);
			readHigh = fcn_VD_tireBrushFrictionFromMoment(alpha, loads, moments + sign(moments).*error_Nm, kappa, tires);
			corneringMap.ReadingErrors(ith_friction, ith_angle) = max(abs([readLow(outer) readHigh(outer)] - friction))/friction;
			if any(isnan([readLow(outer) readHigh(outer)]))
				corneringMap.ReadingErrors(ith_friction, ith_angle) = NaN;   % the wrong moment fits no friction at all
			end
		end
	end
end
end % Ends fcn_INTERNAL_mapCornering

%% fcn_INTERNAL_mapRegions
function regions = fcn_INTERNAL_mapRegions(corneringMap)
% Names every cell: 1 works (read within 20 percent), 2 rough (within 50),
% 3 too little steering, 4 the tire slides
regions = ones(size(corneringMap.ReadingErrors));
regions(corneringMap.ReadingErrors > 0.2) = 2;
isUnreadable = ~(corneringMap.ReadingErrors <= 0.5);
regions(isUnreadable & corneringMap.SlidingShares < 0.5) = 3;
regions(isUnreadable & corneringMap.SlidingShares >= 0.5) = 4;
end % Ends fcn_INTERNAL_mapRegions

%% fcn_INTERNAL_drawMap
function stepLines = fcn_INTERNAL_drawMap(demoAxes, sceneData, stepIndex)
% Panel 3: steering against friction. Step 1 colors the area with too
% little steering, step 2 adds the area where the tire slides, step 3 the
% area between them, where the method works
mapAxes = fcn_INTERNAL_makeTiles(demoAxes, 1, 1);
set(mapAxes, 'InnerPosition', get(mapAxes, 'InnerPosition') + [0.05 0 -0.05 0]);   % room for the roads' names
corneringMap = sceneData.Map;
regions = fcn_INTERNAL_mapRegions(corneringMap);
regionColors = [0.55 0.83 0.52; 0.98 0.90 0.55; 0.95 0.68 0.62; 0.66 0.78 0.92];   % works, rough, too little steering, slides
notShown = [0.95 0.95 0.95];
isShown = [stepIndex > 2, stepIndex > 2, true, stepIndex > 1];
regionColors(~isShown,:) = repmat(notShown, sum(~isShown), 1);
image(mapAxes, corneringMap.SteeringAngles, corneringMap.Frictions, reshape(regionColors(regions(:),:), [size(regions) 3]));
angleStep = diff(corneringMap.SteeringAngles(1:2)); frictionStep = diff(corneringMap.Frictions(1:2));
set(mapAxes, 'YDir', 'normal', 'XLim', corneringMap.SteeringAngles([1 end]) + angleStep/2*[-1 1], 'YLim', corneringMap.Frictions([1 end]) + frictionStep/2*[-1 1], ...
	'YTick', [0.1 0.3 0.6 0.9], 'YTickLabel', {'0.1 ice', '0.3 snow', '0.6 wet', '0.9 dry'}, 'Layer', 'top');
xlabel(mapAxes, 'Steering, road-wheel angle [rad]'); ylabel(mapAxes, 'Friction of the road');
labels = {'WORKS', '', {'too little', 'steering'}, {'the tire slides:', 'use its slip instead'}};
for ith_region = [1 3 4]
	if isShown(ith_region)
		[rows, columns] = find(regions == ith_region);
		text(mapAxes, median(corneringMap.SteeringAngles(columns)), median(corneringMap.Frictions(rows)), labels{ith_region}, ...
			'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10 + 6*(ith_region == 1));
	end
end
fcn_VD_plotAddDegreeAxis(mapAxes, Axis='x', FigNum=-1);
switch stepIndex
	case 1
		stepLines = {'Near the left edge the car hardly turns: the moment is small, and almost the same on every road.'};
	case 2
		stepLines = {['At the lower right most or all of the contact patch slides, and the moment fades to nothing. It then only says "this much friction or ' ...
			'less"; how much the tire slips tells more there.']};
	otherwise
		degrees = corneringMap.SteeringAngles*180/pi;
		works = @(friction) degrees(regions(abs(corneringMap.Frictions - friction) < 1E-9,:) == 1);
		stepLines = {sprintf(['Between them it works (green, within 20%%; yellow, within 50%%): from %.1f deg of steering on a dry road, ' ...
			'%.1f deg on a wet one, and %.1f deg to %.1f deg on snow. Use it when the car corners firmly but still grips.'], min(works(0.9)), min(works(0.6)), ...
			min(works(0.3)), max(works(0.3)))};
end
end % Ends fcn_INTERNAL_drawMap

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes, numberOfRows, numberOfColumns)
% Axes in rows and columns in the place of the navigator's axes, which
% deletes every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn). Numbered along the rows.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
rowGap = 0.13*plotBox(4)*(numberOfRows > 1);
columnGap = 0.075*(numberOfColumns > 1);
tileWidth = (plotBox(3) - 0.04 - (numberOfColumns - 1)*columnGap)/numberOfColumns;
tileHeight = (0.96*plotBox(4) - (numberOfRows - 1)*rowGap)/numberOfRows;
tiles = gobjects(1, numberOfRows*numberOfColumns);
for ith_tile = 1:numel(tiles)
	column = mod(ith_tile - 1, numberOfColumns);
	row = floor((ith_tile - 1)/numberOfColumns);
	tiles(ith_tile) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1) + column*(tileWidth + columnGap), plotBox(2) + (numberOfRows - 1 - row)*(tileHeight + rowGap), tileWidth, tileHeight]);
	hold(tiles(ith_tile), 'on'); grid(tiles(ith_tile), 'on'); box(tiles(ith_tile), 'on');
end
end % Ends fcn_INTERNAL_makeTiles
