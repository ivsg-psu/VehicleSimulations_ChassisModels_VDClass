%% script_demo_VD_ABS
% Demo: what anti-lock brakes (ABS) do. The driver brakes harder than a wet
% road allows. Panel 1: a straight stop, one front wheel: its brake torque,
% its speed beside the car's, and its slip, first with no ABS (the wheel
% locks), then with ABS, then the braking force against the slip, on the
% tire's own curve. Panel 2: the two straight stops in neighboring lanes.
% Panel 3: the same braking while steering around a
% stopped car: with locked wheels the car slides straight on, with ABS it
% turns.
%
% The car is dt7dof with the options BrakeSubsystem=, here the
% slip-threshold rule of early ABS systems
% (fcn_VD_controllerSubsystemABSSlipThreshold; W138, D242), and
% TirePeakOverSliding=1.15, a tire whose braking force has a peak (an
% estimate, D265). Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_ABS.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_ABS
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 2; script_demo_VD_ABS
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, forces in N and torques in N-m; slip
% is a fraction, 0 for a rolling wheel and 1 for a locked one.
%
% This script was written on 2026_12_22 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_ABS
%   % * First write (W138, Q342 A), in the style of
%   %   script_demo_VD_steeringActuatorDynamics
%   % * Sean's review (Q343): the ABS car blue and the stopped car red; new
%   %   panel 2, the two straight stops side by side; panel 1, step 3, the
%   %   braking force against the slip on the tire's curve

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The slow part is computed once and kept in
%   % Data/demoData_ABS.mat, so the demo opens at once (Sean, 2026-12-23
%   % 5:27 AM); a changed setting or vehicle computes it again
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_ABS
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number as the figure counts it

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
roadFriction = 0.4;                  % a wet road (sliding friction)
tirePeakOverSliding = 1.15;          % the braking force's peak over its sliding force (E); 1: no peak
startSpeed = 20;                     % m/s
brakeTime = 0.5;                     % s, when the driver starts to brake
brakeRiseTime = 0.15;                % s, to press the pedal
brakeOverRoad = 1.6;                 % the braking asked for, over what the sliding road can give
steeringAngle = 0.05;                % rad, road-wheel angle, panel 3 (2.9 deg)
steerTime = 0.7;                     % s, when the steering starts, panel 3
steerRiseTime = 0.2;                 % s, to turn the wheels
obstacleDistance = 48;               % m, from the start to the stopped car's rear, panel 3
deltaT = 0.005;                      % s
secondsPerStep = 5;                  % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_controllerSubsystemABSSlipThreshold','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Anti-lock brakes (ABS): what they do to a wheel, and to the car', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleParameters = loadedVehicle.vehicleParameters;
absParameters = fcn_VD_controllerSubsystemABSSlipThreshold("defaults");

% The slow part is done once and kept in Data/demoData_ABS.mat, so the
% demo opens at once (fcn_VD_demoStoredResults). It is done again when a
% setting or the vehicle changes, or after typing demoRecompute = true
% before running this script; the menu's test does that
runsFile = fullfile('Data', 'demoData_ABS.mat');
resultSettings = struct('roadFriction', roadFriction, 'tirePeakOverSliding', tirePeakOverSliding, 'startSpeed', startSpeed, ...
	'brakeTime', brakeTime, 'brakeRiseTime', brakeRiseTime, 'brakeOverRoad', brakeOverRoad, 'steeringAngle', steeringAngle, ...
	'steerTime', steerTime, 'steerRiseTime', steerRiseTime, 'obstacleDistance', obstacleDistance, 'deltaT', deltaT, ...
	'absParameters', absParameters, 'vehicleParameters', vehicleParameters);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 5 s");
carRuns = storedResults.carRuns;
stopDistances = storedResults.stopDistances;
stopGain = storedResults.stopGain;
isCycling = storedResults.isCycling;
curveSlips = storedResults.curveSlips;
curveForces = storedResults.curveForces;
peakForce = storedResults.peakForce;
peakSlip = storedResults.peakSlip;
bodySize = storedResults.bodySize;
rearToCG = storedResults.rearToCG;
flagHits = storedResults.flagHits;
hitSpeeds = storedResults.hitSpeeds;
obstacleOutline = polyshape(obstacleDistance + [0 1 1 0]*bodySize(1), [-0.5 -0.5 0.5 0.5]*bodySize(2));

% What the drawing functions need, in one structure
sceneData = struct('CarRuns', {carRuns}, 'IsCycling', isCycling, 'CurveSlips', curveSlips, 'CurveForces', curveForces, ...
	'PeakSlip', peakSlip, 'PeakForce', peakForce, 'StopDistances', stopDistances, 'StopGain', stopGain, 'AbsParameters', absParameters, ...
	'BodySize', bodySize, 'RearToCG', rearToCG, 'ObstacleOutline', obstacleOutline, ...
	'FlagHits', flagHits, 'HitSpeeds', hitSpeeds, 'StartSpeed', startSpeed);

%% The panels: one per step of the story
if tirePeakOverSliding > 1
	tireText = sprintf('a tire whose braking force peaks at %.2f x its sliding force', tirePeakOverSliding);
else
	tireText = 'a tire with no friction peak';
end
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: a straight stop from %g m/s on a wet road (friction %.1f; %s). The driver asks for %.1f times ' ...
	'the braking the road can give. The front left wheel:'], startSpeed, roadFriction, tireText, brakeOverRoad)}, 3, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({'Panel 2: the two stops side by side, seen from above, in neighboring lanes: the same car, the same road, the same brake pedal.'}, ...
	2, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: why it matters most: a locked wheel cannot steer. The same braking, and the driver steers %.0f deg ' ...
	'to pass a stopped car.'], steeringAngle*180/pi)}, 2, secondsPerStep, drawStage(3))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_ABS', StartPanel=startPanel);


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
function results = fcn_INTERNAL_computeResults(settings)
% The four stops (without and with ABS, straight and steering), the front
% left tire's curve, and whether each car hits the stopped one
roadFriction = settings.roadFriction;
tirePeakOverSliding = settings.tirePeakOverSliding;
startSpeed = settings.startSpeed;
brakeTime = settings.brakeTime;
brakeRiseTime = settings.brakeRiseTime;
brakeOverRoad = settings.brakeOverRoad;
steeringAngle = settings.steeringAngle;
steerTime = settings.steerTime;
steerRiseTime = settings.steerRiseTime;
obstacleDistance = settings.obstacleDistance;
deltaT = settings.deltaT;
absParameters = settings.absParameters;
vehicleParameters = settings.vehicleParameters;

wheelValues = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
antiLockBrakes = struct('Function', @fcn_VD_controllerSubsystemABSSlipThreshold, 'Parameters', absParameters);
brakeCases = {[], antiLockBrakes};   % no ABS; ABS
brakeTorque = -brakeOverRoad*roadFriction*wheelValues.m*9.81*wheelValues.Re(1);   % N-m, all four wheels
endTime = 20;                        % s, long enough to stop; each run ends when the car does

% 1. A straight stop, and 2. the same braking while steering
steeringTimes = [0 brakeTime brakeTime+brakeRiseTime steerTime steerTime+steerRiseTime endTime]';
torquesAsked = brakeTorque*[0 0 1 1 1 1]';
steeringAsked = {zeros(6,1), steeringAngle*[0 0 0 0 1 1]'};
carRuns = cell(2, 2);                % (1 no ABS, 2 ABS; 1 straight, 2 steering)
stopDistances = zeros(2, 2);         % m
for ith_maneuver = 1:2
	for ith_case = 1:2
		[states, t, inputsUsed, results] = fcn_VD_dt7dofRK4([startSpeed 0 0 0 0 0], deltaT, [0 endTime], ...
			[steeringTimes steeringAsked{ith_maneuver} torquesAsked], vehicleParameters, FrictionCoefficient=roadFriction, ...
			TirePeakOverSliding=tirePeakOverSliding, BrakeSubsystem=brakeCases{ith_case}, FigNum=-1);
		thisRun = fcn_VD_statesToStruct(states, 'dt7dof', FigNum=-1);     % the states by name
		thisRun.t = t;
		thisRun.WheelTorque = -inputsUsed(:,2);                          % N-m, front left, braking positive
		thisRun.WheelSpeed = thisRun.omegaFL*wheelValues.Re(1);          % m/s, front left
		thisRun.SlipSize = -results.WheelSlips(:,1);                     % front left: 0 rolls, 1 is locked
		thisRun.BrakingForce = -sum(results.TireForcesLongitudinal, 2);  % N, all four tires
		% The front left wheel's braking force per newton of its load; the
		% load as the model has it, from the step before's deceleration
		loadTransfer = [0; -results.Acceleration(1:end-1,1)]*wheelValues.h_cg/wheelValues.L;
		wheelLoad = 0.5*wheelValues.m*(9.81*wheelValues.b/wheelValues.L + loadTransfer);
		thisRun.WheelLoad = wheelLoad;                                   % N
		thisRun.ForcePerLoad = -results.TireForcesLongitudinal(:,1)./wheelLoad;
		thisRun.LateralForce = sum(results.TireForcesLateral(:,[1 4]), 2);   % N, both front tires
		carRuns{ith_case, ith_maneuver} = thisRun;
		stopDistances(ith_case, ith_maneuver) = results.StopDistance;
	end
end
stopGain = 100*(1 - stopDistances(2,1)/stopDistances(1,1));             % percent shorter with ABS

% The front left tire's own curve, braking force per newton of load against
% slip, at its mean load while the ABS works (from the same force and
% friction equations as the run)
absRun = carRuns{2,1};
isCycling = absRun.t > brakeTime + 0.5 & absRun.U > absParameters.MinimumSpeed + 1;   % the ABS at work, the load settled
curveLoad = mean(absRun.WheelLoad(isCycling));                           % N
[staticRatio, speedScale, velocityExponent] = fcn_VD_tireBrushStaticRatio( ...
	wheelValues.Cx(1)/(roadFriction*0.5*wheelValues.m*9.81*wheelValues.b/wheelValues.L), tirePeakOverSliding);
curveSlips = (0:0.001:0.99)';
curveForces = zeros(size(curveSlips));
for ith_slip = 1:numel(curveSlips)
	frictionHere = roadFriction*(1 + (staticRatio - 1)*exp(-(curveSlips(ith_slip)/speedScale)^velocityExponent));
	pairForces = fcn_VD_tireBrushForces([0; 0], -curveSlips(ith_slip)*[1; 1], curveLoad*[1; 1], frictionHere*[1; 1], ...
		struct('Ca', wheelValues.Ca(1)*[1; 1], 'Cx', wheelValues.Cx(1)*[1; 1]));
	curveForces(ith_slip) = -pairForces(1,1)/curveLoad;
end
[peakForce, peakIndex] = max(curveForces);
peakSlip = curveSlips(peakIndex);

% The stopped car on the road ahead: does each car touch it? Each car is a
% rectangle; the obstacle is the same car, in the lane's middle
bodySize = [vehicleParameters.DistancesWheelbase + vehicleParameters.DistancesFrontOverhang + vehicleParameters.DistancesRearOverhang, ...
	vehicleParameters.DistancesWidth];                                    % m, [length width]
rearToCG = vehicleParameters.DistancesCGFromRearAxle + vehicleParameters.DistancesRearOverhang;
obstacleOutline = polyshape(obstacleDistance + [0 1 1 0]*bodySize(1), [-0.5 -0.5 0.5 0.5]*bodySize(2));
flagHits = false(1, 2);
hitSpeeds = nan(1, 2);                                                   % m/s
for ith_case = 1:2
	thisRun = carRuns{ith_case, 2};
	for ith_time = 1:4:numel(thisRun.t)
		if overlaps(obstacleOutline, fcn_INTERNAL_carOutline(thisRun, ith_time, bodySize, rearToCG))
			flagHits(ith_case) = true;
			hitSpeeds(ith_case) = thisRun.U(ith_time);
			break
		end
	end
end

% What the panels need
results = struct;
results.carRuns = carRuns;
results.stopDistances = stopDistances;
results.stopGain = stopGain;
results.isCycling = isCycling;
results.curveSlips = curveSlips;
results.curveForces = curveForces;
results.peakForce = peakForce;
results.peakSlip = peakSlip;
results.bodySize = bodySize;
results.rearToCG = rearToCG;
results.flagHits = flagHits;
results.hitSpeeds = hitSpeeds;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_carOutline
function outline = fcn_INTERNAL_carOutline(run, row, bodySize, rearToCG)
% The car's body as a rectangle on the road, at one time of a run
corners = [-rearToCG + [0 1 1 0]'*bodySize(1), [-0.5 -0.5 0.5 0.5]'*bodySize(2)];
heading = run.Phi(row);
corners = corners*[cos(heading) sin(heading); -sin(heading) cos(heading)] + [run.X(row) run.Y(row)];
outline = polyshape(corners(:,1), corners(:,2));
end % Ends fcn_INTERNAL_carOutline

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel, from scratch: 1 one wheel (no ABS, then ABS, then its
% force against its slip); 2 the two straight stops side by side; 3 the car
% passing an obstacle (no ABS, then ABS too)
if stage == 1 && stepIndex == 3
	stepLines = fcn_INTERNAL_drawSlipForce(demoAxes, sceneData);
elseif stage == 1
	stepLines = fcn_INTERNAL_drawWheel(demoAxes, sceneData, stepIndex);
elseif stage == 2
	stepLines = fcn_INTERNAL_drawStops(demoAxes, sceneData, stepIndex);
else
	stepLines = fcn_INTERNAL_drawTurn(demoAxes, sceneData, stepIndex);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawWheel
function stepLines = fcn_INTERNAL_drawWheel(demoAxes, sceneData, stepIndex)
% Panel 1: one front wheel's torque, speed and slip against time, and the
% car's speed against distance (both cases, to compare the stops)
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 2);
caseColors = fcn_INTERNAL_caseColors();
names = {'no ABS', 'with ABS'};
runs = sceneData.CarRuns(:,1);
thisRun = runs{stepIndex};
thisColor = caseColors(stepIndex,:);
largestTime = max(runs{1}.t(end), runs{2}.t(end));
gray = [0.70 0.70 0.70];
plot(tiles(1), runs{1}.t, runs{1}.WheelTorque, '-', 'LineWidth', 5, 'Color', gray, 'DisplayName', 'asked for');
plot(tiles(1), thisRun.t, thisRun.WheelTorque, '-', 'LineWidth', 1.5, 'Color', thisColor, 'DisplayName', ['on the wheel, ' names{stepIndex}]);
plot(tiles(2), thisRun.t, thisRun.U, '-', 'LineWidth', 5, 'Color', gray, 'DisplayName', 'the car');
plot(tiles(2), thisRun.t, thisRun.WheelSpeed, '-', 'LineWidth', 1.5, 'Color', thisColor, 'DisplayName', ['the wheel, ' names{stepIndex}]);
plot(tiles(3), thisRun.t, thisRun.SlipSize, '-', 'LineWidth', 1.5, 'Color', thisColor);
for ith_case = 1:stepIndex
	plot(tiles(4), runs{ith_case}.X, runs{ith_case}.U, '-', 'LineWidth', 2, 'Color', caseColors(ith_case,:), 'DisplayName', names{ith_case});
end
set(tiles(1), 'XLim', [0 largestTime], 'YLim', [0 1.45*max(runs{1}.WheelTorque)]);
set(tiles(2), 'XLim', [0 largestTime], 'YLim', [0 1.45*sceneData.StartSpeed]);
set(tiles(3), 'XLim', [0 largestTime], 'YLim', [0 1.05]);
set(tiles(4), 'XLim', [0 1.05*max([runs{1}.X(end) runs{2}.X(end)])], 'YLim', [0 1.15*sceneData.StartSpeed]);
xLabels = {'Time [s]', 'Time [s]', 'Time [s]', 'Distance [m]'};
yLabels = {'Brake torque [N-m]', 'Speed [m/s]', 'Slip (1: locked)', 'Car''s speed [m/s]'};
titles = {'Brake torque on the wheel', 'Wheel and car speed', 'Wheel slip', 'The stop'};
for ith_tile = 1:4
	xlabel(tiles(ith_tile), xLabels{ith_tile}, 'Interpreter', 'none');
	ylabel(tiles(ith_tile), yLabels{ith_tile}, 'Interpreter', 'none');
	title(tiles(ith_tile), titles{ith_tile}, 'Interpreter', 'none', 'FontSize', 9);
end
legend(tiles(1), 'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 7);
legend(tiles(2), 'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 7);
legend(tiles(4), 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 7);
if stepIndex == 1
	lockTime = thisRun.t(find(thisRun.SlipSize > 0.98, 1));
	stepLines = {sprintf('No ABS: %.1f s into the run the wheel is locked, and the car slides to a stop after %.1f m.', ...
		lockTime, sceneData.StopDistances(1,1))};
else
	if sceneData.StopGain > 0.5
		gainText = sprintf('%.0f%% shorter', sceneData.StopGain);
	else
		gainText = 'no shorter: this tire has no peak to use';
	end
	stepLines = {sprintf(['ABS cuts the torque when the slip passes %.2f, holds it, and restores it below %.2f: the wheel keeps rolling ' ...
		'(below %g m/s ABS lets go, so the car can stop). It stops after %.1f m, %s.'], sceneData.AbsParameters.CutSlip, sceneData.AbsParameters.RestoreSlip, sceneData.AbsParameters.MinimumSpeed, sceneData.StopDistances(2,1), gainText)};
end
end % Ends fcn_INTERNAL_drawWheel

%% fcn_INTERNAL_caseColors
function caseColors = fcn_INTERNAL_caseColors()
% One color per case, the same on every panel: no ABS black, with ABS blue
% (red is kept for the stopped car)
caseColors = [0 0 0; 0 0.40 0.85];
end % Ends fcn_INTERNAL_caseColors

%% fcn_INTERNAL_drawSlipForce
function stepLines = fcn_INTERNAL_drawSlipForce(demoAxes, sceneData)
% Panel 1, step 3: the front left wheel's braking force per newton of load
% against its slip, on the tire's own curve. Left: the whole range, with
% the locked wheel. Right: the part the ABS works in
tiles = fcn_INTERNAL_makeTiles(demoAxes, 1, 2);
caseColors = fcn_INTERNAL_caseColors();
gray = [0.70 0.70 0.70];
absRun = sceneData.CarRuns{2,1};
lockedRun = sceneData.CarRuns{1,1};
usedSlips = absRun.SlipSize(sceneData.IsCycling);
usedForces = absRun.ForcePerLoad(sceneData.IsCycling);
isLocked = lockedRun.SlipSize > 0.98 & lockedRun.U > 3;
for ith_tile = 1:2
	plot(tiles(ith_tile), sceneData.CurveSlips, sceneData.CurveForces, '-', 'LineWidth', 6, 'Color', gray, 'DisplayName', 'what the tire can give');
	plot(tiles(ith_tile), usedSlips, usedForces, '.', 'MarkerSize', 7, 'Color', caseColors(2,:), 'DisplayName', 'used, with ABS');
	plot(tiles(ith_tile), mean(lockedRun.SlipSize(isLocked)), mean(lockedRun.ForcePerLoad(isLocked)), 'o', 'MarkerSize', 9, ...
		'MarkerFaceColor', caseColors(1,:), 'MarkerEdgeColor', caseColors(1,:), 'DisplayName', 'used, no ABS (locked)');
	plot(tiles(ith_tile), sceneData.PeakSlip, sceneData.PeakForce, 'p', 'MarkerSize', 14, 'MarkerFaceColor', [1 0.8 0], 'MarkerEdgeColor', 'k', 'DisplayName', 'the peak');
	xlabel(tiles(ith_tile), 'Slip (0: rolling freely, 1: locked)', 'Interpreter', 'none');
	ylabel(tiles(ith_tile), 'Braking force / load on the wheel', 'Interpreter', 'none');
end
zoomSlip = 1.25*max(usedSlips);
xlim(tiles(1), [0 1.02]); ylim(tiles(1), [0 1.15*sceneData.PeakForce]);
xlim(tiles(2), [0 zoomSlip]); ylim(tiles(2), sceneData.PeakForce*[0.70 1.06]);
thresholds = [sceneData.AbsParameters.RestoreSlip sceneData.AbsParameters.CutSlip];
thresholdNames = {'restore below', 'cut above'};
for ith_threshold = 1:2
	xline(tiles(2), thresholds(ith_threshold), '-', sprintf('%s %.2f', thresholdNames{ith_threshold}, thresholds(ith_threshold)), 'Color', [0.35 0.35 0.35], ...
		'LineWidth', 1, 'FontSize', 8, 'LabelVerticalAlignment', 'bottom', 'LabelOrientation', 'aligned', 'HandleVisibility', 'off');
end
title(tiles(1), 'The whole range of slip', 'Interpreter', 'none', 'FontSize', 9);
title(tiles(2), 'Where the ABS works (zoomed in)', 'Interpreter', 'none', 'FontSize', 9);
legend(tiles(1), 'Location', 'south', 'Interpreter', 'none', 'FontSize', 8);
stepLines = {sprintf(['The force the tire gives against its slip. A locked wheel sits at the far right, at the sliding force. ABS runs back and ' ...
	'forth over the peak (slip %.2f), between %.2f and %.2f, and gets %.0f%% of the peak force on average.'], sceneData.PeakSlip, ...
	min(usedSlips), max(usedSlips), 100*mean(usedForces)/sceneData.PeakForce)};
end % Ends fcn_INTERNAL_drawSlipForce

%% fcn_INTERNAL_drawStops
function stepLines = fcn_INTERNAL_drawStops(demoAxes, sceneData, stepIndex)
% Panel 2: the two straight stops from above, each in its own lane, the
% cars every 0.5 s and where they stop; below, the four tires' braking force
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
caseColors = fcn_INTERNAL_caseColors();
names = {'no ABS', 'with ABS'};
laneWidth = 3.66;                    % m
laneCenters = laneWidth*[-0.5 0.5];  % m: no ABS in the right lane, ABS in the left
runs = sceneData.CarRuns(:,1);
farthest = max([runs{1}.X; runs{2}.X]) + sceneData.BodySize(1);
for ith_line = -1:1
	plot(tiles(1), [-5 farthest + 5], ith_line*laneWidth*[1 1], '-', 'LineWidth', 1.5, 'Color', [0.75 0.75 0.75], 'HandleVisibility', 'off');
end
for ith_case = 1:stepIndex
	thisRun = runs{ith_case};
	thisRun.Y = thisRun.Y + laneCenters(ith_case);
	plot(tiles(1), thisRun.X, thisRun.Y, '-', 'LineWidth', 2, 'Color', caseColors(ith_case,:), 'HandleVisibility', 'off');
	fcn_INTERNAL_drawCars(tiles(1), thisRun, sceneData, caseColors(ith_case,:));
	plot(tiles(2), thisRun.t, thisRun.BrakingForce, '-', 'LineWidth', 1.5, 'Color', caseColors(ith_case,:), 'DisplayName', names{ith_case});
end
axis(tiles(1), 'equal');
xlim(tiles(1), [-5 farthest + 5]);
ylim(tiles(1), 1.15*laneWidth*[-1 1]);
set(tiles(1), 'YTick', laneCenters, 'YTickLabel', names);   % each lane by its car
xlim(tiles(2), [0 max(runs{1}.t(end), runs{2}.t(end))]);
ylim(tiles(2), [0 1.3*max([runs{1}.BrakingForce; runs{2}.BrakingForce])]);
xlabel(tiles(1), 'X [m]', 'Interpreter', 'none');
xlabel(tiles(2), 'Time [s]', 'Interpreter', 'none'); ylabel(tiles(2), 'Force [N]', 'Interpreter', 'none');
title(tiles(1), 'From above (true scale), the cars every 0.5 s', 'Interpreter', 'none', 'FontSize', 9);
title(tiles(2), 'Braking force of the four tires', 'Interpreter', 'none', 'FontSize', 9);
legend(tiles(2), 'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 7);
if stepIndex == 1
	stepLines = {sprintf('No ABS: the wheels lock and slide. The car stops after %.1f m.', sceneData.StopDistances(1,1))};
else
	stepLines = {sprintf('With ABS: the car stops after %.1f m, %.1f m shorter, since the rolling tires brake harder than sliding ones.', ...
		sceneData.StopDistances(2,1), sceneData.StopDistances(1,1) - sceneData.StopDistances(2,1))};
	if sceneData.StopGain <= 0.5
		stepLines = {sprintf('With ABS: the car stops after %.1f m, no shorter: this tire has no friction peak to use.', sceneData.StopDistances(2,1))};
	end
end
end % Ends fcn_INTERNAL_drawStops

%% fcn_INTERNAL_drawCars
function fcn_INTERNAL_drawCars(roadAxes, run, sceneData, color)
% The car's body every 0.5 s of a run, and, darkest, where it stops
rowsPerOutline = round(0.5/(run.t(2) - run.t(1)));
for row = unique([1:rowsPerOutline:numel(run.t) numel(run.t)])
	faceAlpha = 0.08 + 0.45*(row == numel(run.t));
	plot(roadAxes, fcn_INTERNAL_carOutline(run, row, sceneData.BodySize, sceneData.RearToCG), 'FaceColor', color, ...
		'FaceAlpha', faceAlpha, 'EdgeColor', color, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_drawCars

%% fcn_INTERNAL_drawTurn
function stepLines = fcn_INTERNAL_drawTurn(demoAxes, sceneData, stepIndex)
% Panel 3: the road from above, the cars every 0.5 s and where they stop;
% below, the sideways force of the two front tires
tiles = fcn_INTERNAL_makeTiles(demoAxes, 2, 1);
caseColors = fcn_INTERNAL_caseColors();
names = {'no ABS', 'with ABS'};
runs = sceneData.CarRuns(:,2);
plot(tiles(1), sceneData.ObstacleOutline, 'FaceColor', [0.90 0.05 0.05], 'FaceAlpha', 0.95, 'DisplayName', 'stopped car');
for ith_case = 1:stepIndex
	thisRun = runs{ith_case};
	plot(tiles(1), thisRun.X, thisRun.Y, '-', 'LineWidth', 2, 'Color', caseColors(ith_case,:), 'DisplayName', names{ith_case});
	fcn_INTERNAL_drawCars(tiles(1), thisRun, sceneData, caseColors(ith_case,:));
	plot(tiles(2), thisRun.t, thisRun.LateralForce, '-', 'LineWidth', 1.5, 'Color', caseColors(ith_case,:), 'DisplayName', names{ith_case});
end
axis(tiles(1), 'equal');
xlim(tiles(1), [-4 1.05*max([runs{1}.X; runs{2}.X]) + 4]);
allForces = [runs{1}.LateralForce; runs{2}.LateralForce];
xlim(tiles(2), [0 max(runs{1}.t(end), runs{2}.t(end))]);
ylim(tiles(2), [min(0, 1.1*min(allForces)) 1.25*max(allForces)]);
xlabel(tiles(1), 'X [m]', 'Interpreter', 'none'); ylabel(tiles(1), 'Y [m]', 'Interpreter', 'none');
xlabel(tiles(2), 'Time [s]', 'Interpreter', 'none'); ylabel(tiles(2), 'Force [N]', 'Interpreter', 'none');
title(tiles(1), 'From above (true scale), the car every 0.5 s', 'Interpreter', 'none', 'FontSize', 9);
title(tiles(2), 'Sideways force of the two front tires', 'Interpreter', 'none', 'FontSize', 9);
legend(tiles(1), 'Location', 'northwest', 'Interpreter', 'none', 'FontSize', 7);
legend(tiles(2), 'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 7);
endText = cell(1, 2);
for ith_case = 1:2
	if sceneData.FlagHits(ith_case)
		endText{ith_case} = sprintf('hits the stopped car at %.0f m/s (drawn as if it slid on)', sceneData.HitSpeeds(ith_case));
	else
		endText{ith_case} = 'passes the stopped car';
	end
end
if stepIndex == 1
	stepLines = {sprintf('No ABS: the front wheels are turned but locked. They make almost no sideways force; the car goes straight and %s.', endText{1})};
else
	stepLines = {sprintf('With ABS: the rolling wheels keep their sideways force; the car turns and %s.', endText{2})};
end
end % Ends fcn_INTERNAL_drawTurn

%% fcn_INTERNAL_makeTiles
function tiles = fcn_INTERNAL_makeTiles(demoAxes, numberOfRows, numberOfColumns)
% Axes in rows and columns in the place of the navigator's axes, which
% deletes every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn). Numbered along the rows.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
rowGap = 0.20*plotBox(4)*(numberOfRows > 1);
columnGap = 0.13*(numberOfColumns > 1);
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
