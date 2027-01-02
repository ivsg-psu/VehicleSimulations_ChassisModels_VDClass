%% script_demo_VD_dt14dofSuspension
% Demo: the four-wheel car on its suspension, dt14dof: 14 degrees of freedom,
% order 21, or 24 if its body-fixed velocities are also integrated to its global
% position and heading. Panel 1: its motions. Panel 2: a bump
% under the right side, first in front, then in the rear. Panel 3: roads that
% heave, roll or pitch the body, or only work the springs (warp). Panel 4: rough
% ground. Panel 5: steering to the right, to the left, then side to side: does a
% wheel lift? Panel 6: the same steering with the center of mass much higher.
% Panel 7: the main points. All animations play in real time.
%
% It follows script_demo_VD_halfCarPitch and script_demo_VD_halfCarRoll, the same
% car seen from one side at a time (W156, Q429, D346): the motion comes from
% fcn_VD_dt14dofRK4. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_dt14dofSuspension.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_dt14dofSuspension
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_dt14dofSuspension
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, small motions in cm, angles in degrees
% (deg), forces in kN and accelerations in g (9.81 m/s^2).
%
% This script was written on 2026_12_30 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_dt14dofSuspension
%   % * First write (W156, Q429)
%   % * Panels 5 and 6: steering is drawn 6 times larger, now also from the front,
%   %   where a steered wheel shows its rim. Panel 7 states only what the panels
%   %   show (T033, D351)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_dt14dofSuspension
%   % * The bump plays three times, not four; the still panel stays 3 s, not 16 (L044)
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
bumpHeight = 0.08;                   % m, panel 2: a bump under the right wheels
bumpLength = 1;                      % m
bumpStation = 8;                     % m, where it begins
bumpSpeed = 5;                       % m/s, panel 2
waveAmplitude = 0.02;                % m, panel 3: from the middle to the top of a wave
waveFrequency = 1.6;                 % Hz, panel 3: how often a wave passes under each wheel
numWavesShown = 8;                   % panel 3: how many waves the plots show
roughHeight = 0.03;                  % m RMS, panel 4: how rough the ground is
roughSpeed = 8;                      % m/s, panel 4
roughTime = 8;                       % s, panel 4
steerSpeed = 20;                     % m/s, panels 5 and 6
steerConstant = 2;                   % deg at the front wheels, panels 5 and 6: to the right, then to the left
steerLargest = 8;                    % deg, how far the steering from side to side grows
steerFrequency = 0.5;                % Hz, of that steering
tallHeight = 1.10;                   % m, panel 6: height of the center of mass, twice the Prius' 0.54. At 1.0 the lift is too small to see
friction = 0.75;                     % dry asphalt (fcn_VD_roadFrictionCoefficient)
motionDrawGain = 2;                  % panels 1 to 4: heights and angles are drawn this many times larger, the road too. Panels 5 and 6: true size, but for the steering
steerDrawGain = 6;                   % panels 5 and 6: steering angles are drawn this many times larger, from the front and from above
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 3;                 % s, how long the still panel 7 shows while playing; to read on, pause (L044)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt14dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: A four-wheel car on its suspension, with 14 degrees of freedom', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_dt14dofSuspension.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_dt14dofSuspension.mat');
resultSettings = struct('vehicleParameters', prius, 'friction', friction, 'bumpHeight', bumpHeight, 'bumpLength', bumpLength, 'bumpStation', bumpStation, ...
	'bumpSpeed', bumpSpeed, 'waveAmplitude', waveAmplitude, 'waveFrequency', waveFrequency, 'numWavesShown', numWavesShown, ...
	'roughHeight', roughHeight, 'roughSpeed', roughSpeed, 'roughTime', roughTime, 'steerSpeed', steerSpeed, 'steerConstant', steerConstant, ...
	'steerLargest', steerLargest, 'steerFrequency', steerFrequency, 'tallHeight', tallHeight);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 1 min");
bumpRun = storedResults.BumpRun;               % panel 2
waveRuns = storedResults.WaveRuns;             % panel 3: heave, roll, pitch, warp
roughRun = storedResults.RoughRun;             % panel 4
steerRuns = storedResults.SteerRuns;           % panel 5: the Prius; panel 6: also the tall car

% The numbers the texts give
suspensionShortest = -100*min(bumpRun.SpringElongations(:,[4 3]));                    % cm, front right, rear right
bumpDelay = prius.DistancesWheelbase/bumpSpeed;                                       % s, from front to rear
waveSizes = vertcat(waveRuns.Sizes);                                                  % cm at the corners: [heave roll pitch spring], one row per road
roughLoads = roughRun.TireForces/1000;                                                % kN
isSteady = steerRuns(1).Times > 3.5 & steerRuns(1).Times < 4;                         % the end of the turn to the right
steadyRoll = 180/pi*mean(abs(steerRuns(1).States(isSteady,13)));                      % deg
steadySideways = mean(abs(steerRuns(1).Acceleration(isSteady,2)))/9.81;               % g
smallestLoads = arrayfun(@(run) min(run.TireForces, [], 'all')/1000, steerRuns);      % kN
largestRolls = arrayfun(@(run) 180/pi*max(abs(run.States(:,13))), steerRuns);         % deg
liftHeight = 100*max(steerRuns(2).AirGaps, [], 'all');                                % cm, tall car
flagTallLifts = any(steerRuns(2).TireForces(:) <= 0);

% Which samples the animations show, in real time
frameEvery = @(run, first, last) find(run.Times >= first, 1):round(secondsPerFrame/(run.Times(2) - run.Times(1))):find(run.Times <= last + 1E-9, 1, 'last');
bumpArrival = (bumpStation - prius.DistancesWheelbase + prius.DistancesCGFromRearAxle)/bumpSpeed;                    % s, front wheels
bumpFrames = repmat(frameEvery(bumpRun, bumpArrival - 0.4, bumpArrival + 2.4), 1, 3);
waveFrames = repmat(frameEvery(waveRuns(1), 0, Inf), 1, 3);
roughFrames = frameEvery(roughRun, 0, Inf);
steerFrames = frameEvery(steerRuns(1), 0, Inf);

% What the drawings need
colors = fcn_INTERNAL_colors;
[bumpRoad, waveRoads, waveSpeeds, roughRoad] = fcn_INTERNAL_roads(resultSettings);
scene = struct('Vehicle', prius, 'Gain', motionDrawGain, 'SteerGain', steerDrawGain);
middleScene = scene;
middleScene.Vehicle.DistancesCGFromRearAxle = prius.DistancesWheelbase/2;             % panel 3's car
trueScene = scene;
trueScene.Gain = 1;
tallScene = trueScene;
tallScene.Vehicle.DistancesCGAboveGround = tallHeight;
[shownStates, shownGroups, shownNames] = fcn_INTERNAL_shownMotions(secondsPerFrame);

if flagTallLifts
	tallText = sprintf('Now its inner wheels lift, by up to %.0f cm, as the steering reverses.', liftHeight);
else
	tallText = 'Its wheels stay on the ground here too.';
end
if any(roughRun.TireForces(:) <= 0)
	roughText = 'At 0 kN a tire is in the air.';
else
	roughText = 'None reaches 0 kN, so every tire stays on the ground.';
end

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: the model in every panel is a car with 14 DEGREES OF FREEDOM. Along the ground 3 and the spin of each wheel 4, as in dt7dof. ' ...
	'New: the body heaves, rolls and pitches, 3, and each wheel moves up and down, 4. Motion is drawn %g times larger.'], motionDrawGain)}, ...
	size(shownStates,1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawMotions(demoAxes, scene, shownStates, shownGroups, shownNames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: a bump under the right wheels, %g cm high, at %g m/s. The front spring is pressed first, by %.1f cm, and %.2f s later the rear one, by %.1f cm. ' ...
	'The body heaves, rolls and pitches with both.'], 100*bumpHeight, bumpSpeed, suspensionShortest(1), bumpDelay, suspensionShortest(2))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawBump(demoAxes, scene, bumpRoad, bumpRun, bumpStation, bumpLength, bumpFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({['Panel 3: four roads, four ways to move, on a car with its center of mass midway between the axles. All wheels alike: only heave. Left against right: only roll. ' ...
	'Front against rear: only pitch. Diagonals against each other, WARP: the body stands still, and only the springs work. No half-car has this one.']}, ...
	numel(waveFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawWaves(demoAxes, middleScene, waveRoads, waveRuns, waveFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: on rough ground at %g m/s, every wheel meets another height, and the body does everything at once. ' ...
	'The loads on the tires swing between %.1f kN and %.1f kN. %s'], roughSpeed, min(roughLoads, [], 'all'), max(roughLoads, [], 'all'), roughText)}, ...
	numel(roughFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawRough(demoAxes, scene, roughRoad, roughRun, roughFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: steering on a flat road at %g m/s, seen from the front: right, left, then from side to side, more and more. The steady turns (%.1f g) lean the car %.1f degrees, the last swings %.1f degrees. ' ...
	'Does a wheel lift? No: the lightest tire still carries %.1f kN.'], steerSpeed, steadySideways, steadyRoll, largestRolls(1), smallestLoads(1))}, ...
	numel(steerFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawSteering(demoAxes, trueScene, steerRuns(1), steerFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf('Panel 6: the same steering, and beside it the same car with its center of mass at %.2f m instead of %.2f m, to see what a lift looks like. %s', ...
	tallHeight, prius.DistancesCGAboveGround, tallText)}, ...
	numel(steerFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawTall(demoAxes, {trueScene, tallScene}, steerRuns, steerFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({'Panel 7 (summary): what the panels showed.'}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, resultSettings, waveSizes, smallestLoads, largestRolls, liftHeight))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_dt14dofSuspension', StartPanel=startPanel, FigureSize=[900 860]);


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

%% fcn_INTERNAL_roads
function [bumpRoad, waveRoads, waveSpeeds, roughRoad] = fcn_INTERNAL_roads(settings)
% The roads of panels 2 to 4: grids of heights, one row per line across the road.
% All go straight along X, so station and transverse are X and Y
makeRoad = @(stations, transverse, heights) struct('Type', 'stGrid', 'ReferencePath', [0 0; stations(end) 0], ...
	'Stations', stations, 'Transverse', transverse, 'Heights', heights);
twoSides = [-4 -0.3 0.3 4];                                   % right side, right side, left side, left side

% Panel 2: a round bump at the right
across = linspace(0, 1, 41);
bump = [0, settings.bumpHeight/2*(1 - cos(2*pi*across)), 0];
bumpRoad = makeRoad([0, settings.bumpStation + settings.bumpLength*across, settings.bumpStation + 200], twoSides, [1; 1; 0; 0]*bump);

% Panel 3: waves. Heave and roll: one wave from axle to axle, so front and rear
% go up together; pitch and warp: half a wave, so they are opposite. In roll and
% warp, left and right are opposite too
wheelbase = settings.vehicleParameters.DistancesWheelbase;
waveLengths = [wheelbase wheelbase 2*wheelbase 2*wheelbase];
leftSigns = [1 -1 1 -1];
waveSpeeds = waveLengths*settings.waveFrequency;
for ith_road = 4:-1:1
	stations = 0:waveLengths(ith_road)/100:30*waveLengths(ith_road);
	wave = settings.waveAmplitude*sin(2*pi*stations/waveLengths(ith_road));
	waveRoads(ith_road) = makeRoad(stations, twoSides, [1; 1; leftSigns(ith_road)*[1; 1]]*wave);
end

% Panel 4: rough ground, without a pattern
roughRoad = fcn_VD_fillStandardRoadSurface('offRoad', FeatureHeight=settings.roughHeight, ReferencePath=[0 0; 150 0]);
end % Ends fcn_INTERNAL_roads

%% fcn_INTERNAL_computeResults
function storedResults = fcn_INTERNAL_computeResults(settings)
% Every run of the demo, from the settings alone
[bumpRoad, waveRoads, waveSpeeds, roughRoad] = fcn_INTERNAL_roads(settings);
prius = fcn_VD_dt14dofParameters(settings.vehicleParameters);
straight = [0 0 0; 1000 0 0];                                 % [t steering torque]

% Panel 2
storedResults.BumpRun = fcn_INTERNAL_drive(prius, bumpRoad, [0 0], settings.bumpSpeed, straight, 0.01, settings.bumpStation/settings.bumpSpeed + 2.5, settings.friction);

% Panel 3, on a car with its center of mass midway between the axles. The first
% waves, in which the start dies out, are cut off
vehicle = fcn_VD_brushModelParameters(settings.vehicleParameters, Model="dt7dof");
vehicle.a = vehicle.L/2;
vehicle.b = vehicle.L/2;
middleCar = fcn_VD_dt14dofParameters(vehicle);
timeBefore = 8/settings.waveFrequency;
halfTrack = vehicle.d/2;
for ith_road = 4:-1:1
	run = fcn_INTERNAL_drive(middleCar, waveRoads(ith_road), [vehicle.L 0], waveSpeeds(ith_road), straight, 0.02, ...
		timeBefore + settings.numWavesShown/settings.waveFrequency, settings.friction);
	isShown = run.Times >= timeBefore - 1E-9;
	for perTimeName = string(fieldnames(run))'
		run.(perTimeName) = run.(perTimeName)(isShown,:);
	end
	run.Times = run.Times - run.Times(1);
	% How far each motion moves the body at a corner, and the spring there, cm
	run.CornerMotions = 100*[run.States(:,11), halfTrack*run.States(:,13), vehicle.L/2*run.States(:,15), run.SpringElongations(:,4)];
	run.Sizes = (max(run.CornerMotions) - min(run.CornerMotions))/2;
	storedResults.WaveRuns(ith_road) = run;
end

% Panel 4: in the middle of the ground's patch
patchStart = 85;                                              % m: a little before the standard road's patch, which begins at 90 m
laneMiddle = -1.5*3.6576;                                     % m: the middle of that road's right lane
storedResults.RoughRun = fcn_INTERNAL_drive(prius, roughRoad, [patchStart, laneMiddle], settings.roughSpeed, straight, 0.02, settings.roughTime, settings.friction);

% Panels 5 and 6: right, left, then from side to side
largest = settings.steerLargest;
constant = settings.steerConstant;
swingTimes = (0:0.02:9)';
swing = min(swingTimes/8, 1)*largest.*sin(2*pi*settings.steerFrequency*swingTimes);
steering = [[0; 0.5; 1; 4; 5; 8; 8.5], [0; 0; -constant; -constant; constant; constant; 0]; 9 + swingTimes, swing];       % [s deg]
steering = [steering(:,1), pi/180*steering(:,2), zeros(size(steering,1), 1)];
tallVehicle = fcn_VD_brushModelParameters(settings.vehicleParameters, Model="dt7dof");
tallVehicle.h_cg = settings.tallHeight;
steerCars = [prius, fcn_VD_dt14dofParameters(tallVehicle)];
for ith_car = 2:-1:1
	storedResults.SteerRuns(ith_car) = fcn_INTERNAL_drive(steerCars(ith_car), [], [0 0], settings.steerSpeed, steering, 0.02, steering(end,1), settings.friction);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(car, road, startPlace, speed, steering, deltaT, endTime, friction)
% One drive at a steady speed; keeps what the drawings need, one row per time.
% AirGaps: how far each tire is above the road, m, 0 when it touches
if ~isempty(road), road.Friction = []; end
[run.States, run.Times, inputsUsed, results] = fcn_VD_dt14dofRK4([startPlace 0 speed 0 0], deltaT, [0 endTime], steering, car, ...
	RoadSurface=road, SpeedToHold=speed, FrictionCoefficient=friction, FigNum=-1);
run.Steering = inputsUsed(:,1);
run.RoadHeights = results.RoadHeights;
run.SpringElongations = results.SpringElongations;
run.TireForces = results.TireForces;
run.Acceleration = results.Acceleration;
run.AirGaps = max(run.States(:,17:2:23) - run.RoadHeights - car.Corners.TireRestCompressions', 0);
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_shownMotions
function [states, groups, names] = fcn_INTERNAL_shownMotions(secondsPerFrame)
% Panel 1's motions, a second each, as rows of states, with the group each frame
% belongs to and its name. The spin of the wheels is an angle here (columns 7 to
% 10), not a speed: a drawing needs the angle
time = (secondsPerFrame:secondsPerFrame:1)';
upAndDown = sin(2*pi*time);
upOnly = (1 - cos(2*pi*time))/2;
list = { ...                                                  % state's column, motion, group, name
	1, 0.5*upAndDown, 1, 'forward'; 2, 0.4*upAndDown, 1, 'sideways'; 3, 12*pi/180*upAndDown, 1, 'yaw'; ...
	11, 0.06*upAndDown, 2, 'heave'; 13, 3*pi/180*upAndDown, 2, 'roll'; 15, 2*pi/180*upAndDown, 2, 'pitch'; ...
	17, 0.06*upOnly, 3, 'front left wheel'; 19, 0.06*upOnly, 3, 'rear left wheel'; 21, 0.06*upOnly, 3, 'rear right wheel'; 23, 0.06*upOnly, 3, 'front right wheel'; ...
	7:10, 2*pi*time, 4, 'the spin of each wheel'};
numFrames = numel(time);
states = zeros(size(list,1)*numFrames, 24);
groups = zeros(size(states,1), 1);
names = cell(size(states,1), 1);
for ith_motion = 1:size(list,1)
	rows = (ith_motion - 1)*numFrames + (1:numFrames);
	states(rows, list{ith_motion,1}) = repmat(list{ith_motion,2}, 1, numel(list{ith_motion,1}));
	groups(rows) = list{ith_motion,3};
	names(rows) = list(ith_motion,4);
end
states = repmat(states, 2, 1);
groups = repmat(groups, 2, 1);
names = repmat(names, 2, 1);
end % Ends fcn_INTERNAL_shownMotions

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads. Every panel moves what it
% drew at its first step (InPlace), so the animations keep real time
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.InPlace = true;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawMotions
function stepLines = fcn_INTERNAL_drawMotions(demoAxes, scene, shownStates, shownGroups, shownNames, stepIndex)
% Panel 1, one frame: the car from its side, from the rear and from above, in one
% of its motions, and the four groups they belong to
stepLines = {};
colors = fcn_INTERNAL_colors;
states = shownStates(stepIndex,:);
held = getappdata(demoAxes, 'demoPanels_held');
groupColors = [0.10 0.45 0.25; colors.Heave; colors.FrontRight; 0.45 0.45 0.45];
if isempty(held)
	[sideAxes, rearAxes, aboveAxes, listAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.60 0.17 0.17 -0.10], [0.40 0.38 0.38 0.21]);
	fcn_INTERNAL_shareWidth(rearAxes, aboveAxes);
	held.Side = fcn_INTERNAL_drawSideView(sideAxes, scene);
	held.Rear = fcn_INTERNAL_drawEndView(rearAxes, scene, "rear");
	held.Above = fcn_INTERNAL_drawAboveView(aboveAxes, scene, pi/2);
	set([sideAxes rearAxes aboveAxes], 'XTick', [], 'YTick', []);
	title(sideAxes, 'from its right side', 'FontSize', 10);
	title(rearAxes, 'from the rear', 'FontSize', 10);
	title(aboveAxes, 'from above', 'FontSize', 10);
	set(listAxes, 'Visible', 'off', 'XLim', [0 4], 'YLim', [0 1]);
	held.MotionName = text(listAxes, 2, 2.2, '', 'HorizontalAlignment', 'center', 'FontSize', 15, 'FontWeight', 'bold');   % between the two lower drawings
	names = {{'3', 'ALONG THE GROUND', 'forward, sideways, yaw'}, {'3', 'BODY', 'heave, roll, pitch'}, {'4', 'WHEELS', 'up and down'}, {'4', 'WHEELS', 'spinning'}};
	for ith_group = 4:-1:1
		held.Boxes(ith_group) = rectangle(listAxes, 'Position', [ith_group - 0.97, 0.05, 0.94, 0.9], 'Curvature', 0.15, 'EdgeColor', 'none');
		held.Names(ith_group) = text(listAxes, ith_group - 0.5, 0.5, names{ith_group}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 11);
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
standing = states;
standing(1:3) = 0;                                            % along the ground it moves only in the view from above
fcn_INTERNAL_moveSideView(held.Side, scene, [], standing, states(7));
fcn_INTERNAL_moveEndView(held.Rear, scene, zeros(1,4), standing, 0, false(1,4));
fcn_INTERNAL_moveAboveView(held.Above, scene, states(1:3), 0);
groupNow = shownGroups(stepIndex);
set(held.MotionName, 'String', shownNames{stepIndex}, 'Color', groupColors(groupNow,:));
for ith_group = 1:4
	if ith_group == groupNow
		set(held.Boxes(ith_group), 'FaceColor', groupColors(ith_group,:));
		set(held.Names(ith_group), 'Color', 'w');
	else
		set(held.Boxes(ith_group), 'FaceColor', [0.93 0.93 0.93]);
		set(held.Names(ith_group), 'Color', groupColors(ith_group,:));
	end
end
end % Ends fcn_INTERNAL_drawMotions

%% fcn_INTERNAL_drawBump
function stepLines = fcn_INTERNAL_drawBump(demoAxes, scene, road, run, bumpStation, bumpLength, frames, stepIndex)
% Panel 2, one frame: the car on the bump, the springs at the right, and the body
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[sideAxes, rearAxes, springAxes, heaveAxes, angleAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.60 0.60 0.27 -0.09 -0.09], [0.40 0.40 0.27 0.27 0.27]);
	fcn_INTERNAL_sideAndEnd(sideAxes, rearAxes);
	fcn_INTERNAL_shareWidth(heaveAxes, angleAxes);
	held.Side = fcn_INTERNAL_drawSideView(sideAxes, scene);
	held.Rear = fcn_INTERNAL_drawEndView(rearAxes, scene, "rear");
	set([sideAxes rearAxes], 'XTick', [], 'YTick', []);
	title(sideAxes, sprintf('from its right side, %g m/s, motion drawn x%g', run.States(1,4), scene.Gain), 'FontSize', 10);
	title(rearAxes, 'from the rear', 'FontSize', 10);
	shown = min(frames):max(frames);
	timeLimits = run.Times([shown(1) shown(end)])';
	% When each right wheel is on the bump: gray bands
	frontPlace = scene.Vehicle.DistancesWheelbase - scene.Vehicle.DistancesCGFromRearAxle;
	wheelStations = run.States(:,1) + [frontPlace, -scene.Vehicle.DistancesCGFromRearAxle];
	plotSets = {springAxes, 100*run.SpringElongations(:,[4 3]), [colors.FrontRight; colors.RearRight], {'FRONT right spring, longer than at rest [cm]', 'REAR right spring'}; ...
		heaveAxes, 100*run.States(:,11), colors.Heave, {'heave [cm]'}; ...
		angleAxes, 180/pi*run.States(:,[13 15]), [colors.Roll; colors.Pitch], {'roll, right side down [deg]', 'pitch, nose down [deg]'}};
	for ith_plot = 1:3
		[plotAxes, curves, curveColors, curveNames] = plotSets{ith_plot,:};
		yLimits = [min(curves(shown,:), [], 'all'), max(curves(shown,:), [], 'all')];
		yLimits = yLimits + [-0.12 0.42]*diff(yLimits);
		for ith_axle = 1:2
			onBump = run.Times(wheelStations(:,ith_axle) >= bumpStation & wheelStations(:,ith_axle) <= bumpStation + bumpLength);
			patch(plotAxes, onBump([1 end end 1]), yLimits([1 1 2 2]), colors.Road, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
		end
		set(plotAxes, 'XLim', timeLimits, 'YLim', yLimits, 'Layer', 'top');
		held.Dots{ith_plot} = fcn_INTERNAL_plotCurves(plotAxes, run.Times, curves, curveColors, curveNames);
		held.Curves{ith_plot} = curves;
		if ith_plot > 1, xlabel(plotAxes, 'Time [s]; gray: the front, then the rear wheel is on the bump', 'FontSize', 9); end
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveSideView(held.Side, scene, road, run.States(now,:), run.States(now,1)/0.3);
fcn_INTERNAL_moveEndView(held.Rear, scene, run.RoadHeights(now,:), run.States(now,:), 0, false(1,4));
fcn_INTERNAL_moveDots(held, run.Times(now), now);
end % Ends fcn_INTERNAL_drawBump

%% fcn_INTERNAL_drawWaves
function stepLines = fcn_INTERNAL_drawWaves(demoAxes, scene, roads, runs, frames, stepIndex)
% Panel 3, one frame: a row per road: the car from its side and from the rear,
% and how far each motion moves the body at a corner
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
numRows = numel(runs);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	rowNames = {'only HEAVE', 'only ROLL', 'only PITCH', 'WARP: only the springs'};
	motionColors = [colors.Heave; colors.Roll; colors.Pitch; colors.FrontRight];
	rowHeight = 1.09/numRows;
	bottoms = 1.01 - rowHeight*(1:numRows);
	rowAxes = cell(1, 3*numRows);
	[rowAxes{:}] = fcn_INTERNAL_makeAxes(demoAxes, [bottoms bottoms bottoms], 0.80*rowHeight*ones(1, 3*numRows));
	allMotions = vertcat(runs.CornerMotions);
	yLimit = 1.15*max(abs(allMotions), [], 'all');
	for ith_row = 1:numRows
		[sideAxes, rearAxes, plotAxes] = rowAxes{ith_row + [0 numRows 2*numRows]};
		plotBox = get(sideAxes, 'InnerPosition');
		set(sideAxes, 'InnerPosition', [plotBox(1) - 0.07, plotBox(2), 0.36*plotBox(3), plotBox(4)]);
		set(rearAxes, 'InnerPosition', [plotBox(1) - 0.07 + 0.37*plotBox(3), plotBox(2), 0.19*plotBox(3), plotBox(4)]);
		set(plotAxes, 'InnerPosition', [plotBox(1) + 0.56*plotBox(3), plotBox(2), 0.46*plotBox(3), plotBox(4)]);
		held.Sides(ith_row) = fcn_INTERNAL_drawSideView(sideAxes, scene);
		held.Rears(ith_row) = fcn_INTERNAL_drawEndView(rearAxes, scene, "rear");
		set([sideAxes rearAxes], 'XTick', [], 'YTick', []);
		title(sideAxes, rowNames{ith_row}, 'FontSize', 11, 'Color', motionColors(ith_row,:));
		set(plotAxes, 'XLim', runs(ith_row).Times([1 end])', 'YLim', yLimit*[-1 1]);
		widths = [2 2 2 1.5];
		widths(ith_row) = 3;
		for ith_motion = [4 1 2 3]
			held.Dots(ith_row,ith_motion) = fcn_INTERNAL_plotWithDot(plotAxes, runs(ith_row).Times, runs(ith_row).CornerMotions(:,ith_motion), motionColors(ith_motion,:), widths(ith_motion));
		end
		ylabel(plotAxes, 'Motion [cm]');
		if ith_row < numRows
			set(plotAxes, 'XTickLabel', []);
		else
			xlabel(plotAxes, 'Time [s]');
		end
		if ith_row == 1
			title(plotAxes, sprintf(['{\\color[rgb]{%g %g %g}heave}, and at a corner {\\color[rgb]{%g %g %g}roll}, {\\color[rgb]{%g %g %g}pitch}, ' ...
				'{\\color[rgb]{%g %g %g}a spring}'], motionColors'), 'Interpreter', 'tex', 'FontSize', 10);
		end
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_row = 1:numRows
	run = runs(ith_row);
	fcn_INTERNAL_moveSideView(held.Sides(ith_row), scene, roads(ith_row), run.States(now,:), run.States(now,1)/0.3);
	fcn_INTERNAL_moveEndView(held.Rears(ith_row), scene, run.RoadHeights(now,:), run.States(now,:), 0, false(1,4));
	for ith_motion = 1:4
		set(held.Dots(ith_row,ith_motion), 'XData', run.Times(now), 'YData', run.CornerMotions(now,ith_motion));
	end
end
end % Ends fcn_INTERNAL_drawWaves

%% fcn_INTERNAL_drawRough
function stepLines = fcn_INTERNAL_drawRough(demoAxes, scene, road, run, frames, stepIndex)
% Panel 4, one frame: the car on rough ground, the four loads, and the body
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[sideAxes, rearAxes, loadAxes, heaveAxes, angleAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.60 0.60 0.27 -0.09 -0.09], [0.40 0.40 0.27 0.27 0.27]);
	fcn_INTERNAL_sideAndEnd(sideAxes, rearAxes);
	fcn_INTERNAL_shareWidth(heaveAxes, angleAxes);
	held.Side = fcn_INTERNAL_drawSideView(sideAxes, scene);
	held.Rear = fcn_INTERNAL_drawEndView(rearAxes, scene, "rear");
	set([sideAxes rearAxes], 'XTick', [], 'YTick', []);
	title(sideAxes, sprintf('from its right side, %g m/s, motion drawn x%g', run.States(1,4), scene.Gain), 'FontSize', 10);
	title(rearAxes, 'from the rear', 'FontSize', 10);
	plotSets = {loadAxes, run.TireForces/1000, colors.Tires, {'load on the tires [kN]:  front left', 'rear left', 'rear right', 'front right'}; ...
		heaveAxes, 100*run.States(:,11), colors.Heave, {'heave [cm]'}; ...
		angleAxes, 180/pi*run.States(:,[13 15]), [colors.Roll; colors.Pitch], {'roll, right side down [deg]', 'pitch, nose down [deg]'}};
	for ith_plot = 1:3
		[plotAxes, curves, curveColors, curveNames] = plotSets{ith_plot,:};
		yLimits = [min(curves, [], 'all'), max(curves, [], 'all')];
		set(plotAxes, 'XLim', run.Times([1 end])', 'YLim', yLimits + [-0.10 0.35]*diff(yLimits));
		held.Dots{ith_plot} = fcn_INTERNAL_plotCurves(plotAxes, run.Times, curves, curveColors, curveNames);
		held.Curves{ith_plot} = curves;
		if ith_plot > 1, xlabel(plotAxes, 'Time [s]'); end
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveSideView(held.Side, scene, road, run.States(now,:), run.States(now,1)/0.3);
fcn_INTERNAL_moveEndView(held.Rear, scene, run.RoadHeights(now,:), run.States(now,:), 0, run.TireForces(now,:) <= 0);
fcn_INTERNAL_moveDots(held, run.Times(now), now);
end % Ends fcn_INTERNAL_drawRough

%% fcn_INTERNAL_drawSteering
function stepLines = fcn_INTERNAL_drawSteering(demoAxes, scene, run, frames, stepIndex)
% Panel 5, one frame: the car from the front and from above, its steering and
% roll, and the four loads
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[frontAxes, aboveAxes, angleAxes, loadAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.55 0.55 0.24 -0.09], [0.45 0.45 0.26 0.27]);
	fcn_INTERNAL_shareWidth(frontAxes, aboveAxes);
	held.Front = fcn_INTERNAL_drawEndView(frontAxes, scene, "front");
	held.Above = fcn_INTERNAL_drawAboveView(aboveAxes, scene, -pi/2);
	set([frontAxes aboveAxes], 'XTick', [], 'YTick', []);
	gainText = sprintf('steering angle drawn x%g', scene.SteerGain);
	title(frontAxes, {'from the front: its left is at the right', gainText}, 'FontSize', 10);
	title(aboveAxes, {'from above, front at the bottom', gainText}, 'FontSize', 10);
	plotSets = {angleAxes, 180/pi*[run.Steering run.States(:,13)], [colors.Steering; colors.Roll], {'steering, to the left [deg]', 'roll, right side down [deg]'}; ...
		loadAxes, run.TireForces/1000, colors.Tires, {'load on the tires [kN]:  front left', 'rear left', 'rear right', 'front right'}};
	for ith_plot = 1:2
		[plotAxes, curves, curveColors, curveNames] = plotSets{ith_plot,:};
		yLimits = [min([curves(:); 0]), max(curves, [], 'all')];
		set(plotAxes, 'XLim', run.Times([1 end])', 'YLim', yLimits + [-0.08 0.35]*diff(yLimits));
		held.Dots{ith_plot} = fcn_INTERNAL_plotCurves(plotAxes, run.Times, curves, curveColors, curveNames);
		held.Curves{ith_plot} = curves;
	end
	plot(loadAxes, run.Times([1 end]), [0 0], '-', 'Color', colors.Air, 'LineWidth', 2);
	text(loadAxes, 0.99, 0.02, '0 kN: in the air', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'Color', colors.Air, 'FontWeight', 'bold');
	xlabel(loadAxes, 'Time [s]');
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveEndView(held.Front, scene, run.RoadHeights(now,:), run.States(now,:), run.Steering(now), run.TireForces(now,:) <= 0);
fcn_INTERNAL_moveAboveView(held.Above, scene, [0 0 0], run.Steering(now));
fcn_INTERNAL_moveDots(held, run.Times(now), now);
end % Ends fcn_INTERNAL_drawSteering

%% fcn_INTERNAL_drawTall
function stepLines = fcn_INTERNAL_drawTall(demoAxes, scenes, runs, frames, stepIndex)
% Panel 6, one frame: two cars with the same steering, side by side from the
% front, and the four loads of each. A tire in the air is red
stepLines = {};
colors = fcn_INTERNAL_colors;
now = min(frames(stepIndex), arrayfun(@(run) numel(run.Times), runs));
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	allAxes = cell(1, 5);
	[allAxes{:}] = fcn_INTERNAL_makeAxes(demoAxes, [0.52 0.52 0.12 0.12 -0.09], [0.46 0.46 0.36 0.36 0.15]);
	fcn_INTERNAL_shareWidth(allAxes{1}, allAxes{2});
	fcn_INTERNAL_shareWidth(allAxes{3}, allAxes{4});
	largestLoad = max(vertcat(runs.TireForces), [], 'all')/1000;
	for ith_car = 2:-1:1
		run = runs(ith_car);
		held.Fronts(ith_car) = fcn_INTERNAL_drawEndView(allAxes{ith_car}, scenes{ith_car}, "front");
		set(allAxes{ith_car}, 'XTick', [], 'YTick', []);
		title(allAxes{ith_car}, {sprintf('center of mass at %.2f m', scenes{ith_car}.Vehicle.DistancesCGAboveGround), ...
			sprintf('steering angle drawn x%g', scenes{ith_car}.SteerGain)}, 'FontSize', 10);
		held.AirTexts(ith_car) = text(allAxes{ith_car}, 0.5, 0.97, 'a wheel is IN THE AIR', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
			'FontSize', 13, 'FontWeight', 'bold', 'Color', colors.Air, 'Visible', 'off');
		loadAxes = allAxes{2 + ith_car};
		set(loadAxes, 'XLim', run.Times([1 end])', 'YLim', largestLoad*[-0.05 1.4]);
		held.Dots{ith_car} = fcn_INTERNAL_plotCurves(loadAxes, run.Times, run.TireForces/1000, colors.Tires, {'front left', 'rear left', 'rear right', 'front right'});
		ylabel(loadAxes, 'Load on each tire [kN]');
		plot(loadAxes, run.Times([1 end]), [0 0], '-', 'Color', colors.Air, 'LineWidth', 2);
	end
	steerAxes = allAxes{5};
	steering = 180/pi*runs(1).Steering;
	set(steerAxes, 'XLim', runs(1).Times([1 end])', 'YLim', max(abs(steering))*[-1.1 1.6]);
	held.SteerDot = fcn_INTERNAL_plotCurves(steerAxes, runs(1).Times, steering, colors.Steering, {'steering of both cars, to the left [deg]'});
	xlabel(steerAxes, 'Time [s]');
	setappdata(demoAxes, 'demoPanels_held', held);
end
onOff = {'off', 'on'};
for ith_car = 1:2
	run = runs(ith_car);
	row = now(ith_car);
	isUp = run.TireForces(row,:) <= 0;
	fcn_INTERNAL_moveEndView(held.Fronts(ith_car), scenes{ith_car}, run.RoadHeights(row,:), run.States(row,:), run.Steering(row), isUp);
	set(held.AirTexts(ith_car), 'Visible', onOff{1 + any(isUp)});
	for ith_wheel = 1:4
		set(held.Dots{ith_car}(ith_wheel), 'XData', run.Times(row), 'YData', run.TireForces(row,ith_wheel)/1000);
	end
end
set(held.SteerDot, 'XData', runs(1).Times(now(1)), 'YData', 180/pi*runs(1).Steering(now(1)));
end % Ends fcn_INTERNAL_drawTall

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, settings, waveSizes, smallestLoads, largestRolls, liftHeight)
% Panel 7: the main points, each with the numbers that show it. Only what the
% panels before it show belongs here (L042)
stepLines = {};
heightNow = settings.vehicleParameters.DistancesCGAboveGround;
if smallestLoads(2) <= 0
	tallTitle = 'With its center of mass raised, wheels of this model can lift';
	tallLine = sprintf('With the same steering, the inner wheels then lift by up to %.0f cm as the steering reverses (panel 6).', liftHeight);
else
	tallTitle = 'With its center of mass raised, its wheels still stay on the ground';
	tallLine = sprintf('With the same steering, the lightest tire then keeps %.1f kN (panel 6).', smallestLoads(2));
end
colors = fcn_INTERNAL_colors;
textAxes = fcn_INTERNAL_makeAxes(demoAxes, -0.12, 1.12);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 4]);
points = { ...
	'14 degrees of freedom: dt7dof''s 7, the body''s 3, the wheels'' 4 (panel 1)', ...
	{'It is a 21st-order model: 7 speeds as in dt7dof, and a position and a speed for each of the 7 new motions.', ...
	'24th order, if the body-fixed velocities are also integrated to global coordinates: X, Y and heading.'}, colors.FrontRight; ...
	'Four wheels move a car in four ways', ...
	{sprintf('Heave %.1f cm, roll %.1f cm and pitch %.1f cm at the corners, each alone on its own road. Warp moves', waveSizes(1,1), waveSizes(2,2), waveSizes(3,3)), ...
	sprintf('the springs by %.1f cm and the body not at all (panel 3).', waveSizes(4,4))}, colors.Heave; ...
	'Steering leans the car, and all of its wheels stay on the ground', ...
	{sprintf('At %g m/s, with steering of up to %g degrees from side to side, it leans up to %.1f degrees,', settings.steerSpeed, settings.steerLargest, largestRolls(1)), ...
	sprintf('and its lightest tire keeps %.1f kN (panel 5).', smallestLoads(1))}, colors.Roll; ...
	tallTitle, ...
	{sprintf('Here it was raised artificially, from %.2f m to %.2f m.', heightNow, settings.tallHeight), tallLine}, colors.Air};
for ith_point = 1:size(points,1)
	rowMiddle = 4.5 - ith_point;
	rectangle(textAxes, 'Position', [-0.06, rowMiddle - 0.42, 1.12, 0.84], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none', 'Clipping', 'off');
	rectangle(textAxes, 'Position', [-0.06, rowMiddle - 0.42, 0.085, 0.84], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none', 'Clipping', 'off');
	text(textAxes, -0.018, rowMiddle, sprintf('%d', ith_point), 'FontSize', 22, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.05, rowMiddle + 0.20, points{ith_point,1}, 'FontSize', 14, 'FontWeight', 'bold');
	text(textAxes, 0.05, rowMiddle - 0.14, points{ith_point,2}, 'FontSize', 10.5, 'Color', [0.25 0.25 0.25]);
end
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawSideView
function view = fcn_INTERNAL_drawSideView(sideAxes, scene)
% The road and the car from its right side, all four wheels. The left wheels'
% road is behind, lighter; a line on each right wheel shows its spin
colors = fcn_INTERNAL_colors;
view.Axes = sideAxes;
view.LeftLine = plot(sideAxes, 0, 0, '-', 'LineWidth', 2, 'Color', 0.5 + 0.5*colors.Road);
view.Road = patch(sideAxes, 0, 0, colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
view.RoadLine = plot(sideAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', colors.Road);
view.Stick = fcn_VD_plotVehicleStickFigureSide(scene.Vehicle, struct('TireHeights', zeros(1,4)), ...
	PlotDetails=struct('AxesHandle', sideAxes, 'BodyType', "doubleTrack", 'MotionDrawGain', scene.Gain, 'Color', colors.Heave));
view.Spokes = plot(sideAxes, 0, 0, '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2]);
view.Center = plot(sideAxes, 0, 0, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.8 2.4], 'YLim', [-0.3 1.8]);
fcn_INTERNAL_moveSideView(view, scene, [], zeros(1,24), 0);
end % Ends fcn_INTERNAL_drawSideView

%% fcn_INTERNAL_moveSideView
function fcn_INTERNAL_moveSideView(view, scene, road, states, spinAngle)
% Puts the car where the states say, and the road that is under it now. The car
% stays in the middle of the view; the road moves past it. road [] is level
along = linspace(-2.8, 2.4, 105)';
[rightHeights, leftHeights] = deal(zeros(size(along)));
if ~isempty(road)
	halfTrack = scene.Vehicle.DistancesFrontTrack/2;
	stations = states(1) + along;
	rightHeights = fcn_VD_roadSurfaceGridHeights(road, [stations, (states(2) - halfTrack)*ones(size(along))], FigNum=-1);
	leftHeights = fcn_VD_roadSurfaceGridHeights(road, [stations, (states(2) + halfTrack)*ones(size(along))], FigNum=-1);
end
set(view.Road, 'XData', [along; 2.4; -2.8], 'YData', [scene.Gain*rightHeights; -0.6; -0.6]);
set(view.RoadLine, 'XData', along, 'YData', scene.Gain*rightHeights);
set(view.LeftLine, 'XData', along, 'YData', scene.Gain*leftHeights);
vehicleStates = struct('BodyHeight', states(11), 'BodyRoll', states(13), 'BodyPitch', states(15), 'TireHeights', states(17:2:23));
[~, points] = fcn_VD_plotVehicleStickFigureSide(scene.Vehicle, vehicleStates, ...
	PlotDetails=struct('Handles', view.Stick, 'BodyType', "doubleTrack", 'MotionDrawGain', scene.Gain));
% A spoke on each right wheel; forward is to the right, so it turns clockwise
isRight = ismember(string(points.WheelOrder), ["RR" "FR"]);
centers = points.WheelCenters(isRight,:);
radius = 0.22;
spokes = nan(3*size(centers,1), 2);
for ith_wheel = 1:size(centers,1)
	spokes(3*ith_wheel + [-2 -1],:) = centers(ith_wheel,:) + radius*[1; -1]*[cos(spinAngle) -sin(spinAngle)];
end
set(view.Spokes, 'XData', spokes(:,1), 'YData', spokes(:,2));
set(view.Center, 'XData', 0, 'YData', scene.Vehicle.DistancesCGAboveGround + scene.Gain*states(11));
end % Ends fcn_INTERNAL_moveSideView

%% fcn_INTERNAL_drawEndView
function view = fcn_INTERNAL_drawEndView(endAxes, scene, viewFrom)
% The road and the car from the rear, with its rear wheels, or from the front,
% with its front wheels
colors = fcn_INTERNAL_colors;
view.ViewFrom = viewFrom;
view.Road = patch(endAxes, 0, 0, colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
view.RoadLine = plot(endAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', colors.Road);
view.Stick = fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, struct(), ...
	PlotDetails=struct('AxesHandle', endAxes, 'ViewFrom', viewFrom, 'MotionDrawGain', scene.Gain, 'Color', colors.Heave));
view.TireColor = get(view.Stick.Tires(1), 'FaceColor');
for ith_side = 2:-1:1
	view.Rims(ith_side) = patch(endAxes, 0, 0, [0.80 0.80 0.80], 'EdgeColor', 'none', 'Visible', 'off');   % seen only on a steered wheel
end
view.Center = plot(endAxes, 0, 0, 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
set(endAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.2 1.2], 'YLim', [-0.3 1.8]);
fcn_INTERNAL_moveEndView(view, scene, zeros(1,4), zeros(1,24), 0, false(1,4));
end % Ends fcn_INTERNAL_drawEndView

%% fcn_INTERNAL_moveEndView
function fcn_INTERNAL_moveEndView(view, scene, roadHeights, states, steering, isInAir)
% Puts the car, and the road under the two wheels of this view, where the states
% say. From the front, a steered wheel shows some of its side: it is drawn wider,
% with its round rim seen at an angle, on the side that faces the reader. A tire
% in the air is red
colors = fcn_INTERNAL_colors;
steerDrawn = scene.SteerGain*steering;
rimRadius = 0.19;                                             % m
around = linspace(0, 2*pi, 41)';
isFront = view.ViewFrom == "front";
if isFront
	wheels = [1 4];                                           % FL, FR
	axlePlace = scene.Vehicle.DistancesWheelbase - scene.Vehicle.DistancesCGFromRearAxle;
else
	wheels = [2 3];                                           % RL, RR
	axlePlace = -scene.Vehicle.DistancesCGFromRearAxle;
end
wheelHeights = states(15 + 2*wheels);
sides = roadHeights(wheels);                                  % [left right] of the car
if isFront, sides = sides([2 1]); end                         % its right is at the left of the picture
across = [-1.2; -0.25; 0.25; 1.2];
up = scene.Gain*sides([1 1 2 2])';
set(view.Road, 'XData', [across; 1.2; -1.2], 'YData', [up; -0.6; -0.6]);
set(view.RoadLine, 'XData', across, 'YData', up);
bodyHeight = states(11) - axlePlace*states(15);               % of the body above this axle
vehicleStates = struct('BodyHeight', bodyHeight, 'BodyRoll', states(13), 'TireHeights', wheelHeights);
fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, vehicleStates, PlotDetails=struct('Handles', view.Stick, 'ViewFrom', view.ViewFrom, 'MotionDrawGain', scene.Gain));
for ith_side = 1:2
	tire = view.Stick.Tires(ith_side);
	if isFront
		points = get(tire, 'XData');
		width = max(points) - min(points);
		middle = (max(points) + min(points))/2;
		shownWidth = width*cos(steerDrawn) + 0.6*abs(sin(steerDrawn));
		set(tire, 'XData', middle + (points - middle)*shownWidth/width);
		% Steered to the car's left, which is the picture's right, the wheel shows
		% the reader its right side, at the left in the picture
		rimMiddle = [middle - sign(steerDrawn)*width/2*cos(steerDrawn), mean(get(tire, 'YData'))];
		set(view.Rims(ith_side), 'XData', rimMiddle(1) + rimRadius*sin(steerDrawn)*cos(around), 'YData', rimMiddle(2) + rimRadius*sin(around), 'Visible', 'on');
	end
	if isInAir(wheels(ith_side))
		set(tire, 'FaceColor', colors.Air);
	else
		set(tire, 'FaceColor', view.TireColor);
	end
end
set(view.Center, 'YData', scene.Vehicle.DistancesCGAboveGround + scene.Gain*bodyHeight);
end % Ends fcn_INTERNAL_moveEndView

%% fcn_INTERNAL_drawAboveView
function view = fcn_INTERNAL_drawAboveView(aboveAxes, scene, heading)
% The car from above. heading: which way its front points in the picture, rad
view.Axes = aboveAxes;
view.Heading = heading;
colors = fcn_INTERNAL_colors;
view.Stick = fcn_VD_plotVehicleStickFigure(scene.Vehicle, struct('X', 0, 'Y', 0, 'Phi', heading), ...
	PlotDetails=struct('AxesHandle', aboveAxes, 'BodyType', "doubleTrack", 'AngleDrawGain', scene.SteerGain, 'Color', colors.Heave));
set(aboveAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.6 2.6], 'YLim', [-3.2 3.2]);
end % Ends fcn_INTERNAL_drawAboveView

%% fcn_INTERNAL_moveAboveView
function fcn_INTERNAL_moveAboveView(view, scene, place, steering)
% Moves the car: place is [forward left yaw] from the middle of the view
turn = [cos(view.Heading) sin(view.Heading); -sin(view.Heading) cos(view.Heading)];
moved = place(1:2)*turn;
vehicleStates = struct('X', moved(1), 'Y', moved(2), 'Phi', view.Heading + place(3), 'SteeringAngles', steering*[1 0 0 1]);
fcn_VD_plotVehicleStickFigure(scene.Vehicle, vehicleStates, PlotDetails=struct('Handles', view.Stick, 'AxesHandle', view.Axes, ...
	'BodyType', "doubleTrack", 'AngleDrawGain', scene.SteerGain, 'Color', fcn_INTERNAL_colors().Heave));
end % Ends fcn_INTERNAL_moveAboveView

%% fcn_INTERNAL_plotCurves
function dots = fcn_INTERNAL_plotCurves(plotAxes, across, curves, curveColors, curveNames)
% Curves that stand still, each with a dot, and their names in their colors in one
% row along the top
startAt = 0.01;
for ith_curve = 1:size(curves,2)
	dots(ith_curve) = fcn_INTERNAL_plotWithDot(plotAxes, across, curves(:,ith_curve), curveColors(ith_curve,:), 2); %#ok<AGROW>
	nameText = text(plotAxes, startAt, 0.98, curveNames{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', ...
		'FontSize', 10, 'Color', 0.85*curveColors(ith_curve,:));
	extent = get(nameText, 'Extent');
	startAt = extent(1) + extent(3) + 0.03;
end
end % Ends fcn_INTERNAL_plotCurves

%% fcn_INTERNAL_moveDots
function fcn_INTERNAL_moveDots(held, timeNow, row)
% Moves every dot of a panel along its curve
for ith_plot = 1:numel(held.Dots)
	for ith_curve = 1:numel(held.Dots{ith_plot})
		set(held.Dots{ith_plot}(ith_curve), 'XData', timeNow, 'YData', held.Curves{ith_plot}(row,ith_curve));
	end
end
end % Ends fcn_INTERNAL_moveDots

%% fcn_INTERNAL_plotWithDot
function dotHandle = fcn_INTERNAL_plotWithDot(plotAxes, across, up, lineColor, lineWidth)
% A curve that stands still, and the dot that moves along it
plot(plotAxes, across, up, '-', 'LineWidth', lineWidth, 'Color', lineColor, 'Marker', 'none');
dotHandle = plot(plotAxes, across(1), up(1), 'o', 'MarkerSize', lineWidth/2 + 7, 'MarkerFaceColor', lineColor, 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
end % Ends fcn_INTERNAL_plotWithDot

%% fcn_INTERNAL_sideAndEnd
function fcn_INTERNAL_sideAndEnd(sideAxes, endAxes)
% The view from the side beside the one from an end, at the same scale
plotBox = get(sideAxes, 'InnerPosition');
set(sideAxes, 'InnerPosition', plotBox.*[1 1 0.67 1]);
set(endAxes, 'InnerPosition', [plotBox(1) + 0.69*plotBox(3), plotBox(2), 0.31*plotBox(3), plotBox(4)]);
end % Ends fcn_INTERNAL_sideAndEnd

%% fcn_INTERNAL_shareWidth
function fcn_INTERNAL_shareWidth(leftAxes, rightAxes)
% Two axes side by side in the width of one
leftBox = get(leftAxes, 'InnerPosition');
rightBox = get(rightAxes, 'InnerPosition');
set(leftAxes, 'InnerPosition', [leftBox(1), leftBox(2), 0.46*leftBox(3), leftBox(4)]);
set(rightAxes, 'InnerPosition', [rightBox(1) + 0.54*rightBox(3), rightBox(2), 0.46*rightBox(3), rightBox(4)]);
end % Ends fcn_INTERNAL_shareWidth

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors
% One thing keeps one color through all panels, and the colors of the half-car
% demos: heave (and the body), roll, pitch, left tires, right tires
colors.Road = [0.55 0.55 0.55];
colors.Heave = [0.85 0.33 0.10];
colors.Roll = [0.10 0.35 0.75];
colors.Pitch = [0.49 0.18 0.56];
colors.Steering = [0.20 0.60 0.25];
colors.FrontLeft = [0.00 0.50 0.50];
colors.RearLeft = [0.35 0.78 0.76];
colors.RearRight = [0.60 0.60 0.60];
colors.FrontRight = [0.15 0.15 0.15];
colors.Tires = [colors.FrontLeft; colors.RearLeft; colors.RearRight; colors.FrontRight];
colors.Air = [0.90 0.10 0.10];                               % a tire off the ground
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_makeAxes
function varargout = fcn_INTERNAL_makeAxes(demoAxes, bottoms, heights)
% New axes in the place of the navigator's own, one output each; bottoms and
% heights are fractions of the navigator's plot box (below 0: the band it
% keeps for a legend). The navigator deletes every axes tagged
% 'demoPanels_tile' before the next panel (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
varargout = cell(1, numel(bottoms));
for ith_axes = 1:numel(bottoms)
	thisAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', ...
		[plotBox(1), plotBox(2) + bottoms(ith_axes)*plotBox(4), plotBox(3), heights(ith_axes)*plotBox(4)]);
	hold(thisAxes, 'on'); grid(thisAxes, 'on'); box(thisAxes, 'on');
	varargout{ith_axes} = thisAxes;
end
end % Ends fcn_INTERNAL_makeAxes
