%% script_demo_VD_halfCarRoll
% Demo: a half-car seen from the rear, one stiff body on a left and a right
% wheel, driving straight ahead: 4 degrees of freedom, 8 states. Panel 1: its
% four motions. Panel 2: a bump under the right wheel only. Panel 3: bumps on
% both sides at once, on alternating sides, and on one side. Panel 4: how the
% roll inertia decides whether the left side feels what happens at the right.
% Panel 5: what an anti-roll bar does to a bump on one side. Panel 6: the main
% points. All animations play in real time.
%
% It follows script_demo_VD_halfCarPitch, the same car seen from its side
% (W191, Q428): the motion comes from fcn_VD_suspensionHalfCarRoll, the drawing
% from fcn_VD_plotVehicleStickFigureRear. Explained panel by panel in
% Documents/Documentation_VDClass_DemoExplanation_HalfCarRoll.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_halfCarRoll
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_halfCarRoll
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
%
% This script was written on 2026_12_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarRoll
%   % * First write (W191, Q427, Q428)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarRoll
%   % * Wheels of 39 kg, not 20 (Sean, Q430)
%   % * Panel 6 states only what the panels show (Q435, L042)
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarRoll
%   % * Panel 5 states only what it shows (Q436, L042)

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
bodyMass = 612;                      % kg: half of the 2013 Prius' body, an estimate (as in script_demo_VD_halfCarPitch)
wheelMass = 39;                      % kg, each: tire, wheel and hub (Q430)
trackWidth = 1.52;                   % m, between the wheels (the Prius' vehicle file)
rollInertia = 155;                   % kg*m^2, of half the body, panels 2 and 3: an estimate, 0.44 times mass*(half track)^2
inertiaFactors = [0.5 1 2];          % panel 4: roll inertias, as multiples of mass*(half track)^2. The middle one is panel 5's car
barFactors = [0 0.5 1];              % panel 5: stiffness of the anti-roll bar, as multiples of one spring's
bumpHeight = 0.08;                   % m, panels 2, 4 and 5: a bump under the right wheel
bumpLength = 1;                      % m
bumpStation = 10;                    % m, where it begins
speed = 10;                          % m/s, all panels
waveAmplitude = 0.02;                % m, panel 3: from the middle to the top of a wave
waveFrequency = 1.6;                 % Hz, panel 3: how often a wave passes under each wheel
numWavesShown = 8;                   % panel 3: how many waves the plots show
motionDrawGain = 2;                  % heights and angles are drawn this many times larger, the road too
overlayDrawGain = 3;                 % the same for panels 4 and 5, where three cars lie on top of each other
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 14;                % s, how long the still panel 6 shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_suspensionHalfCarRoll','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: A half-car with 4 degrees of freedom: heave, roll, two wheels', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_halfCarRoll.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
bumpAcross = linspace(0, 1, 41)';
bumpHeights = bumpHeight/2*(1 - cos(2*pi*bumpAcross));
bumpRoad = [0 0 0; bumpStation + bumpLength*bumpAcross, 0*bumpHeights, bumpHeights; bumpStation + 200 0 0];   % [station left right]
runsFile = fullfile('Data', 'demoData_halfCarRoll.mat');
resultSettings = struct('carOptions', struct('Mass', bodyMass, 'TireMass', wheelMass, 'TrackWidth', trackWidth), 'rollInertia', rollInertia, ...
	'inertiaFactors', inertiaFactors, 'barFactors', barFactors, 'bumpRoad', bumpRoad, 'bumpStation', bumpStation, 'speed', speed, ...
	'waveAmplitude', waveAmplitude, 'waveFrequency', waveFrequency, 'numWavesShown', numWavesShown);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
bumpRun = storedResults.BumpRun;               % panel 2: this car, the bump under the right wheel
waveRuns = storedResults.WaveRuns;             % panel 3: both sides alike, alternating, right side only
inertiaRuns = storedResults.InertiaRuns;       % panel 4, one run per inertia
barRuns = storedResults.BarRuns;               % panel 5, one run per bar

% The numbers the texts give
separateInertia = bodyMass*(trackWidth/2)^2;
largestForce = max(bumpRun.TireForces(:,2))/1000;                                    % kN, right tire
restForce = bumpRun.TireForces(1,2)/1000;                                            % kN
largestRoll = 180/pi*max(abs(bumpRun.States(:,3)));                                  % deg
waveAmplitudes = vertcat(waveRuns.Amplitudes);                                       % [heave in m, roll in rad]
leftMoves = arrayfun(@(run) 1000*max(abs(run.BodyHeights(:,1))), inertiaRuns);       % mm
leftMovesWithBar = arrayfun(@(run) 1000*max(abs(run.BodyHeights(:,1))), barRuns);    % mm
rollsWithBar = arrayfun(@(run) 180/pi*max(abs(run.States(:,3))), barRuns);           % deg

% Which samples the animations show: from half a second before the bump on.
% Each drive is repeated, since in real time it is over quickly
samplesPerFrame = round(secondsPerFrame/(bumpRun.Times(2) - bumpRun.Times(1)));
arrival = bumpStation/speed;
bumpFrames = find(bumpRun.Times >= arrival - 0.5, 1):samplesPerFrame:find(bumpRun.Times <= arrival + 1.5, 1, 'last');
waveFrames = 1:round(secondsPerFrame/(waveRuns(1).Times(2) - waveRuns(1).Times(1))):numel(waveRuns(1).Times);
bumpFrames = repmat(bumpFrames, 1, 6);
waveFrames = repmat(waveFrames, 1, 3);

% What the drawings need. The Prius' outline, from its vehicle file
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
sceneData = struct('Vehicle', vehicleFile.vehicleParameters, 'Gain', motionDrawGain, 'BumpLength', bumpLength, 'Speed', speed);
sceneData.Vehicle.DistancesRearTrack = trackWidth;
overlayData = sceneData;
overlayData.Gain = overlayDrawGain;
colors = fcn_INTERNAL_colors;
inertiaNames = arrayfun(@(factor) sprintf('%g x mass x (half track)^2', factor), inertiaFactors, 'UniformOutput', false);
barNames = arrayfun(@(factor) sprintf('bar %g x as stiff as a spring', factor), barFactors, 'UniformOutput', false);
barNames{barFactors == 0} = 'no bar';

% Panel 1's motions, a second each: heave, roll, left wheel, right wheel
secondsOfMotion = (secondsPerFrame:secondsPerFrame:1)';
upAndDown = sin(2*pi*secondsOfMotion);
upOnly = (1 - cos(2*pi*secondsOfMotion))/2;
none = zeros(numel(upAndDown), 1);
shownMotions = [0.06*upAndDown none none none; none 3*pi/180*upAndDown none none; none none 0.06*upOnly none; none none none 0.06*upOnly];   % [m rad m m]
shownMotions = repmat(shownMotions, 3, 1);

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['1. The model in every panel, seen from the rear: a half-car with 4 DEGREES OF FREEDOM (8 states). The body, %g kg, heaves and rolls: 2. ' ...
	'Each wheel moves up and down on its own, on a flexible tire: 2 more. It drives straight ahead. Motion is drawn %g times larger.'], bodyMass, motionDrawGain)}, ...
	size(shownMotions,1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawMotions(demoAxes, sceneData, shownMotions, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['2. A bump under the right wheel only, %g cm high, at %g m/s, in real time. The body heaves and rolls at once, up to %.1f degrees. ' ...
	'The right tire pushes with up to %.1f kN, from %.1f kN at rest. At 0 kN it is in the air.'], 100*bumpHeight, speed, largestRoll, largestForce, restForce)}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawBump(demoAxes, sceneData, bumpRun, bumpFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({['3. Waves in the road, in real time. Alike on both sides, they only heave the car. When one side is up as the other is down, ' ...
	'they only roll it. On one side only, they do both, each half as much.']}, ...
	numel(waveFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, waveFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['4. Does the left feel the right? Three roll inertias over the bump at the right. With mass x (half track)^2 the left side stands still ' ...
	'(%.0f mm). With half of that, or twice, it moves up to %.0f and %.0f mm, at first in opposite directions.'], leftMoves([2 1 3]))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, overlayData, inertiaRuns, bumpFrames, stepIndex, ...
	colors.Inertias, [2.5 6 2.5], [2 1 3], [{'roll inertia:'} inertiaNames])); ...
	fcn_INTERNAL_makePanel({sprintf(['5. An anti-roll bar, a spring between the two sides, on the green car of panel 4. It carries the bump to the other side: the left now moves up to %.0f and %.0f mm, ' ...
	'and the car rolls %.1f and %.1f degrees instead of %.1f.'], leftMovesWithBar(2:3), rollsWithBar([2 3 1]))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, overlayData, barRuns, bumpFrames, stepIndex, ...
	colors.Bars, [6 2.5 2.5], [1 2 3], [{'anti-roll bar:'} barNames])); ...
	fcn_INTERNAL_makePanel({'6. What this half-car shows.'}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, waveAmplitudes, leftMoves, leftMovesWithBar))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_halfCarRoll', StartPanel=startPanel, FigureSize=[900 860]);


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
function storedResults = fcn_INTERNAL_computeResults(settings)
% Every run of the demo, from the settings alone
car = settings.carOptions;
separateInertia = car.Mass*(car.TrackWidth/2)^2;
times = (0:0.002:settings.bumpStation/settings.speed + 2)';
driveOver = @(varargin) fcn_INTERNAL_drive(settings.bumpRoad, settings.speed, times, settings.bumpStation, [namedargs2cell(car), varargin]);

% Panel 2: this car. Panel 4: the inertias. Panel 5: the bars, on the car whose
% sides do not feel each other without one
[storedResults.BumpRun, springRate] = driveOver('RollInertia', settings.rollInertia);
for ith_run = numel(settings.inertiaFactors):-1:1
	storedResults.InertiaRuns(ith_run) = driveOver('RollInertia', settings.inertiaFactors(ith_run)*separateInertia);
end
for ith_run = numel(settings.barFactors):-1:1
	storedResults.BarRuns(ith_run) = driveOver('RollInertia', separateInertia, 'AntiRollStiffness', settings.barFactors(ith_run)*springRate);
end

% Panel 3: waves on both sides alike, alternating, and on the right side only.
% The first waves, in which the start dies out, are cut off
numWavesBefore = 8;
waveLength = settings.speed/settings.waveFrequency;
waveTimes = (0:0.01:(numWavesBefore + settings.numWavesShown)/settings.waveFrequency)';
stations = (0:waveLength/100:settings.speed*waveTimes(end) + 5)';
waves = settings.waveAmplitude*sin(2*pi*stations/waveLength);
sideFactors = [1 1; -1 1; 0 1];                               % [left right], one row per run
for ith_run = 3:-1:1
	run = fcn_INTERNAL_drive([stations waves*sideFactors(ith_run,:)], settings.speed, waveTimes, 0, [namedargs2cell(car), {'RollInertia', settings.rollInertia}]);
	isShown = waveTimes >= numWavesBefore/settings.waveFrequency - 1E-9;
	shownRun = struct('Times', waveTimes(isShown) - numWavesBefore/settings.waveFrequency, 'States', run.States(isShown,:), 'RoadHeights', run.RoadHeights(isShown,:));
	shownRun.Amplitudes = (max(shownRun.States(:,[1 3])) - min(shownRun.States(:,[1 3])))/2;
	storedResults.WaveRuns(ith_run) = shownRun;
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function [run, springRate] = fcn_INTERNAL_drive(road, speed, times, bumpStation, carOptions)
% One drive of the half-car; keeps what the drawings need. PastBump: how far the
% wheels are past the start of the bump, m
run.Times = times;
[run.States, results] = fcn_VD_suspensionHalfCarRoll(road, speed, times, carOptions{:}, 'FigNum', -1);
run.RoadHeights = results.RoadHeights;
run.BodyHeights = results.BodyHeights;
run.TireForces = results.TireForces;
run.PastBump = speed*times - bumpStation;
springRate = results.Corners.SpringRates(1);
end % Ends fcn_INTERNAL_drive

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
function stepLines = fcn_INTERNAL_drawMotions(demoAxes, sceneData, shownMotions, stepIndex)
% Panel 1, one frame: the car on a level road, in one of its four motions
stepLines = {};
colors = fcn_INTERNAL_colors;
motion = shownMotions(stepIndex,:);
states = [motion(1) 0 motion(2) 0 motion(3) 0 motion(4) 0];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[rearAxes, listAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.27 -0.08], [0.73 0.26]);
	held.Car = fcn_INTERNAL_drawCar(rearAxes, sceneData, colors.Body);
	text(rearAxes, -0.76, -0.10, 'left wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	text(rearAxes, 0.76, -0.10, 'right wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	text(rearAxes, 0, sceneData.Vehicle.DistancesCGAboveGround - 0.17, {'center', 'of mass'}, 'FontSize', 9, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
	xlabel(rearAxes, 'Seen from the rear: distance from the center of mass [m]', 'Interpreter', 'none');
	ylabel(rearAxes, 'Height [m]', 'Interpreter', 'none');
	set(listAxes, 'Visible', 'off', 'XLim', [0 4], 'YLim', [0 1]);
	names = {{'1', 'body: HEAVE', '(up and down)'}, {'2', 'body: ROLL', '(leans left or right)'}, {'3', 'LEFT WHEEL', '(up and down)'}, {'4', 'RIGHT WHEEL', '(up and down)'}};
	for ith_motion = 4:-1:1
		held.Boxes(ith_motion) = rectangle(listAxes, 'Position', [ith_motion - 0.97, 0.05, 0.94, 0.9], 'Curvature', 0.15, 'EdgeColor', 'none');
		held.Names(ith_motion) = text(listAxes, ith_motion - 0.5, 0.5, names{ith_motion}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveCar(held.Car, sceneData, [0 0], states);
motionColors = [colors.Body; colors.Roll; colors.Wheels; colors.Wheels];
framesPerSecond = size(shownMotions,1)/12;                   % four motions of a second each, three times
motionNow = mod(floor((stepIndex - 1)/framesPerSecond), 4) + 1;
for ith_motion = 1:4
	if ith_motion == motionNow
		set(held.Boxes(ith_motion), 'FaceColor', motionColors(ith_motion,:));
		set(held.Names(ith_motion), 'Color', 'w');
	else
		set(held.Boxes(ith_motion), 'FaceColor', [0.93 0.93 0.93]);
		set(held.Names(ith_motion), 'Color', motionColors(ith_motion,:));
	end
end
end % Ends fcn_INTERNAL_drawMotions

%% fcn_INTERNAL_drawBump
function stepLines = fcn_INTERNAL_drawBump(demoAxes, sceneData, run, frames, stepIndex)
% Panel 2, one frame: the car, the force on each tire, and below heave and roll
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
curves = [100*run.States(:,1), 180/pi*run.States(:,3), run.TireForces/1000];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[rearAxes, forceAxes, heaveAxes, rollAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.44 0.44 -0.08 -0.08], [0.60 0.56 0.38 0.38]);
	fcn_INTERNAL_shareWidth(rearAxes, forceAxes);
	fcn_INTERNAL_shareWidth(heaveAxes, rollAxes);
	held.Car = fcn_INTERNAL_drawCar(rearAxes, sceneData, colors.Body);
	set(rearAxes, 'XTick', []);
	ylabel(rearAxes, 'Height [m]', 'Interpreter', 'none');
	title(rearAxes, sprintf('%g m/s, motion drawn x%g', sceneData.Speed, sceneData.Gain), 'FontSize', 10);
	plotAxes = [heaveAxes rollAxes forceAxes forceAxes];
	curveColors = [colors.Body; colors.Roll; colors.LeftTire; colors.Wheels];
	curveNames = {'heave [cm]', 'roll, right side down [deg]', 'force on the LEFT tire [kN]', 'force on the RIGHT tire [kN]'};
	nameHeights = [0.97 0.97 0.89 0.97];
	yLimits = {max(abs(curves(:,1)))*[-0.7 1.5], max(abs(curves(:,2)))*[-1.2 1.4], max(curves(:,4))*[-0.08 1.35]};
	for ith_axes = 1:3
		set(plotAxes(ith_axes), 'XLim', run.PastBump([min(frames) max(frames)])', 'YLim', yLimits{ith_axes});
		fcn_INTERNAL_markBump(plotAxes(ith_axes), sceneData);
	end
	for ith_curve = 1:4
		held.Dots(ith_curve) = fcn_INTERNAL_plotWithDot(plotAxes(ith_curve), run.PastBump, curves(:,ith_curve), curveColors(ith_curve,:), 2.5);
		text(plotAxes(ith_curve), 0.03, nameHeights(ith_curve), curveNames{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', ...
			'Color', curveColors(ith_curve,:));
	end
	xlabel(forceAxes, '');
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveCar(held.Car, sceneData, run.RoadHeights(now,:), run.States(now,:));
for ith_curve = 1:4
	set(held.Dots(ith_curve), 'XData', run.PastBump(now), 'YData', curves(now,ith_curve));
end
end % Ends fcn_INTERNAL_drawBump

%% fcn_INTERNAL_drawWaves
function stepLines = fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, frames, stepIndex)
% Panel 3, one frame: a row per road, the car at left and its heave and roll at
% right. The curves stand still; a dot moves along each
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
numRows = numel(waveRuns);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	rowNames = {'both sides alike', 'alternating sides', 'right side only'};
	rowHeight = 1.09/numRows;
	bottoms = 1.01 - rowHeight*(1:numRows);
	rowAxes = cell(1, 3*numRows);                            % per row: the car, heave, and roll on top of heave, with its scale at right
	[rowAxes{:}] = fcn_INTERNAL_makeAxes(demoAxes, [bottoms bottoms bottoms], 0.82*rowHeight*ones(1, 3*numRows));
	allStates = vertcat(waveRuns.States);
	heaveLimit = 1.25*100*max(abs(allStates(:,1)));
	rollLimit = 1.25*180/pi*max(abs(allStates(:,3)));
	for ith_row = 1:numRows
		run = waveRuns(ith_row);
		carAxes = rowAxes{ith_row};
		heaveAxes = rowAxes{numRows + ith_row};
		rollAxes = rowAxes{2*numRows + ith_row};
		plotBox = get(carAxes, 'InnerPosition');
		set(carAxes, 'InnerPosition', [plotBox(1) - 0.05, plotBox(2), 0.32*plotBox(3), plotBox(4)]);
		set([heaveAxes rollAxes], 'InnerPosition', [plotBox(1) + 0.36*plotBox(3), plotBox(2), 0.64*plotBox(3), plotBox(4)]);
		held.Cars(ith_row) = fcn_INTERNAL_drawCar(carAxes, sceneData, colors.Body);
		set(carAxes, 'XTick', [], 'YTick', []);
		title(carAxes, rowNames{ith_row}, 'FontSize', 11);
		title(heaveAxes, sprintf('heave %.1f cm, roll %.1f degrees, each way', 100*run.Amplitudes(1), 180/pi*run.Amplitudes(2)), 'FontSize', 10);
		set(rollAxes, 'YLim', rollLimit*[-1 1], 'YColor', colors.Roll, 'YAxisLocation', 'right', 'Color', 'none', 'XTick', [], 'YGrid', 'off');
		held.RollDots(ith_row) = fcn_INTERNAL_plotWithDot(rollAxes, run.Times, 180/pi*run.States(:,3), colors.Roll, 2.5);
		ylabel(rollAxes, 'roll [deg]');
		set(heaveAxes, 'YLim', heaveLimit*[-1 1], 'YColor', colors.Body);
		held.HeaveDots(ith_row) = fcn_INTERNAL_plotWithDot(heaveAxes, run.Times, 100*run.States(:,1), colors.Body, 2.5);
		ylabel(heaveAxes, 'heave [cm]');
		set([heaveAxes rollAxes], 'XLim', run.Times([1 end])');
		if ith_row < numRows
			set(heaveAxes, 'XTickLabel', []);
		else
			xlabel(heaveAxes, 'Time [s]', 'Interpreter', 'none');
		end
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_row = 1:numRows
	run = waveRuns(ith_row);
	fcn_INTERNAL_moveCar(held.Cars(ith_row), sceneData, run.RoadHeights(now,:), run.States(now,:));
	set(held.HeaveDots(ith_row), 'XData', run.Times(now), 'YData', 100*run.States(now,1));
	set(held.RollDots(ith_row), 'XData', run.Times(now), 'YData', 180/pi*run.States(now,3));
end
end % Ends fcn_INTERNAL_drawWaves

%% fcn_INTERNAL_drawThree
function stepLines = fcn_INTERNAL_drawThree(demoAxes, sceneData, runs, frames, stepIndex, runColors, lineWidths, drawOrder, names)
% Panels 4 and 5, one frame: three cars on top of each other, that differ in one
% thing, and below them the height of the body above each wheel. drawOrder: the
% car with the wide line comes first; its road, wheels and springs are shown
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[rearAxes, nameAxes, leftAxes, rightAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.40 0.40 -0.08 -0.08], [0.64 0.64 0.36 0.36]);
	plotBox = get(rearAxes, 'InnerPosition');
	set(rearAxes, 'InnerPosition', plotBox.*[1 1 0.56 1], 'XTick', [], 'YTick', []);
	set(nameAxes, 'InnerPosition', [plotBox(1) + 0.60*plotBox(3), plotBox(2), 0.40*plotBox(3), plotBox(4)], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
	fcn_INTERNAL_shareWidth(leftAxes, rightAxes);
	sideAxes = [leftAxes rightAxes];
	sideNames = {'body above the LEFT wheel [cm]', 'body above the RIGHT wheel [cm]'};
	allHeights = 100*vertcat(runs.BodyHeights);
	yLimits = [1.2*min(allHeights, [], 'all'), 1.4*max(allHeights, [], 'all')];
	for ith_side = 1:2
		set(sideAxes(ith_side), 'XLim', runs(1).PastBump([min(frames) max(frames)])', 'YLim', yLimits);
		fcn_INTERNAL_markBump(sideAxes(ith_side), sceneData);
	end
	text(nameAxes, 0, 0.88, names{1}, 'FontWeight', 'bold', 'FontSize', 12);
	for ith_run = drawOrder
		run = runs(ith_run);
		thisColor = runColors(ith_run,:);
		held.Cars(ith_run) = fcn_INTERNAL_drawCar(rearAxes, sceneData, thisColor);
		stick = held.Cars(ith_run).Stick;
		set(stick.Body, 'FaceColor', 'none', 'EdgeColor', thisColor, 'LineWidth', lineWidths(ith_run));
		set([stick.Window; stick.Lights], 'Visible', 'off');
		if ith_run ~= drawOrder(1)
			set([held.Cars(ith_run).Road held.Cars(ith_run).RoadLine held.Cars(ith_run).Center], 'Visible', 'off');
			set([stick.Tires; stick.Axles; stick.Springs; stick.DamperRods; stick.DamperTubes], 'Visible', 'off');
		end
		for ith_side = 1:2
			held.Dots(ith_run,ith_side) = fcn_INTERNAL_plotWithDot(sideAxes(ith_side), run.PastBump, 100*run.BodyHeights(:,ith_side), thisColor, lineWidths(ith_run));
		end
		text(nameAxes, 0, 0.88 - 0.13*ith_run, names{1 + ith_run}, 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.85*thisColor);
	end
	for ith_side = 1:2
		text(sideAxes(ith_side), 0.97, 0.97, sideNames{ith_side}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	end
	text(nameAxes, 0, 0.18, {sprintf('%g m/s, motion drawn x%g', sceneData.Speed, sceneData.Gain), 'seen from the rear'}, 'FontSize', 10);
	% Watch here: the left side of the body
	held.Box = rectangle(rearAxes, 'Position', [-1.05, 0.55, 0.62, 0.72], 'EdgeColor', 0.85*colors.Attention, 'LineWidth', 3);
	held.BoxName = text(rearAxes, -0.38, 1.13, 'watch the left', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.55*colors.Attention);
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_run = drawOrder
	run = runs(ith_run);
	fcn_INTERNAL_moveCar(held.Cars(ith_run), sceneData, run.RoadHeights(now,:), run.States(now,:));
	for ith_side = 1:2
		set(held.Dots(ith_run,ith_side), 'XData', run.PastBump(now), 'YData', 100*run.BodyHeights(now,ith_side));
	end
end
end % Ends fcn_INTERNAL_drawThree

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, waveAmplitudes, leftMoves, leftMovesWithBar)
% Panel 6: the main points, each with the numbers that show it
stepLines = {};
colors = fcn_INTERNAL_colors;
textAxes = fcn_INTERNAL_makeAxes(demoAxes, -0.12, 1.12);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 4]);
points = { ...
	'Seen from the rear, a half-car captures heave and roll', ...
	{'4 degrees of freedom: heave, roll and two wheels. The same equations as for pitch, with half the track', 'in place of the distances to the axles.'}, colors.Body; ...
	'Roads alike on both sides heave the car, alternating ones roll it', ...
	{sprintf('Alike: %.1f cm of heave, no roll. Alternating: %.1f degrees of roll, no heave.', 100*waveAmplitudes(1,1), 180/pi*waveAmplitudes(2,2)), ...
	'A bump on one side does both.'}, colors.Roll; ...
	'Roll inertia mass x (half track)^2 separates left and right', ...
	{sprintf('A bump at the right then moves the left side %.0f mm; with half or twice that inertia, up to %.0f and %.0f mm.', leftMoves([2 1 3]))}, colors.Inertias(2,:); ...
	'An anti-roll bar joins left and right again', ...
	{sprintf('With a bar as stiff as a spring, the same bump moves the left side up to %.0f mm.', leftMovesWithBar(3))}, colors.Bars(3,:)};
for ith_point = 1:size(points,1)
	rowMiddle = 4.5 - ith_point;
	rectangle(textAxes, 'Position', [-0.06, rowMiddle - 0.42, 1.12, 0.84], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none', 'Clipping', 'off');
	rectangle(textAxes, 'Position', [-0.06, rowMiddle - 0.42, 0.085, 0.84], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none', 'Clipping', 'off');
	text(textAxes, -0.018, rowMiddle, sprintf('%d', ith_point), 'FontSize', 22, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.05, rowMiddle + 0.20, points{ith_point,1}, 'FontSize', 14, 'FontWeight', 'bold');
	text(textAxes, 0.05, rowMiddle - 0.14, points{ith_point,2}, 'FontSize', 10.5, 'Color', [0.25 0.25 0.25]);
end
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawCar
function carHandles = fcn_INTERNAL_drawCar(rearAxes, sceneData, bodyColor)
% The road and the car on it, at rest, seen from the rear
colors = fcn_INTERNAL_colors;
carHandles.Road = patch(rearAxes, 0, 0, colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
carHandles.RoadLine = plot(rearAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', colors.Road);
carHandles.Stick = fcn_VD_plotVehicleStickFigureRear(sceneData.Vehicle, struct(), ...
	PlotDetails=struct('AxesHandle', rearAxes, 'MotionDrawGain', sceneData.Gain, 'Color', bodyColor));
carHandles.Center = plot(rearAxes, 0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
set(rearAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.2 1.2], 'YLim', [-0.2 1.75]);
fcn_INTERNAL_moveCar(carHandles, sceneData, [0 0], zeros(1,8));
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_moveCar
function fcn_INTERNAL_moveCar(carHandles, sceneData, roadHeights, states)
% Puts a drawn car, and the road under each wheel, where the states say. states
% is one row of fcn_VD_suspensionHalfCarRoll. Road and motion are drawn with the
% same gain
roadAcross = [-1.2; -0.25; 0.25; 1.2];
roadUp = sceneData.Gain*roadHeights([1 1 2 2])';
set(carHandles.Road, 'XData', [roadAcross; 1.2; -1.2], 'YData', [roadUp; -0.5; -0.5]);
set(carHandles.RoadLine, 'XData', roadAcross, 'YData', roadUp);
vehicleStates = struct('BodyHeight', states(1), 'BodyRoll', states(3), 'TireHeights', states([5 7]));
fcn_VD_plotVehicleStickFigureRear(sceneData.Vehicle, vehicleStates, PlotDetails=struct('Handles', carHandles.Stick, 'MotionDrawGain', sceneData.Gain));
set(carHandles.Center, 'YData', sceneData.Vehicle.DistancesCGAboveGround + sceneData.Gain*states(1));
end % Ends fcn_INTERNAL_moveCar

%% fcn_INTERNAL_plotWithDot
function dotHandle = fcn_INTERNAL_plotWithDot(plotAxes, across, up, lineColor, lineWidth)
% A curve that stands still, and the dot that moves along it
plot(plotAxes, across, up, '-', 'LineWidth', lineWidth, 'Color', lineColor, 'Marker', 'none');
dotHandle = plot(plotAxes, across(1), up(1), 'o', 'MarkerSize', lineWidth/2 + 7, 'MarkerFaceColor', lineColor, 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
end % Ends fcn_INTERNAL_plotWithDot

%% fcn_INTERNAL_markBump
function fcn_INTERNAL_markBump(plotAxes, sceneData)
% A gray band where the right wheel is on the bump, and the label of the axis
% along the road
colors = fcn_INTERNAL_colors;
yLimits = get(plotAxes, 'YLim');
patch(plotAxes, sceneData.BumpLength*[0 1 1 0], yLimits([1 1 2 2]), colors.Road, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
set(plotAxes, 'Layer', 'top');
xlabel(plotAxes, 'Distance past the start of the bump [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_markBump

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
% One thing keeps one color through all panels, and green is the good one (Sean,
% D342)
colors.Road = [0.55 0.55 0.55];
colors.Body = [0.85 0.33 0.10];                              % this car, and its heave
colors.Roll = [0.10 0.35 0.75];
colors.Wheels = [0.2 0.2 0.2];                               % also the right tire's force
colors.LeftTire = [0.10 0.60 0.60];
colors.Inertias = [0.62 0.12 0.72; 0.20 0.68 0.30; 0.93 0.10 0.10];  % 0.5, 1 and 2 times mass*(half track)^2
colors.Bars = [0.20 0.68 0.30; 0.95 0.45 0.65; 0.60 0.00 0.15];      % none (the same car as the green one above), then stiffer
colors.Attention = [1.00 0.96 0.55];                         % look here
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
