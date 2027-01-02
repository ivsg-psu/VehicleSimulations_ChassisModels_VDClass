%% script_demo_VD_halfCarPitch
% Demo: a half-car, one stiff body on a front and a rear wheel, at steady
% speed: 4 degrees of freedom, 8 states. Panel 1: its four motions. Panel 2: a
% speed bump, which the rear wheel meets a wheelbase after the front one. Panel
% 3: the same bump at three speeds, with the force on the tire. Panel 4: waves
% that make the car only heave, or only pitch. Panel 5: how the pitch inertia
% decides whether the rear of the body feels what happens in front. Panel 6: with
% pitch inertia mass*a*b the car is two separate quarter-cars. Panel 7: the main
% points. All animations play in real time.
%
% It follows script_demo_VD_quarterCar (W187, D341): the motion comes from
% fcn_VD_suspensionHalfCarPitch, the separate quarter-cars from
% fcn_VD_suspensionQuarterCarFlexibleTire, the drawing from
% fcn_VD_plotVehicleStickFigureSide. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_halfCarPitch.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_halfCarPitch
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_halfCarPitch
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, heave in cm, other small motions in mm,
% angles in degrees (deg), forces in kN and masses in kg.
%
% This script was written on 2026_12_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarPitch
%   % * First write (W187, D341)
%   % * After Sean's first look (T030, D342): says which model it is; plays in
%   %   real time; panel 3 shows forces, over the distance driven; panel 4 has a
%   %   row per wave length; panel 5 lays three inertias over each other; panel 6
%   %   compares mass*a*b with quarter-cars; panel 7, the main points, is new
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarPitch
%   % * Wheels of 39 kg, not 20 (Sean, Q430). Panel 3 and the summary now say that
%   %   heave gets smaller with speed; pitch is largest near 10 m/s
%   % * Panel 7 states only what the panels show (Q435, L042)
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarPitch
%   % * Panel 6 states only what it shows (Q436, L042)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarPitch
%   % * Drives play three times, not five; still panels stay 3 s, not 14 (L044)
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu
% - A panel with the measured pitch inertias of production cars, which lie close
%   % to mass*a*b (W192)


%% Settings for this demo (EDIT HERE)
bodyMass = 612;                      % kg: half of the 2013 Prius' body, an estimate (twice the quarter-car's 306, D320)
wheelMass = 39;                      % kg, each: tire, wheel and hub (Q430)
frontDistance = 1.07;                % m, from the center of mass to the front axle (the Prius' vehicle file)
rearDistance = 1.63;                 % m, and to the rear axle
pitchInertia = 750;                  % kg*m^2, of half the body, panels 2 and 3: an estimate, 0.70 times mass*a*b
inertiaFactors = [0.5 1 2];          % panel 5: pitch inertias, as multiples of mass*a*b. The middle one is panel 6's car
bumpHeight = 0.08;                   % m, panels 2, 3, 5 and 6: a speed bump
bumpLength = 1;                      % m
bumpStation = 10;                    % m, where it begins
bumpSpeeds = [5 10 20];              % m/s, panel 3; panels 2 and 6 use the middle one, panel 5 the first
wavesPerWheelbase = [1 1.5 2 2.5];   % panel 4: how many waves fit between the wheels
waveAmplitude = 0.02;                % m, panel 4: from the middle to the top of a wave
waveFrequency = 1.6;                 % Hz, panel 4: how often a wave passes under each wheel; the speed follows from it
numWavesShown = 8;                   % panel 4: how many waves the plots show
motionDrawGain = 2;                  % heights and angles are drawn this many times larger, the road too
overlayDrawGain = 4;                 % the same for panel 5, where three cars lie on top of each other
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 3;                 % s, how long the still panels 3 and 7 show while playing; to read on, pause (L044)

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_suspensionHalfCarPitch','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: A half-car with 4 degrees of freedom: heave, pitch, two wheels', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_halfCarPitch.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
bumpAcross = linspace(0, 1, 41)';
bumpRoad = [0 0; bumpStation + bumpLength*bumpAcross, bumpHeight/2*(1 - cos(2*pi*bumpAcross)); bumpStation + 200 0];
runsFile = fullfile('Data', 'demoData_halfCarPitch.mat');
resultSettings = struct('carOptions', struct('Mass', bodyMass, 'TireMass', wheelMass, 'FrontDistance', frontDistance, 'RearDistance', rearDistance), ...
	'pitchInertia', pitchInertia, 'inertiaFactors', inertiaFactors, 'bumpRoad', bumpRoad, 'bumpStation', bumpStation, 'bumpSpeeds', bumpSpeeds, ...
	'wavesPerWheelbase', wavesPerWheelbase, 'waveAmplitude', waveAmplitude, 'waveFrequency', waveFrequency, 'numWavesShown', numWavesShown);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
bumpRuns = storedResults.BumpRuns;             % this car over the bump, one run per speed
inertiaRuns = storedResults.InertiaRuns;       % panel 5, one run per inertia, at the slowest speed
separateRun = storedResults.SeparateRun;       % panel 6: inertia mass*a*b, at the middle speed
quarterRun = storedResults.QuarterRun;         % panel 6: two quarter-cars at the middle speed
waveRuns = storedResults.WaveRuns;             % panel 4, one run per wave length

% The numbers the texts give
separateInertia = bodyMass*frontDistance*rearDistance;
wheelbase = frontDistance + rearDistance;
largestPitches = arrayfun(@(run) max(abs(run.States(:,3)))*180/pi, bumpRuns);        % deg
largestHeaves = arrayfun(@(run) 100*max(abs(run.States(:,1))), bumpRuns);            % cm
largestForces = arrayfun(@(run) max(run.TireForces(:,1))/1000, bumpRuns);            % kN, front tire
restForce = bumpRuns(1).TireForces(1,1)/1000;                                        % kN
rearBeforeBump = inertiaRuns(1).PastBump < wheelbase - 0.3;                          % the rear tire is not at the bump yet
rearMoves = arrayfun(@(run) 1000*max(abs(run.BodyHeights(rearBeforeBump,2))), inertiaRuns);   % mm
quarterGap = 1000*max(abs(separateRun.BodyHeights - quarterRun.BodyHeights), [], 'all');      % mm
waveAmplitudes = vertcat(waveRuns.Amplitudes);                                       % [heave in m, pitch in rad]

% Which samples the animations show: from half a second before the bump on.
% Each drive plays three times, since in real time it is over quickly (Sean, L044)
framesFrom = @(run, secondsBefore, secondsAfter) fcn_INTERNAL_pickFrames(run, bumpStation, secondsBefore, secondsAfter, secondsPerFrame);
bumpFrames = framesFrom(bumpRuns(2), 0.5, 1.9);
inertiaFrames = framesFrom(inertiaRuns(1), 0.5, 2.1);
waveFrames = 1:round(secondsPerFrame/(waveRuns(1).Times(2) - waveRuns(1).Times(1))):numel(waveRuns(1).Times);
bumpFrames = repmat(bumpFrames, 1, 3);
inertiaFrames = repmat(inertiaFrames, 1, 3);
waveFrames = repmat(waveFrames, 1, 3);

% What the drawings need. The Prius' outline, from its vehicle file
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
sceneData = struct('Vehicle', vehicleFile.vehicleParameters, 'Gain', motionDrawGain, 'FrontDistance', frontDistance, 'BumpRoad', bumpRoad, ...
	'BumpLength', bumpLength, 'WavesPerWheelbase', wavesPerWheelbase, 'InertiaFactors', inertiaFactors);
sceneData.Vehicle.DistancesCGFromRearAxle = rearDistance;
sceneData.Vehicle.DistancesWheelbase = wheelbase;
overlayData = sceneData;
overlayData.Gain = overlayDrawGain;
% Panel 4's car has its center of mass midway between the wheels
waveData = sceneData;
waveData.FrontDistance = wheelbase/2;
waveData.Vehicle.DistancesCGFromRearAxle = wheelbase/2;

% Panel 1's motions, a second each: heave, pitch, front wheel, rear wheel
secondsOfMotion = (secondsPerFrame:secondsPerFrame:1)';
upAndDown = sin(2*pi*secondsOfMotion);
upOnly = (1 - cos(2*pi*secondsOfMotion))/2;
none = zeros(numel(upAndDown), 1);
shownMotions = [0.06*upAndDown none none none; none 3*pi/180*upAndDown none none; none none 0.06*upOnly none; none none none 0.06*upOnly];   % [m rad m m]
shownMotions = repmat(shownMotions, 3, 1);

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 1: the model in every panel is a half-car with 4 DEGREES OF FREEDOM (8 states). The body, %g kg, heaves and pitches: 2. ' ...
	'Each wheel moves up and down on its own, on a flexible tire: 2 more. Each corner is the 2-degree-of-freedom quarter-car. Motion is drawn %g times larger.'], ...
	bodyMass, motionDrawGain)}, ...
	size(shownMotions,1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawMotions(demoAxes, sceneData, shownMotions, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: a speed bump, %g cm high, at %g m/s, in real time. The front wheel meets it first and lifts the nose; ' ...
	'%.2f s later the rear wheel does, and the nose dips. The button with the minus sign plays it slower.'], 100*bumpHeight, bumpSpeeds(2), wheelbase/bumpSpeeds(2))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawBump(demoAxes, sceneData, bumpRuns(2), bumpFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: the same bump at %g m/s, %g m/s and %g m/s. Faster, the body heaves less: up to %.1f cm, %.1f cm and %.1f cm. It pitches up to %.1f deg, %.1f deg and %.1f deg, most near 10 m/s. But the front tire is ' ...
	'pushed harder: up to %.1f kN, %.1f kN and %.1f kN, from %.1f kN at rest. At 0 kN it is in the air.'], bumpSpeeds, largestHeaves, largestPitches, largestForces, restForce)}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSpeeds(demoAxes, sceneData, bumpRuns)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: waves in the road, in real time. Whole numbers of waves between the wheels lift both together: only heave. ' ...
	'Halves lift one as the other sinks: only pitch. It repeats with every added wave. The center of mass is midway between the wheels here, so the split is clean.'])}, ...
	numel(waveFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawWaves(demoAxes, waveData, waveRuns, waveFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: does the rear feel the front? Three pitch inertias, at %g m/s, in real time. In the yellow part only the front wheel has met the bump. ' ...
	'With mass x a x b the rear stands still (%.0f mm). With half of that, or twice, it moves up to %.0f mm and %.0f mm, in opposite directions.'], ...
	bumpSpeeds(1), rearMoves([2 1 3]))}, ...
	numel(inertiaFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawInertias(demoAxes, overlayData, inertiaRuns, inertiaFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 6: with pitch inertia mass x a x b, the half-car is the same as two separate quarter-cars (squares). The bodies stay within ' ...
	'%.3f mm of each other, at %g m/s, in real time.'], ceil(1000*quarterGap)/1000, bumpSpeeds(2))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawQuarters(demoAxes, sceneData, separateRun, quarterRun, bumpFrames, stepIndex)); ...
	fcn_INTERNAL_makePanel({'Panel 7 (summary): what the half-car shows.'}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, bumpSpeeds, largestHeaves, largestForces, waveAmplitudes, rearMoves))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_halfCarPitch', StartPanel=startPanel, FigureSize=[900 860]);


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
wheelbase = car.FrontDistance + car.RearDistance;
separateInertia = car.Mass*car.FrontDistance*car.RearDistance;
timesAt = @(speed) (0:0.002:settings.bumpStation/speed + max(2.2, 13/speed))';
driveOver = @(speed, inertia) fcn_INTERNAL_drive(settings.bumpRoad, speed, timesAt(speed), settings.bumpStation, [namedargs2cell(car), {'PitchInertia', inertia}]);

% Panels 2 and 3: this car over the bump
for ith_speed = numel(settings.bumpSpeeds):-1:1
	storedResults.BumpRuns(ith_speed) = driveOver(settings.bumpSpeeds(ith_speed), settings.pitchInertia);
end
% Panel 5: the inertias, at the slowest speed
for ith_inertia = numel(settings.inertiaFactors):-1:1
	storedResults.InertiaRuns(ith_inertia) = driveOver(settings.bumpSpeeds(1), settings.inertiaFactors(ith_inertia)*separateInertia);
end

% Panel 6: the car whose ends do not feel each other, and two quarter-cars: one
% in front, and one in the rear that arrives later; each has the body mass its
% wheel carries
speed = settings.bumpSpeeds(2);
storedResults.SeparateRun = driveOver(speed, separateInertia);
delays = [0 wheelbase/speed];
carriedMasses = car.Mass*[car.RearDistance car.FrontDistance]/wheelbase;
for ith_wheel = 1:2
	quarterStates = fcn_VD_suspensionQuarterCarFlexibleTire(settings.bumpRoad, speed, timesAt(speed) - delays(ith_wheel), ...
		Mass=carriedMasses(ith_wheel), TireMass=car.TireMass, TireShape="envelope", FigNum=-1);
	storedResults.QuarterRun.BodyHeights(:,ith_wheel) = quarterStates(:,1);
end

% Panel 4: the waves, with the center of mass midway between the wheels
for ith_wave = numel(settings.wavesPerWheelbase):-1:1
	storedResults.WaveRuns(ith_wave) = fcn_INTERNAL_driveWaves(settings, settings.wavesPerWheelbase(ith_wave), wheelbase);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(road, speed, times, bumpStation, carOptions)
% One drive of the half-car; keeps what the drawings need. PastBump: how far the
% front wheel is past the start of the bump, m
run.Speed = speed;
run.Times = times;
[run.States, results] = fcn_VD_suspensionHalfCarPitch(road, speed, times, carOptions{:}, 'FigNum', -1);
run.BodyHeights = results.BodyHeights;
run.TireForces = results.TireForces;
run.PastBump = speed*times - bumpStation;
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_driveWaves
function run = fcn_INTERNAL_driveWaves(settings, wavesPerWheelbase, wheelbase)
% A drive over waves, at the speed that gives each wheel the same number of
% waves per second. The first waves, in which the start dies out, are cut off.
% Amplitudes: of heave (m) and pitch (rad)
waveLength = wheelbase/wavesPerWheelbase;
speed = settings.waveFrequency*waveLength;
numWavesBefore = 8;
times = (0:0.01:(numWavesBefore + settings.numWavesShown)/settings.waveFrequency)';
stations = (0:waveLength/50:speed*times(end) + 5)';
waveRoad = [stations, settings.waveAmplitude*sin(2*pi*stations/waveLength)];
carOptions = {'Mass', settings.carOptions.Mass, 'TireMass', settings.carOptions.TireMass, 'FrontDistance', wheelbase/2, 'RearDistance', wheelbase/2, 'PitchInertia', settings.pitchInertia};
run = fcn_INTERNAL_drive(waveRoad, speed, times, 0, carOptions);
isShown = times >= numWavesBefore/settings.waveFrequency - 1E-9;
run.Stations = speed*times(isShown);
run.Times = times(isShown) - numWavesBefore/settings.waveFrequency;
run.States = run.States(isShown,:);
run = rmfield(run, {'BodyHeights', 'TireForces', 'PastBump'});
run.Amplitudes = (max(run.States(:,[1 3])) - min(run.States(:,[1 3])))/2;
run.WaveLength = waveLength;
end % Ends fcn_INTERNAL_driveWaves

%% fcn_INTERNAL_pickFrames
function frames = fcn_INTERNAL_pickFrames(run, bumpStation, secondsBefore, secondsAfter, secondsPerFrame)
% The samples to show, one per frame, from before to after the front wheel
% meets the bump
samplesPerFrame = round(secondsPerFrame/(run.Times(2) - run.Times(1)));
arrival = bumpStation/run.Speed;
frames = find(run.Times >= arrival - secondsBefore, 1):samplesPerFrame:find(run.Times <= arrival + secondsAfter, 1, 'last');
end % Ends fcn_INTERNAL_pickFrames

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
levelRoad = [0 0; 1 0];                                      % drawCar goes on level at both ends
motion = shownMotions(stepIndex,:);
states = [motion(1) 0 motion(2) 0 motion(3) 0 motion(4) 0];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[sideAxes, listAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.30 -0.08], [0.70 0.26]);
	held.Car = fcn_INTERNAL_drawCar(sideAxes, [], sceneData, levelRoad, 0, states, colors.Body);
	text(sideAxes, sceneData.FrontDistance, -0.12, 'front wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	text(sideAxes, sceneData.FrontDistance - sceneData.Vehicle.DistancesWheelbase, -0.12, 'rear wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	text(sideAxes, 0.07, sceneData.Vehicle.DistancesCGAboveGround, 'center of mass', 'FontSize', 9);
	set(sideAxes, 'YLim', [-0.22 1.85]);
	xlabel(sideAxes, 'Distance from the center of mass [m]', 'Interpreter', 'none');
	ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
	set(listAxes, 'Visible', 'off', 'XLim', [0 4], 'YLim', [0 1]);
	names = {{'1', 'body: HEAVE', '(up and down)'}, {'2', 'body: PITCH', '(nose up or down)'}, {'3', 'FRONT WHEEL', '(up and down)'}, {'4', 'REAR WHEEL', '(up and down)'}};
	for ith_motion = 4:-1:1
		held.Boxes(ith_motion) = rectangle(listAxes, 'Position', [ith_motion - 0.97, 0.05, 0.94, 0.9], 'Curvature', 0.15, 'EdgeColor', 'none');
		held.Names(ith_motion) = text(listAxes, ith_motion - 0.5, 0.5, names{ith_motion}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_drawCar([], held.Car, sceneData, levelRoad, 0, states, colors.Body);
motionColors = [colors.Body; colors.Pitch; colors.Wheels; colors.Wheels];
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
% Panel 2, one frame: the car on the bump, and below it heave and pitch
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
curves = [100*run.States(:,1), 180/pi*run.States(:,3)];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[sideAxes, heaveAxes, pitchAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.44 -0.08 -0.08], [0.60 0.40 0.40]);
	held.Car = fcn_INTERNAL_drawCar(sideAxes, [], sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), colors.Body);
	fcn_INTERNAL_labelSpeed(sideAxes, run.Speed, sceneData.Gain);
	fcn_INTERNAL_shareWidth(heaveAxes, pitchAxes);
	plotAxes = [heaveAxes pitchAxes];
	curveColors = [colors.Body; colors.Pitch];
	curveNames = {'heave [cm]', 'pitch, nose down [deg]'};
	for ith_curve = 1:2
		set(plotAxes(ith_curve), 'XLim', run.PastBump([min(frames) max(frames)])', 'YLim', max(abs(curves(:,ith_curve)))*[-1.2 1.7]);
		fcn_INTERNAL_markBump(plotAxes(ith_curve), sceneData);
		held.Dots(ith_curve) = fcn_INTERNAL_plotWithDot(plotAxes(ith_curve), run.PastBump, curves(:,ith_curve), curveColors(ith_curve,:), 2.5);
		text(plotAxes(ith_curve), 0.03, 0.97, curveNames{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', curveColors(ith_curve,:));
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_drawCar([], held.Car, sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), colors.Body);
for ith_curve = 1:2
	set(held.Dots(ith_curve), 'XData', run.PastBump(now), 'YData', curves(now,ith_curve));
end
end % Ends fcn_INTERNAL_drawBump

%% fcn_INTERNAL_drawSpeeds
function stepLines = fcn_INTERNAL_drawSpeeds(demoAxes, sceneData, bumpRuns)
% Panel 3: heave, pitch and the force on the front tire at each speed, all
% against where the front wheel is, so the bump is at one place for all speeds
stepLines = {};
colors = fcn_INTERNAL_colors;
[heaveAxes, pitchAxes, forceAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.70 0.33 -0.08], [0.30 0.30 0.34]);
plotAxes = [heaveAxes pitchAxes forceAxes];
curveNames = {'heave [cm]', 'pitch, nose down [deg]', 'force on the front tire [kN]'};
allStates = vertcat(bumpRuns.States);
allForces = vertcat(bumpRuns.TireForces);
yLimits = [100*max(allStates(:,1))*[-0.5 1.25]; 180/pi*max(abs(allStates(:,3)))*[-1.15 1.35]; max(allForces(:,1))/1000*[-0.08 1.12]];
for ith_axes = 1:3
	set(plotAxes(ith_axes), 'XLim', [-1 12], 'XTick', -1:12, 'YLim', yLimits(ith_axes,:));
	fcn_INTERNAL_markBump(plotAxes(ith_axes), sceneData);
end
for ith_speed = 1:3
	run = bumpRuns(ith_speed);
	curves = [100*run.States(:,1), 180/pi*run.States(:,3), run.TireForces(:,1)/1000];
	for ith_axes = 1:3
		plot(plotAxes(ith_axes), run.PastBump, curves(:,ith_axes), '-', 'LineWidth', 2.5, 'Color', colors.Speeds(ith_speed,:));
	end
	text(heaveAxes, 0.98, 0.95 - 0.2*(ith_speed - 1), sprintf('%g m/s', run.Speed), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
		'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12, 'Color', colors.Speeds(ith_speed,:));
end
for ith_axes = 1:3
	text(plotAxes(ith_axes), 0.42, 0.95, curveNames{ith_axes}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
end
set([heaveAxes pitchAxes], 'XTickLabel', []);
xlabel(heaveAxes, '');
xlabel(pitchAxes, '');
xlabel(forceAxes, 'Front wheel past the start of the bump [m]', 'Interpreter', 'none');
bandMiddles = {0.5*sceneData.BumpLength, sceneData.Vehicle.DistancesWheelbase + 0.5*sceneData.BumpLength};
bandNames = {{'front', 'wheel'}, {'rear', 'wheel'}};
labelHeights = [0.93*yLimits(2,2), 0.35*yLimits(2,1)];               % clear of the curves
for ith_wheel = 1:2
	text(pitchAxes, bandMiddles{ith_wheel}, labelHeights(ith_wheel), bandNames{ith_wheel}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 9, 'Color', 0.6*colors.Road);
end
end % Ends fcn_INTERNAL_drawSpeeds

%% fcn_INTERNAL_drawWaves
function stepLines = fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, frames, stepIndex)
% Panel 4, one frame: a row per wave length, the car at left and its heave and
% pitch at right. The curves stand still; a dot moves along each
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
numRows = numel(waveRuns);
held = getappdata(demoAxes, 'demoPanels_held');
isNew = isempty(held);
if isNew
	rowHeight = 1.09/numRows;
	bottoms = 1.01 - rowHeight*(1:numRows);
	rowAxes = cell(1, 3*numRows);                            % per row: the car, heave, and pitch on top of heave, with its scale at right
	[rowAxes{:}] = fcn_INTERNAL_makeAxes(demoAxes, [bottoms bottoms bottoms], 0.80*rowHeight*ones(1, 3*numRows));
	allStates = vertcat(waveRuns.States);
	heaveLimit = 1.25*100*max(abs(allStates(:,1)));
	pitchLimit = 1.25*180/pi*max(abs(allStates(:,3)));
end
for ith_wave = 1:numRows
	run = waveRuns(ith_wave);
	% The road is drawn from its formula, as high as the wheels ride
	stations = (-3:0.03:3)' + run.Stations(now);
	waveRoad = [stations, max(abs(run.States(:,5)))*sin(2*pi*stations/run.WaveLength)];
	curves = [100*run.States(:,1), 180/pi*run.States(:,3)];
	if isNew
		carAxes = rowAxes{ith_wave};
		plotAxes = rowAxes{numRows + ith_wave};
		pitchAxes = rowAxes{2*numRows + ith_wave};
		plotBox = get(carAxes, 'InnerPosition');
		set(carAxes, 'InnerPosition', [plotBox(1) - 0.07, plotBox(2), 0.40*plotBox(3), plotBox(4)]);
		set([plotAxes pitchAxes], 'InnerPosition', [plotBox(1) + 0.42*plotBox(3), plotBox(2), 0.58*plotBox(3), plotBox(4)]);
		held.Cars(ith_wave) = fcn_INTERNAL_drawCar(carAxes, [], sceneData, waveRoad, run.Stations(now), run.States(now,:), colors.Body);
		set(carAxes, 'XTick', [], 'YTick', [], 'YLim', [-0.2 1.65]);
		waveWord = 'waves';
		if sceneData.WavesPerWheelbase(ith_wave) == 1, waveWord = 'wave'; end
		title(carAxes, sprintf('%g %s between the wheels', sceneData.WavesPerWheelbase(ith_wave), waveWord), 'FontSize', 10);
		title(plotAxes, sprintf('heave %.1f cm, pitch %.1f degrees, each way', abs(100*run.Amplitudes(1)), abs(180/pi*run.Amplitudes(2))), 'FontSize', 10);
		set(pitchAxes, 'YLim', pitchLimit*[-1 1], 'YColor', colors.Pitch, 'YAxisLocation', 'right', 'Color', 'none', 'XTick', [], 'YGrid', 'off');
		held.PitchDots(ith_wave) = fcn_INTERNAL_plotWithDot(pitchAxes, run.Times, curves(:,2), colors.Pitch, 2.5);
		ylabel(pitchAxes, 'Pitch [deg]');
		set(plotAxes, 'YLim', heaveLimit*[-1 1], 'YColor', colors.Body);
		held.HeaveDots(ith_wave) = fcn_INTERNAL_plotWithDot(plotAxes, run.Times, curves(:,1), colors.Body, 2.5);
		ylabel(plotAxes, 'Heave [cm]');
		set([plotAxes pitchAxes], 'XLim', run.Times([1 end])');
		if ith_wave < numRows
			set(plotAxes, 'XTickLabel', []);
		else
			xlabel(plotAxes, 'Time [s]', 'Interpreter', 'none');
		end
	else
		fcn_INTERNAL_drawCar([], held.Cars(ith_wave), sceneData, waveRoad, run.Stations(now), run.States(now,:), colors.Body);
		set(held.HeaveDots(ith_wave), 'XData', run.Times(now), 'YData', curves(now,1));
		set(held.PitchDots(ith_wave), 'XData', run.Times(now), 'YData', curves(now,2));
	end
end
if isNew
	setappdata(demoAxes, 'demoPanels_held', held);
	fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, frames, stepIndex);
end
end % Ends fcn_INTERNAL_drawWaves

%% fcn_INTERNAL_drawInertias
function stepLines = fcn_INTERNAL_drawInertias(demoAxes, sceneData, runs, frames, stepIndex)
% Panel 5, one frame: three cars on top of each other, that differ only in pitch
% inertia, and below them the height of the body above each axle
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
lineWidths = [2.5 6 2.5];
drawOrder = [2 1 3];                                         % the wide line first
held = getappdata(demoAxes, 'demoPanels_held');
isNew = isempty(held);
if isNew
	[sideAxes, frontAxes, rearAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.42 -0.08 -0.08], [0.62 0.38 0.38]);
	fcn_INTERNAL_shareWidth(frontAxes, rearAxes);
	endAxes = [frontAxes rearAxes];
	endNames = {'body above the FRONT axle [cm]', 'body above the REAR axle [cm]'};
	allHeights = 100*vertcat(runs.BodyHeights);
	yLimits = [1.2*min(allHeights, [], 'all'), 1.4*max(allHeights, [], 'all')];
	for ith_end = 1:2
		set(endAxes(ith_end), 'XLim', runs(1).PastBump([min(frames) max(frames)])', 'YLim', yLimits);
		onlyFront = [0, sceneData.Vehicle.DistancesWheelbase - 0.3];
		patch(endAxes(ith_end), onlyFront([1 2 2 1]), yLimits([1 1 2 2]), colors.Attention, 'EdgeColor', 'none');
		fcn_INTERNAL_markBump(endAxes(ith_end), sceneData);
		text(endAxes(ith_end), 0.03, 0.97, endNames{ith_end}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	end
end
for ith_run = drawOrder
	run = runs(ith_run);
	thisColor = colors.Inertias(ith_run,:);
	if isNew
		held.Cars(ith_run) = fcn_INTERNAL_drawCar(sideAxes, [], sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), thisColor);
		stick = held.Cars(ith_run).Stick;
		set(stick.Body, 'FaceColor', 'none', 'EdgeColor', thisColor, 'LineWidth', lineWidths(ith_run));
		if ith_run ~= 2
			% One set of road, wheels and springs is enough: the middle car's
			set([held.Cars(ith_run).Road held.Cars(ith_run).RoadLine held.Cars(ith_run).Center], 'Visible', 'off');
			set([stick.Tires; stick.Hubs; stick.Mounts; stick.Springs; stick.DamperRods; stick.DamperTubes], 'Visible', 'off');
		end
		for ith_end = 1:2
			held.Dots(ith_run,ith_end) = fcn_INTERNAL_plotWithDot(endAxes(ith_end), run.PastBump, 100*run.BodyHeights(:,ith_end), thisColor, lineWidths(ith_run));
		end
		text(sideAxes, 2.2, 1.74 - 0.14*(ith_run - 1), sprintf('%g x mass x a x b', sceneData.InertiaFactors(ith_run)), 'FontWeight', 'bold', 'FontSize', 11, ...
			'Color', 0.85*thisColor, 'HorizontalAlignment', 'right');
	else
		fcn_INTERNAL_drawCar([], held.Cars(ith_run), sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), thisColor);
		for ith_end = 1:2
			set(held.Dots(ith_run,ith_end), 'XData', run.PastBump(now), 'YData', 100*run.BodyHeights(now,ith_end));
		end
	end
end
if isNew
	% Watch here: the rear end of the body
	rearAxle = sceneData.FrontDistance - sceneData.Vehicle.DistancesWheelbase;
	held.Box = rectangle(sideAxes, 'Position', [rearAxle - 0.85, 0.52, 1.25, 0.75], 'EdgeColor', 0.85*colors.Attention, 'LineWidth', 3);
	held.BoxName = text(sideAxes, rearAxle + 0.46, 1.1, 'watch the rear', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.55*colors.Attention);
	text(sideAxes, -2.8, 1.74, sprintf('%g m/s', runs(1).Speed), 'FontWeight', 'bold', 'FontSize', 11);
	text(sideAxes, -2.8, 1.60, sprintf('motion drawn x%g', sceneData.Gain), 'FontSize', 9);
	set(sideAxes, 'XTick', [], 'YTick', []);
	setappdata(demoAxes, 'demoPanels_held', held);
end
isOnlyFront = runs(1).PastBump(now) >= 0 && runs(1).PastBump(now) < sceneData.Vehicle.DistancesWheelbase - 0.3;
set([held.Box held.BoxName], 'Visible', isOnlyFront);
end % Ends fcn_INTERNAL_drawInertias

%% fcn_INTERNAL_drawQuarters
function stepLines = fcn_INTERNAL_drawQuarters(demoAxes, sceneData, run, quarterRun, frames, stepIndex)
% Panel 6, one frame: the car, with a square where the body of a separate
% quarter-car would be above each wheel, and below it both ends' heights
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
carColor = colors.Inertias(2,:);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[sideAxes, frontAxes, rearAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.44 -0.08 -0.08], [0.60 0.40 0.40]);
	fcn_INTERNAL_shareWidth(frontAxes, rearAxes);
	held.Car = fcn_INTERNAL_drawCar(sideAxes, [], sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), carColor);
	fcn_INTERNAL_labelSpeed(sideAxes, run.Speed, sceneData.Gain);
	endAxes = [frontAxes rearAxes];
	endNames = {'body above the FRONT axle [cm]', 'body above the REAR axle [cm]'};
	allHeights = 100*[run.BodyHeights; quarterRun.BodyHeights];
	for ith_end = 1:2
		held.Squares(ith_end) = plot(sideAxes, 0, 0, 's', 'MarkerSize', 16, 'LineWidth', 3, 'MarkerEdgeColor', colors.Quarter);
		set(endAxes(ith_end), 'XLim', run.PastBump([min(frames) max(frames)])', 'YLim', [1.2*min(allHeights, [], 'all'), 1.75*max(allHeights, [], 'all')]);
		fcn_INTERNAL_markBump(endAxes(ith_end), sceneData);
		held.QuarterDots(ith_end) = fcn_INTERNAL_plotWithDot(endAxes(ith_end), run.PastBump, 100*quarterRun.BodyHeights(:,ith_end), colors.Quarter, 8);
		held.Dots(ith_end) = fcn_INTERNAL_plotWithDot(endAxes(ith_end), run.PastBump, 100*run.BodyHeights(:,ith_end), carColor, 2.5);
		text(endAxes(ith_end), 0.03, 0.97, endNames{ith_end}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
		text(endAxes(ith_end), 0.03, 0.85, 'half-car', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', 0.85*carColor);
		text(endAxes(ith_end), 0.28, 0.85, 'separate quarter-cars', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', 0.8*colors.Quarter);
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
drawnPoints = fcn_INTERNAL_moveCar(held.Car, sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:));
quarterTops = 0.75 + sceneData.Gain*quarterRun.BodyHeights(now,:);           % m: the drawn body's lower edge at rest, tire radius and spring
for ith_end = 1:2
	set(held.Squares(ith_end), 'XData', drawnPoints.SpringTops(ith_end,1), 'YData', quarterTops(ith_end));
	set(held.QuarterDots(ith_end), 'XData', run.PastBump(now), 'YData', 100*quarterRun.BodyHeights(now,ith_end));
	set(held.Dots(ith_end), 'XData', run.PastBump(now), 'YData', 100*run.BodyHeights(now,ith_end));
end
end % Ends fcn_INTERNAL_drawQuarters

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, bumpSpeeds, largestHeaves, largestForces, waveAmplitudes, rearMoves)
% Panel 7: the main points, each with the numbers that show it
stepLines = {};
colors = fcn_INTERNAL_colors;
textAxes = fcn_INTERNAL_makeAxes(demoAxes, -0.12, 1.12);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 4]);
points = { ...
	'A half-car captures heave and pitch', ...
	{'4 degrees of freedom: heave, pitch and two wheels (panel 1). The quarter-car has no pitch.'}, colors.Body; ...
	'A faster hit lifts the body less, but pushes harder', ...
	{sprintf('From %g m/s to %g m/s: heave %.1f cm to %.1f cm, peak force on the front tire %.1f kN to %.1f kN (panel 3).', bumpSpeeds([1 end]), largestHeaves([1 end]), largestForces([1 end]))}, colors.Speeds(3,:); ...
	'Some roads excite only heave, others only pitch', ...
	{sprintf('Whole waves between the wheels: %.1f cm of heave. Halves: %.1f degrees of pitch (panel 4).', 100*waveAmplitudes(1,1), 180/pi*waveAmplitudes(2,2)), ...
	'This holds when the center of mass is midway between the wheels; otherwise a little of the other remains.'}, colors.Pitch; ...
	'Pitch inertia mass x a x b separates front and rear', ...
	{sprintf('Before its own bump, the rear moves %.0f mm; with half or twice that inertia, up to %.0f mm and %.0f mm (panel 5).', rearMoves([2 1 3]))}, 0.85*colors.Inertias(2,:)};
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
function carHandles = fcn_INTERNAL_drawCar(sideAxes, carHandles, sceneData, road, frontStation, states, bodyColor)
% The road and the car on it, seen from the right; the center of mass stays at 0.
% states is one row of fcn_VD_suspensionHalfCarPitch. Road and motion are
% drawn with the same gain. With carHandles from an earlier call, what is
% there is moved
if isempty(carHandles)
	colors = fcn_INTERNAL_colors;
	carHandles.Road = patch(sideAxes, 0, 0, colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
	carHandles.RoadLine = plot(sideAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', colors.Road);
	carHandles.Stick = fcn_VD_plotVehicleStickFigureSide(sceneData.Vehicle, struct(), ...
		PlotDetails=struct('AxesHandle', sideAxes, 'MotionDrawGain', sceneData.Gain, 'Color', bodyColor));
	carHandles.Center = plot(sideAxes, 0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
	set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.9 2.3], 'YLim', [-0.2 1.85]);
end
fcn_INTERNAL_moveCar(carHandles, sceneData, road, frontStation, states);
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_moveCar
function drawnPoints = fcn_INTERNAL_moveCar(carHandles, sceneData, road, frontStation, states)
% Puts a drawn car, and the road under it, where the states say
roadAcross = (-2.9:0.04:2.3)';
roadUp = sceneData.Gain*interp1([-1000; road(:,1); 2000], road([1 1:end end],2), frontStation - sceneData.FrontDistance + roadAcross);
set(carHandles.Road, 'XData', [roadAcross; roadAcross(end); roadAcross(1)], 'YData', [roadUp; -0.5; -0.5]);
set(carHandles.RoadLine, 'XData', roadAcross, 'YData', roadUp);
vehicleStates = struct('BodyHeight', states(1), 'BodyPitch', states(3), 'TireHeights', states([5 7]));
[~, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(sceneData.Vehicle, vehicleStates, ...
	PlotDetails=struct('Handles', carHandles.Stick, 'MotionDrawGain', sceneData.Gain));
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
% Gray bands where the front wheel, and a wheelbase later the rear wheel, is on
% the bump, and the label of the axis along the road
colors = fcn_INTERNAL_colors;
yLimits = get(plotAxes, 'YLim');
for bandStart = [0 sceneData.Vehicle.DistancesWheelbase]
	patch(plotAxes, bandStart + sceneData.BumpLength*[0 1 1 0], yLimits([1 1 2 2]), colors.Road, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
end
set(plotAxes, 'Layer', 'top');
xlabel(plotAxes, 'Front wheel past the start of the bump [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_markBump

%% fcn_INTERNAL_labelSpeed
function fcn_INTERNAL_labelSpeed(sideAxes, speed, gain)
% The speed and the drawing gain, in the same place in every panel that moves
text(sideAxes, -2.8, 1.7, sprintf('%g m/s', speed), 'FontWeight', 'bold', 'FontSize', 11);
text(sideAxes, 2.2, 1.7, sprintf('motion drawn x%g', gain), 'FontSize', 9, 'HorizontalAlignment', 'right');
set(sideAxes, 'XTick', []);
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_labelSpeed

%% fcn_INTERNAL_shareWidth
function fcn_INTERNAL_shareWidth(leftAxes, rightAxes)
% Two axes side by side in the width of one
plotBox = get(leftAxes, 'InnerPosition');
set(leftAxes, 'InnerPosition', [plotBox(1), plotBox(2), 0.46*plotBox(3), plotBox(4)]);
set(rightAxes, 'InnerPosition', [plotBox(1) + 0.54*plotBox(3), plotBox(2), 0.46*plotBox(3), plotBox(4)]);
end % Ends fcn_INTERNAL_shareWidth

%% fcn_INTERNAL_colors
function colors = fcn_INTERNAL_colors
% One thing keeps one color through all panels
colors.Road = [0.55 0.55 0.55];
colors.Body = [0.85 0.33 0.10];                              % this car, and its heave
colors.Pitch = [0.49 0.18 0.56];
colors.Wheels = [0.2 0.2 0.2];
colors.Speeds = [0.10 0.55 0.55; 0.85 0.33 0.10; 0.25 0.25 0.75];   % the middle one is panel 2's run
colors.Inertias = [0.62 0.12 0.72; 0.20 0.68 0.30; 0.93 0.10 0.10];  % 0.5, 1 and 2 times mass*a*b: green is the good one (Sean, D342)
colors.Quarter = [0.55 0.76 0.95];                           % separate quarter-cars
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
