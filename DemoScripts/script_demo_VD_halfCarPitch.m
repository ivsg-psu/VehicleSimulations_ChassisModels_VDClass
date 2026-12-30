%% script_demo_VD_halfCarPitch
% Demo: a half-car, one stiff body on a front and a rear wheel, at steady
% speed. Panel 1: its two motions, heave (up and down) and pitch (nose up or
% down). Panel 2: a speed bump, which the rear wheel meets a wheelbase after
% the front one. Panel 3: the same bump at three speeds. Panel 4: waves of four
% lengths, whose bumps are under both wheels at once or under one at a time.
% Panel 5: how the pitch inertia decides whether the rear of the body feels
% what happens in front. Panel 6: this car beside two separate quarter-cars.
%
% It follows script_demo_VD_quarterCar (W187, D341): the motion comes from
% fcn_VD_suspensionHalfCarPitch, the separate quarter-cars from
% fcn_VD_suspensionQuarterCarFlexibleTire, the drawing from
% fcn_VD_plotVehicleStickFigureSide. Explained panel by panel in
% Documents/Documentation_VDClass_DemoExplanation_HalfCarPitch.md.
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
%
% This script was written on 2026_12_29 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_halfCarPitch
%   % * First write (W187, D341)

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
bodyMass = 612;                      % kg: half of the 2013 Prius' body, an estimate (twice the quarter-car's 306, D320)
frontDistance = 1.07;                % m, from the center of mass to the front axle (the Prius' vehicle file)
rearDistance = 1.63;                 % m, and to the rear axle
pitchInertia = 750;                  % kg*m^2, of half the body: an estimate, 0.70 times mass*a*b
bumpHeight = 0.08;                   % m, panels 2, 3, 5 and 6: a speed bump
bumpLength = 1;                      % m
bumpStation = 3;                     % m, where it begins
bumpSpeeds = [5 10 20];              % m/s, panel 3; panels 2 and 6 use the middle one, panel 5 the first
wavesPerWheelbase = [1 1.5 2 2.5];   % panel 4: how many waves fit between the wheels
waveAmplitude = 0.02;                % m, panel 4: from the middle to the top of a wave
waveFrequency = 1.6;                 % Hz, panel 4: how often a wave passes under each wheel; the speed follows from it
slowMotion = 5;                      % panels 2, 5 and 6 play this many times slower than real
motionDrawGain = 2;                  % all heights and angles are drawn this many times larger, the road too
secondsPerFrame = 0.12;              % s, panels 2, 5 and 6
secondsPerStill = 9;                 % s, how long the still panel 3 shows while playing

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
goalText = sprintf('%s: A half-car: front and rear wheel, heave and pitch', demoLabel);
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
bumpRoad = [0 0; bumpStation + bumpLength*bumpAcross, bumpHeight/2*(1 - cos(2*pi*bumpAcross)); bumpStation + 100 0];
runsFile = fullfile('Data', 'demoData_halfCarPitch.mat');
resultSettings = struct('carOptions', struct('Mass', bodyMass, 'FrontDistance', frontDistance, 'RearDistance', rearDistance), ...
	'pitchInertia', pitchInertia, 'bumpRoad', bumpRoad, 'bumpSpeeds', bumpSpeeds, 'wavesPerWheelbase', wavesPerWheelbase, ...
	'waveAmplitude', waveAmplitude, 'waveFrequency', waveFrequency);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 20 s");
bumpRuns = storedResults.BumpRuns;             % this car over the bump, one run per speed
separateRun = storedResults.SeparateRun;       % inertia mass*a*b: the ends do not feel each other; the slowest speed
coupledRun = storedResults.CoupledRun;         % twice that inertia
quarterRun = storedResults.QuarterRun;         % two quarter-cars at the middle speed
waveRuns = storedResults.WaveRuns;             % panel 4, one run per wave length
waveSweep = storedResults.WaveSweep;           % panel 4's curves: [waves per wheelbase, heave in cm, pitch in deg]

% The numbers the texts give
separateInertia = bodyMass*frontDistance*rearDistance;
wheelbase = frontDistance + rearDistance;
largestPitches = arrayfun(@(run) max(abs(run.States(:,3)))*180/pi, bumpRuns);        % deg
rearBeforeBump = separateRun.Times < (bumpStation - 0.3 + wheelbase)/bumpSpeeds(1);  % the rear tire is not at the bump yet
rearMoveSeparate = 1000*max(abs(separateRun.BodyHeights(rearBeforeBump,2)));         % mm
rearMoveCoupled = 1000*max(abs(coupledRun.BodyHeights(rearBeforeBump,2)));           % mm
quarterGaps = 1000*max(abs(bumpRuns(2).BodyHeights - quarterRun.BodyHeights));       % mm, [front rear]

% The frames of the animations: which samples they show, and those worth
% jumping to
samplesPerFrame = @(run) round(secondsPerFrame/slowMotion/(run.Times(2) - run.Times(1)));
framesBetween = @(run, firstTime, lastTime) find(run.Times >= firstTime, 1):samplesPerFrame(run):find(run.Times <= lastTime, 1, 'last');
bumpFrames = framesBetween(bumpRuns(2), 0.1, 1.5);
inertiaFrames = framesBetween(separateRun, 0.4, 2);
[~, noseHighest] = min(bumpRuns(2).States(bumpFrames,3));
[~, noseLowest] = max(bumpRuns(2).States(bumpFrames,3));
frontOnly = separateRun.Times(inertiaFrames) < (bumpStation - 0.3 + wheelbase)/bumpSpeeds(1);
[~, rearHighest] = max(coupledRun.BodyHeights(inertiaFrames(frontOnly),2));
[~, farthestApart] = max(abs(bumpRuns(2).BodyHeights(bumpFrames,2) - quarterRun.BodyHeights(bumpFrames,2)));

% What the drawings need. The Prius' outline, from its vehicle file
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
sceneData = struct('Vehicle', vehicleFile.vehicleParameters, 'Gain', motionDrawGain, 'FrontDistance', frontDistance, 'BumpRoad', bumpRoad, ...
	'WavesPerWheelbase', wavesPerWheelbase, 'BodyMass', bodyMass, 'SeparateInertia', separateInertia);

% Panel 1's motion: heave, then pitch, each up and down once
motionShape = sin(2*pi*(0:20)/20)';
shownMotions = [0.06*motionShape, zeros(21,1); zeros(21,1), 3*pi/180*motionShape];       % [m rad]

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({sprintf(['1. One side of a car: half the body (%g kg) on its front and rear wheel. The body has two motions, not one: ' ...
	'heave, up and down, and pitch, nose up or down. All motion in this demo is drawn %g times larger than it is.'], bodyMass, motionDrawGain)}, ...
	size(shownMotions,1), 0.15, @(demoAxes, stepIndex) fcn_INTERNAL_drawMotions(demoAxes, sceneData, shownMotions, stepIndex), []); ...
	fcn_INTERNAL_makePanel({sprintf(['2. A speed bump, %g cm high, at %g m/s and %g times slower than real. The front wheel meets it first and lifts the nose; ' ...
	'%.2f s later the rear wheel does, and the nose dips.'], 100*bumpHeight, bumpSpeeds(2), slowMotion, wheelbase/bumpSpeeds(2))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawBump(demoAxes, sceneData, bumpRuns(2), bumpFrames, stepIndex), ...
	sort([noseHighest noseLowest])); ...
	fcn_INTERNAL_makePanel({sprintf(['3. The same bump at %g, %g and %g m/s. The largest pitch is %.1f, %.1f and %.1f degrees: at higher speed the bump is ' ...
	'over before the body can follow.'], bumpSpeeds, largestPitches)}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSpeeds(demoAxes, sceneData, bumpRuns), []); ...
	fcn_INTERNAL_makePanel({sprintf(['4. Waves, with %g, %g, %g and %g of them between the wheels. Whole numbers lift both wheels together: heave. ' ...
	'Halves lift one as the other sinks: pitch. It repeats with every added wave. Always %g waves per second.'], wavesPerWheelbase, waveFrequency)}, ...
	24, 0.35, @(demoAxes, stepIndex) fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, waveSweep, waveFrequency, stepIndex), []); ...
	fcn_INTERNAL_makePanel({sprintf(['5. Does the rear feel the front? With pitch inertia mass x a x b (%.0f kg m^2), no: before its own wheel reaches the bump, ' ...
	'the rear of the body moves %.0f mm. With twice that inertia it moves up to %.0f mm, the same way as the front.'], separateInertia, rearMoveSeparate, rearMoveCoupled)}, ...
	numel(inertiaFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawInertias(demoAxes, sceneData, separateRun, coupledRun, inertiaFrames, stepIndex), ...
	rearHighest); ...
	fcn_INTERNAL_makePanel({sprintf(['6. This car''s inertia is %.2f x mass x a x b, so its ends do feel each other. Squares: the bodies of two separate ' ...
	'quarter-cars. The body gets up to %.0f mm away from them in front, and %.0f mm in the rear.'], pitchInertia/separateInertia, quarterGaps)}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawQuarters(demoAxes, sceneData, bumpRuns(2), quarterRun, bumpFrames, stepIndex), ...
	farthestApart)];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_halfCarPitch', StartPanel=startPanel);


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
times = (0:0.004:3)';
driveOver = @(road, speed, runTimes, inertia) fcn_INTERNAL_drive(road, speed, runTimes, [namedargs2cell(car), {'PitchInertia', inertia}]);

% Panels 2, 3 and 6: this car over the bump
for ith_speed = numel(settings.bumpSpeeds):-1:1
	storedResults.BumpRuns(ith_speed) = driveOver(settings.bumpRoad, settings.bumpSpeeds(ith_speed), times, settings.pitchInertia);
end
% Panel 5: the two inertias, at the slowest speed
storedResults.SeparateRun = driveOver(settings.bumpRoad, settings.bumpSpeeds(1), times, separateInertia);
storedResults.CoupledRun = driveOver(settings.bumpRoad, settings.bumpSpeeds(1), times, 2*separateInertia);

% Panel 6: a quarter-car in front, and one in the rear that arrives later;
% each has the body mass its wheel carries
speed = settings.bumpSpeeds(2);
delays = [0 wheelbase/speed];
carriedMasses = car.Mass*[car.RearDistance car.FrontDistance]/wheelbase;
for ith_wheel = 1:2
	quarterStates = fcn_VD_suspensionQuarterCarFlexibleTire(settings.bumpRoad, speed, times - delays(ith_wheel), ...
		Mass=carriedMasses(ith_wheel), TireShape="envelope", FigNum=-1);
	storedResults.QuarterRun.BodyHeights(:,ith_wheel) = quarterStates(:,1);
end

% Panel 4: the waves, long enough for the start to die out. Then more wave
% lengths, for the curves
for ith_wave = numel(settings.wavesPerWheelbase):-1:1
	storedResults.WaveRuns(ith_wave) = fcn_INTERNAL_driveWaves(settings, settings.wavesPerWheelbase(ith_wave), wheelbase);
end
sweepWaves = (0.5:0.1:3)';
storedResults.WaveSweep = [sweepWaves zeros(numel(sweepWaves), 2)];
for ith_wave = 1:numel(sweepWaves)
	run = fcn_INTERNAL_driveWaves(settings, sweepWaves(ith_wave), wheelbase);
	storedResults.WaveSweep(ith_wave,2:3) = [100*run.Amplitudes(1), 180/pi*run.Amplitudes(2)];
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(road, speed, times, carOptions)
% One drive of the half-car; keeps what the drawings need
run.Speed = speed;
run.Times = times;
[run.States, results] = fcn_VD_suspensionHalfCarPitch(road, speed, times, carOptions{:}, 'FigNum', -1);
run.BodyHeights = results.BodyHeights;
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_driveWaves
function run = fcn_INTERNAL_driveWaves(settings, wavesPerWheelbase, wheelbase)
% A drive over waves, at the speed that gives each wheel the same number of
% waves per second. Amplitudes: of heave (m) and pitch (rad), from the last 2
% waves, when the start has died out
waveLength = wheelbase/wavesPerWheelbase;
speed = settings.waveFrequency*waveLength;
numWaves = 8;
times = (0:0.01:numWaves/settings.waveFrequency)';
stations = (0:waveLength/50:speed*times(end) + 5)';
waveRoad = [stations, settings.waveAmplitude*sin(2*pi*stations/waveLength)];
run = fcn_INTERNAL_drive(waveRoad, speed, times, [namedargs2cell(settings.carOptions), {'PitchInertia', settings.pitchInertia}]);
isSettled = times > times(end) - 2/settings.waveFrequency;
run.Amplitudes = (max(run.States(isSettled,[1 3])) - min(run.States(isSettled,[1 3])))/2;
run.WaveLength = waveLength;
end % Ends fcn_INTERNAL_driveWaves

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction, markSteps)
% One panel, with the fields fcn_VD_demoPanels reads; markSteps are the
% steps worth jumping to, shown as blue ticks on the progress bar
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
panel.Marks = markSteps;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_drawMotions
function stepLines = fcn_INTERNAL_drawMotions(demoAxes, sceneData, shownMotions, stepIndex)
% Panel 1, one frame: the car on a level road, in heave or in pitch
stepLines = {};
colors = fcn_INTERNAL_colors;
sideAxes = fcn_INTERNAL_makeAxes(demoAxes, 0.15, 0.80);
heave = shownMotions(stepIndex,1);
pitch = shownMotions(stepIndex,2);
levelRoad = [0 0; 1 0];                                      % drawCar goes on level at both ends
fcn_INTERNAL_drawCar(sideAxes, sceneData, levelRoad, 0, [heave 0 pitch 0 0 0 0 0], colors.Body);
if stepIndex <= size(shownMotions,1)/2
	text(sideAxes, 0, 1.95, sprintf('HEAVE: %+.0f cm', 100*heave), 'Color', colors.Body, 'FontWeight', 'bold', 'FontSize', 14, 'HorizontalAlignment', 'center');
else
	text(sideAxes, 0, 1.95, sprintf('PITCH: %+.0f degrees (+ is nose down)', 180/pi*pitch), 'Color', colors.Pitch, 'FontWeight', 'bold', 'FontSize', 14, 'HorizontalAlignment', 'center');
end
text(sideAxes, sceneData.FrontDistance, -0.13, 'front wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(sideAxes, sceneData.FrontDistance - sceneData.Vehicle.DistancesWheelbase, -0.13, 'rear wheel', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
set(sideAxes, 'YLim', [-0.25 2.15]);
xlabel(sideAxes, 'Distance from the center of mass [m]', 'Interpreter', 'none');
ylabel(sideAxes, 'Height [m]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawMotions

%% fcn_INTERNAL_drawBump
function stepLines = fcn_INTERNAL_drawBump(demoAxes, sceneData, run, frames, stepIndex)
% Panel 2, one frame: the car on the bump, and below it heave and pitch up to
% this moment
stepLines = {};
colors = fcn_INTERNAL_colors;
[sideAxes, heaveAxes, pitchAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.46 0 0], [0.58 0.34 0.34]);
now = frames(stepIndex);
fcn_INTERNAL_drawCar(sideAxes, sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), colors.Body);
fcn_INTERNAL_labelSpeed(sideAxes, run.Speed, sceneData.Gain);
fcn_INTERNAL_shareWidth(heaveAxes, pitchAxes);
soFar = 1:now;
curves = [100*run.States(:,1), 180/pi*run.States(:,3)];
curveColors = [colors.Body; colors.Pitch];
curveNames = {'heave [cm]', 'pitch, nose down [deg]'};
plotAxes = [heaveAxes pitchAxes];
for ith_curve = 1:2
	plot(plotAxes(ith_curve), run.Times(soFar), curves(soFar,ith_curve), '-', 'LineWidth', 2.5, 'Color', curveColors(ith_curve,:));
	plot(plotAxes(ith_curve), run.Times(now), curves(now,ith_curve), 'o', 'MarkerSize', 7, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
	set(plotAxes(ith_curve), 'XLim', run.Times(frames([1 end]))', 'YLim', max(abs(curves(:,ith_curve)))*[-1.2 1.6]);
	text(plotAxes(ith_curve), 0.03, 0.96, curveNames{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', curveColors(ith_curve,:));
	xlabel(plotAxes(ith_curve), 'Time [s]', 'Interpreter', 'none');
end
end % Ends fcn_INTERNAL_drawBump

%% fcn_INTERNAL_drawSpeeds
function stepLines = fcn_INTERNAL_drawSpeeds(demoAxes, sceneData, bumpRuns)
% Panel 3: the car at its largest pitch at each speed, and below it heave and
% pitch over the distance driven, so the bump is at one place for all speeds
stepLines = {};
colors = fcn_INTERNAL_colors;
[car1Axes, car2Axes, car3Axes, heaveAxes, pitchAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.62 0.62 0.62 0 0], [0.4 0.4 0.4 0.46 0.46]);
carAxes = [car1Axes car2Axes car3Axes];
fcn_INTERNAL_shareWidth(heaveAxes, pitchAxes);
plotBox = get(car1Axes, 'InnerPosition');
for ith_speed = 1:3
	run = bumpRuns(ith_speed);
	thisAxes = carAxes(ith_speed);
	set(thisAxes, 'InnerPosition', [plotBox(1) + (ith_speed - 1)*0.345*plotBox(3), plotBox(2), 0.31*plotBox(3), plotBox(4)]);
	[~, now] = max(abs(run.States(:,3)));
	fcn_INTERNAL_drawCar(thisAxes, sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), colors.Speeds(ith_speed,:));
	set(thisAxes, 'XTick', [], 'YTick', []);
	title(thisAxes, sprintf('%g m/s: %+.1f deg', run.Speed, 180/pi*run.States(now,3)), 'Color', colors.Speeds(ith_speed,:), 'FontSize', 11);
	plot(heaveAxes, run.Times, 100*run.States(:,1), '-', 'LineWidth', 2.5, 'Color', colors.Speeds(ith_speed,:));
	plot(pitchAxes, run.Times, 180/pi*run.States(:,3), '-', 'LineWidth', 2.5, 'Color', colors.Speeds(ith_speed,:));
	text(heaveAxes, 0.97, 0.95 - 0.1*(ith_speed - 1), sprintf('%g m/s', run.Speed), 'Units', 'normalized', 'HorizontalAlignment', 'right', ...
		'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', colors.Speeds(ith_speed,:));
end
allStates = vertcat(bumpRuns.States);
set(heaveAxes, 'XLim', [0 2.5], 'YLim', 100*max(abs(allStates(:,1)))*[-0.6 1.3]);
set(pitchAxes, 'XLim', [0 2.5], 'YLim', 180/pi*max(abs(allStates(:,3)))*[-1.2 1.4]);
ylabel(heaveAxes, 'Heave [cm]', 'Interpreter', 'none');
ylabel(pitchAxes, 'Pitch, nose down [deg]', 'Interpreter', 'none');
xlabel(heaveAxes, 'Time [s]', 'Interpreter', 'none');
xlabel(pitchAxes, 'Time [s]', 'Interpreter', 'none');
end % Ends fcn_INTERNAL_drawSpeeds

%% fcn_INTERNAL_drawWaves
function stepLines = fcn_INTERNAL_drawWaves(demoAxes, sceneData, waveRuns, waveSweep, waveFrequency, stepIndex)
% Panel 4, one frame: the car on waves of four lengths, all at the same moment
% of their wave, and below it how large heave and pitch get
stepLines = {};
colors = fcn_INTERNAL_colors;
[car1Axes, car2Axes, car3Axes, car4Axes, heaveAxes, pitchAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.71 0.71 0.39 0.39 0 0], [0.27 0.27 0.27 0.27 0.27 0.27]);
carAxes = [car1Axes car2Axes car3Axes car4Axes];
plotBox = get(car1Axes, 'InnerPosition');
for ith_wave = 1:4
	run = waveRuns(ith_wave);
	thisAxes = carAxes(ith_wave);
	thisBox = get(thisAxes, 'InnerPosition');
	set(thisAxes, 'InnerPosition', [plotBox(1) + mod(ith_wave - 1, 2)*0.52*plotBox(3), thisBox(2), 0.48*plotBox(3), thisBox(4)]);
	% The last 2 waves of the run, 12 frames each
	[~, now] = min(abs(run.Times - (run.Times(end) - (24 - stepIndex)/12/waveFrequency)));
	stations = (-3:0.02:3)' + run.Speed*run.Times(now);
	% The road is drawn from its formula, so it goes on past the run's end
	waveHeight = max(abs(run.States(end-50:end,5)));
	waveRoad = [stations, waveHeight*sin(2*pi*stations/run.WaveLength)];
	fcn_INTERNAL_drawCar(thisAxes, sceneData, waveRoad, run.Speed*run.Times(now), run.States(now,:), colors.Body);
	set(thisAxes, 'XTick', [], 'YTick', [], 'YLim', [-0.2 1.75]);
	title(thisAxes, sprintf('waves: %g, heave %.1f cm, pitch %.1f deg', sceneData.WavesPerWheelbase(ith_wave), 100*run.Amplitudes(1), 180/pi*run.Amplitudes(2)), 'FontSize', 10);
end
fcn_INTERNAL_shareWidth(heaveAxes, pitchAxes);
plotAxes = [heaveAxes pitchAxes];
curveColors = [colors.Body; colors.Pitch];
curveNames = {'heave, each way [cm]', 'pitch, each way [deg]'};
amplitudes = vertcat(waveRuns.Amplitudes).*[100 180/pi];
for ith_curve = 1:2
	plot(plotAxes(ith_curve), waveSweep(:,1), waveSweep(:,1 + ith_curve), '-', 'LineWidth', 2.5, 'Color', curveColors(ith_curve,:));
	plot(plotAxes(ith_curve), sceneData.WavesPerWheelbase, amplitudes(:,ith_curve), 'o', 'MarkerSize', 8, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
	set(plotAxes(ith_curve), 'XLim', waveSweep([1 end],1)', 'XTick', 0.5:0.5:3, 'YLim', [0 1.45*max(waveSweep(:,1 + ith_curve))]);
	text(plotAxes(ith_curve), 0.03, 0.95, curveNames{ith_curve}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', curveColors(ith_curve,:));
	xlabel(plotAxes(ith_curve), 'Waves between the wheels', 'Interpreter', 'none');
end
end % Ends fcn_INTERNAL_drawWaves

%% fcn_INTERNAL_drawInertias
function stepLines = fcn_INTERNAL_drawInertias(demoAxes, sceneData, separateRun, coupledRun, frames, stepIndex)
% Panel 5, one frame: the two cars, that differ only in pitch inertia, and
% below them the height of the body above the front and above the rear axle
stepLines = {};
colors = fcn_INTERNAL_colors;
[separateAxes, coupledAxes, frontAxes, rearAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.55 0.55 0 0], [0.45 0.45 0.42 0.42]);
fcn_INTERNAL_shareWidth(separateAxes, coupledAxes);
fcn_INTERNAL_shareWidth(frontAxes, rearAxes);
now = frames(stepIndex);
runs = {separateRun, coupledRun};
carAxes = [separateAxes coupledAxes];
runColors = [colors.Separate; colors.Coupled];
runNames = {'mass x a x b', '2 x mass x a x b'};
lineWidths = [6 2.5];
endAxes = [frontAxes rearAxes];
endNames = {'body above the FRONT axle [cm]', 'body above the REAR axle [cm]'};
soFar = 1:now;
allHeights = 100*[separateRun.BodyHeights; coupledRun.BodyHeights];
for ith_run = 1:2
	run = runs{ith_run};
	fcn_INTERNAL_drawCar(carAxes(ith_run), sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), runColors(ith_run,:));
	set(carAxes(ith_run), 'XTick', [], 'YTick', []);
	title(carAxes(ith_run), ['inertia: ' runNames{ith_run}], 'Color', 0.8*runColors(ith_run,:), 'FontSize', 11);
	for ith_end = 1:2
		plot(endAxes(ith_end), run.Times(soFar), 100*run.BodyHeights(soFar,ith_end), '-', 'LineWidth', lineWidths(ith_run), 'Color', runColors(ith_run,:));
	end
end
rearArrival = (sceneData.BumpRoad(2,1) - 0.3 + sceneData.Vehicle.DistancesWheelbase)/separateRun.Speed;
for ith_end = 1:2
	set(endAxes(ith_end), 'XLim', separateRun.Times(frames([1 end]))', 'YLim', [1.2*min(allHeights, [], 'all'), 1.45*max(allHeights, [], 'all')]);
	text(endAxes(ith_end), 0.03, 0.96, endNames{ith_end}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	xlabel(endAxes(ith_end), 'Time [s]', 'Interpreter', 'none');
end
if separateRun.Times(now) >= rearArrival
	plot(rearAxes, rearArrival*[1 1], get(rearAxes, 'YLim').*[1 0.6], '-', 'LineWidth', 1.5, 'Color', colors.Road);
	text(rearAxes, rearArrival - 0.02, 0.6*max(allHeights, [], 'all'), {'rear tire', 'at the bump'}, 'FontSize', 9, 'Color', 0.6*colors.Road, 'HorizontalAlignment', 'right');
end
end % Ends fcn_INTERNAL_drawInertias

%% fcn_INTERNAL_drawQuarters
function stepLines = fcn_INTERNAL_drawQuarters(demoAxes, sceneData, run, quarterRun, frames, stepIndex)
% Panel 6, one frame: the car, with a square where the body of a separate
% quarter-car would be above each wheel, and below it both ends' heights
stepLines = {};
colors = fcn_INTERNAL_colors;
[sideAxes, frontAxes, rearAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.46 0 0], [0.58 0.34 0.34]);
fcn_INTERNAL_shareWidth(frontAxes, rearAxes);
now = frames(stepIndex);
drawnPoints = fcn_INTERNAL_drawCar(sideAxes, sceneData, sceneData.BumpRoad, run.Speed*run.Times(now), run.States(now,:), colors.Body);
fcn_INTERNAL_labelSpeed(sideAxes, run.Speed, sceneData.Gain);
quarterTops = 0.75 + sceneData.Gain*quarterRun.BodyHeights(now,:);           % m: the drawn body's lower edge at rest, tire radius and spring
endAxes = [frontAxes rearAxes];
endNames = {'body above the FRONT axle [cm]', 'body above the REAR axle [cm]'};
allHeights = 100*[run.BodyHeights; quarterRun.BodyHeights];
soFar = 1:now;
for ith_end = 1:2
	plot(sideAxes, drawnPoints.SpringTops(ith_end,1), quarterTops(ith_end), 's', 'MarkerSize', 14, 'LineWidth', 2.5, 'MarkerEdgeColor', colors.Quarter);
	plot(endAxes(ith_end), run.Times(soFar), 100*quarterRun.BodyHeights(soFar,ith_end), '-', 'LineWidth', 6, 'Color', colors.Quarter);
	plot(endAxes(ith_end), run.Times(soFar), 100*run.BodyHeights(soFar,ith_end), '-', 'LineWidth', 2.5, 'Color', colors.Body);
	set(endAxes(ith_end), 'XLim', run.Times(frames([1 end]))', 'YLim', [1.2*min(allHeights, [], 'all'), 1.7*max(allHeights, [], 'all')]);
	text(endAxes(ith_end), 0.03, 0.96, endNames{ith_end}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	xlabel(endAxes(ith_end), 'Time [s]', 'Interpreter', 'none');
end
text(rearAxes, 0.03, 0.82, 'this car', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', colors.Body);
text(rearAxes, 0.33, 0.82, 'separate quarter-cars', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'Color', 0.75*colors.Quarter);
end % Ends fcn_INTERNAL_drawQuarters

%% fcn_INTERNAL_drawCar
function drawnPoints = fcn_INTERNAL_drawCar(sideAxes, sceneData, road, frontStation, states, bodyColor)
% The road and the car on it, seen from the right; the center of mass stays at 0.
% states is one row of fcn_VD_suspensionHalfCarPitch. Road and motion are
% drawn with the same gain
colors = fcn_INTERNAL_colors;
roadAcross = (-2.9:0.02:2.3)';
roadUp = sceneData.Gain*interp1([-1000; road(:,1); 2000], road([1 1:end end],2), frontStation - sceneData.FrontDistance + roadAcross);
patch(sideAxes, [roadAcross; roadAcross(end); roadAcross(1)], [roadUp; -0.5; -0.5], colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, roadAcross, roadUp, '-', 'LineWidth', 2.5, 'Color', colors.Road);
vehicleStates = struct('BodyHeight', states(1), 'BodyPitch', states(3), 'TireHeights', states([5 7]));
[~, drawnPoints] = fcn_VD_plotVehicleStickFigureSide(sceneData.Vehicle, vehicleStates, ...
	PlotDetails=struct('AxesHandle', sideAxes, 'MotionDrawGain', sceneData.Gain, 'Color', bodyColor));
plot(sideAxes, 0, sceneData.Vehicle.DistancesCGAboveGround + sceneData.Gain*states(1), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-2.9 2.3], 'YLim', [-0.2 1.85]);
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_labelSpeed
function fcn_INTERNAL_labelSpeed(sideAxes, speed, gain)
% The speed and the drawing gain, in the same place in every panel that moves
text(sideAxes, -2.8, 1.7, sprintf('%g m/s', speed), 'FontWeight', 'bold', 'FontSize', 11);
text(sideAxes, 2.2, 1.7, sprintf('motion drawn x%g', gain), 'FontSize', 9, 'HorizontalAlignment', 'right');
xlabel(sideAxes, 'Distance from the center of mass [m]', 'Interpreter', 'none');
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
colors.Speeds = [0.10 0.55 0.55; 0.85 0.33 0.10; 0.25 0.25 0.75];   % the middle one is panel 2's run
colors.Separate = [0.95 0.75 0.35];                          % inertia mass*a*b
colors.Coupled = [0.60 0.10 0.25];                           % twice that
colors.Quarter = [0.62 0.80 0.95];                           % separate quarter-cars
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_makeAxes
function varargout = fcn_INTERNAL_makeAxes(demoAxes, bottoms, heights)
% New axes in the place of the navigator's own, one output each; bottoms and
% heights are fractions of the navigator's plot box. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next step
% (fcn_VD_demoPanels, DrawFcn).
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
