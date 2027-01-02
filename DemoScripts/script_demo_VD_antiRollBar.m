%% script_demo_VD_antiRollBar
% Demo: what anti-roll bars do to a car, on the four-wheel car with 14 degrees
% of freedom. Panel 1: what the bar is, and when it pushes. Panel 2: a steady
% turn without a bar, and with two that differ in stiffness. Panel 3: steering
% from side to side, more and more. Panel 4: a bar only in front, or only at the
% rear, changes how the car turns. Panel 5: a bump under the right wheels.
% Panel 6: the main points. All animations play in real time.
%
% It follows script_demo_VD_dt14dofSuspension, the same car without bars (W196,
% Q438): the motion comes from fcn_VD_dt14dofRK4, the drawing from
% fcn_VD_plotVehicleStickFigureRear. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_antiRollBar.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_antiRollBar
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_antiRollBar
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, angles in degrees (deg), turning in
% degrees per second (deg/s), forces in kN and accelerations in g (9.81 m/s^2).
%
% This script was written on 2026_12_31 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_antiRollBar
%   % * First write (W196, D357, Q438). Its panel 5 was in
%   %   script_demo_VD_halfCarRoll, on the half-car
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_antiRollBar
%   % * Every sequence plays once; the still panel stays 3 s, not 16 (L044)
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
barFactors = [0 0.5 1];              % panels 2, 3 and 5: stiffness of the bars, as multiples of a spring at the same axle
turnSpeed = 20;                      % m/s, panels 2 to 4
turnSteering = 2;                    % deg at the front wheels, to the left, panel 2
swingLargest = 8;                    % deg, panel 3: how far the steering from side to side grows
swingFrequency = 0.5;                % Hz, of that steering
axleSteering = 3;                    % deg, to the left, panel 4: a sharper turn, where front and rear bars differ more
axleTime = 7;                        % s, how long panel 4's drive is
bumpHeight = 0.08;                   % m, panel 5: a bump under the right wheels
bumpLength = 1;                      % m
bumpStation = 8;                     % m, where it begins
bumpSpeed = 10;                      % m/s, panel 5
friction = 0.75;                     % dry asphalt (fcn_VD_roadFrictionCoefficient)
motionDrawGain = 2;                  % heights and angles are drawn this many times larger, the road too
carDrawGain = 2;                     % panel 4: the cars on the map are drawn this many times larger
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 3;                 % s, how long the still panel 6 shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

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
goalText = sprintf('%s: What anti-roll bars do, in turns and over a bump', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_antiRollBar.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_antiRollBar.mat');
resultSettings = struct('vehicleParameters', prius, 'barFactors', barFactors, 'turnSpeed', turnSpeed, 'turnSteering', turnSteering, ...
	'swingLargest', swingLargest, 'swingFrequency', swingFrequency, 'axleSteering', axleSteering, 'axleTime', axleTime, ...
	'bumpHeight', bumpHeight, 'bumpLength', bumpLength, 'bumpStation', bumpStation, 'bumpSpeed', bumpSpeed, 'friction', friction);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 1 min");
turnRuns = storedResults.TurnRuns;             % panel 2, one run per bar
swingRuns = storedResults.SwingRuns;           % panel 3, one run per bar
axleRuns = storedResults.AxleRuns;             % panel 4: no bar, only in front, only at the rear
bumpRuns = storedResults.BumpRuns;             % panel 5, one run per bar

% The numbers the texts give
turnRolls = arrayfun(@(run) 180/pi*abs(run.States(end,13)), turnRuns);                % deg, at the end of the steady turn
turnSideways = arrayfun(@(run) run.Acceleration(end,2)/9.81, turnRuns);               % g
swingRolls = arrayfun(@(run) 180/pi*max(abs(run.States(:,13))), swingRuns);           % deg
smallestLoads = arrayfun(@(run) min(run.TireForces, [], 'all')/1000, swingRuns);      % kN
axleYawRates = arrayfun(@(run) 180/pi*run.States(end,6), axleRuns);                   % deg/s, at the end
bumpRolls = arrayfun(@(run) 180/pi*max(abs(run.States(:,13))), bumpRuns);             % deg

% Which samples the animations show, in real time. Each drive plays once, then
% stands still for a moment (L044)
holdAtEnd = @(frames) [frames, repmat(frames(end), 1, round(secondsAtEnd/secondsPerFrame))];
frameEvery = @(run, first, last) find(run.Times >= first, 1):round(secondsPerFrame/(run.Times(2) - run.Times(1))):find(run.Times <= last + 1E-9, 1, 'last');
turnFrames = holdAtEnd(frameEvery(turnRuns(1), 0, Inf));
swingFrames = holdAtEnd(frameEvery(swingRuns(1), 0, Inf));
axleFrames = holdAtEnd(frameEvery(axleRuns(1), 0, Inf));
bumpArrival = (bumpStation - prius.DistancesWheelbase + prius.DistancesCGFromRearAxle)/bumpSpeed;                    % s, front wheels
bumpFrames = holdAtEnd(frameEvery(bumpRuns(1), bumpArrival - 0.4, bumpArrival + 2));

% What the drawings need
colors = fcn_INTERNAL_colors;
scene = struct('Vehicle', prius, 'Gain', motionDrawGain, 'CarGain', carDrawGain, 'BumpStation', bumpStation, 'BumpLength', bumpLength);
barNames = arrayfun(@(factor) sprintf('bars %g x as stiff as a spring', factor), barFactors, 'UniformOutput', false);
barNames{barFactors == 0} = 'no bar';
barNames{barFactors == 1} = 'bars as stiff as a spring';
axleNames = {'no bar', 'a bar only in FRONT', 'a bar only at the REAR'};
rollOf = @(runs) arrayfun(@(run) 180/pi*run.States(:,13), runs, 'UniformOutput', false);

% Panel 1's motions, one after the other: [body's height, its roll, left wheel, right wheel]
secondsOfMotion = (secondsPerFrame:secondsPerFrame:2)';
upAndDown = sin(pi*secondsOfMotion);
upOnly = (1 - cos(pi*secondsOfMotion))/2;
none = zeros(numel(upAndDown), 1);
shownMotions = [0.05*upAndDown none none none; none 3*pi/180*upAndDown none none; none none none 0.07*upOnly];   % [m rad m m]

%% The panels: one per step of the story
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1: an ANTI-ROLL BAR joins the left and the right wheel; its middle is held by the body. When both sides move alike, it does nothing. ' ...
	'When one side is pressed more, it twists: it pushes the body up there, and pulls it down at the other side.']}, ...
	size(shownMotions,1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawMotions(demoAxes, scene, shownMotions, stepIndex)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: a steady turn to the left at %g m/s, with bars at both axles. Without a bar the body leans %.1f degrees, with them %.1f degrees and %.1f degrees. ' ...
	'All three cars turn alike, at %.2f g.'], turnSpeed, turnRolls, turnSideways(1))}, ...
	numel(turnFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, scene, turnRuns, turnFrames, stepIndex, barNames, ...
	rollOf(turnRuns), 'roll, right side down [deg]', arrayfun(@(run) run.Acceleration(:,2)/9.81, turnRuns, 'UniformOutput', false), 'acceleration to the left [g]')); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 3: steering from side to side, up to %g degrees. The body leans up to %.1f degrees without a bar, and %.1f degrees and %.1f degrees with bars. ' ...
	'The lightest tire hardly notices: it keeps %.1f kN, %.1f kN and %.1f kN.'], swingLargest, swingRolls, smallestLoads)}, ...
	numel(swingFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, scene, swingRuns, swingFrames, stepIndex, barNames, ...
	rollOf(swingRuns), 'roll, right side down [deg]', arrayfun(@(run) min(run.TireForces, [], 2)/1000, swingRuns, 'UniformOutput', false), 'load on the lightest tire [kN]')); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: a bar at one axle only, in a sharper turn (%g degrees of steering), seen from above. The bar moves load from the inner to the outer wheel of its own axle, and less moves at the other. ' ...
	'With the bar in front the car turns less, with the bar at the rear it turns more.'], axleSteering)}, ...
	numel(axleFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawAxles(demoAxes, scene, axleRuns, axleFrames, stepIndex, axleNames, axleYawRates)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: a bump under the right wheels only, %g cm high, at %g m/s. Now the bars push the body up where the bump already lifts it: ' ...
	'the car rolls more, %.1f degrees and %.1f degrees instead of %.1f degrees.'], 100*bumpHeight, bumpSpeed, bumpRolls([2 3 1]))}, ...
	numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, scene, bumpRuns, bumpFrames, stepIndex, barNames, ...
	rollOf(bumpRuns), 'roll, right side down [deg]', arrayfun(@(run) sum(run.AntiRollForces(:,[3 4]), 2)/1000, bumpRuns, 'UniformOutput', false), 'bars'' push on the body''s right side [kN]')); ...
	fcn_INTERNAL_makePanel({'Panel 6 (summary): what the panels showed.'}, ...
	1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, turnRolls, turnSideways, swingRolls, smallestLoads, axleYawRates, bumpRolls))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_antiRollBar', StartPanel=startPanel, FigureSize=[900 860]);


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
car = fcn_VD_dt14dofParameters(settings.vehicleParameters);
springRates = car.Corners.SpringRates([1 2])';                % N/m, [front rear]
drive = @(barStiffnesses, road, speed, steering, deltaT) fcn_INTERNAL_drive(fcn_VD_dt14dofParameters(settings.vehicleParameters, ...
	AntiRollStiffnesses=barStiffnesses), road, speed, steering, deltaT, settings.friction);

% Panel 2: into a turn, and on. Panel 3: from side to side, growing
turn = [0 0; 0.5 0; 1 settings.turnSteering; 5 settings.turnSteering];                                              % [s deg]
swingTimes = (0:0.02:9)';
swing = [swingTimes, min(swingTimes/8, 1)*settings.swingLargest.*sin(2*pi*settings.swingFrequency*swingTimes)];
% Panel 5: a round bump at the right, on a straight road
across = linspace(0, 1, 41);
bump = [0, settings.bumpHeight/2*(1 - cos(2*pi*across)), 0];
bumpRoad = struct('Type', 'stGrid', 'ReferencePath', [0 0; settings.bumpStation + 200 0], 'Stations', [0, settings.bumpStation + settings.bumpLength*across, settings.bumpStation + 200], ...
	'Transverse', [-4 -0.3 0.3 4], 'Heights', [1; 1; 0; 0]*bump, 'Friction', []);
straight = [0 0; settings.bumpStation/settings.bumpSpeed + 2.2, 0];
for ith_bar = numel(settings.barFactors):-1:1
	barStiffnesses = settings.barFactors(ith_bar)*springRates;
	storedResults.TurnRuns(ith_bar) = drive(barStiffnesses, [], settings.turnSpeed, turn, 0.02);
	storedResults.SwingRuns(ith_bar) = drive(barStiffnesses, [], settings.turnSpeed, swing, 0.02);
	storedResults.BumpRuns(ith_bar) = drive(barStiffnesses, bumpRoad, settings.bumpSpeed, straight, 0.01);
end

% Panel 4: no bar, a bar as stiff as a spring only in front, and only at the rear
axleTurn = [0 0; 0.5 0; 1 settings.axleSteering; settings.axleTime settings.axleSteering];
onlyAt = [0 0; 1 0; 0 1];
for ith_run = 3:-1:1
	storedResults.AxleRuns(ith_run) = drive(onlyAt(ith_run,:).*springRates, [], settings.turnSpeed, axleTurn, 0.02);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(car, road, speed, steering, deltaT, friction)
% One drive at a steady speed, for as long as the steering is given ([s deg]);
% keeps what the drawings need, one row per time
inputs = [steering(:,1), pi/180*steering(:,2), zeros(size(steering,1), 1)];      % [t steering torque]
[run.States, run.Times, inputsUsed, results] = fcn_VD_dt14dofRK4([0 0 0 speed 0 0], deltaT, [0 steering(end,1)], inputs, car, ...
	RoadSurface=road, SpeedToHold=speed, FrictionCoefficient=friction, FigNum=-1);
run.Steering = inputsUsed(:,1);
run.RoadHeights = results.RoadHeights;
run.TireForces = results.TireForces;
run.AntiRollForces = results.AntiRollForces;
run.Acceleration = results.Acceleration;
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
function stepLines = fcn_INTERNAL_drawMotions(demoAxes, scene, shownMotions, stepIndex)
% Panel 1, one frame: the car from the rear with its bar, in one of three
% motions. An arrow at each side shows which way the bar pushes the body
stepLines = {};
colors = fcn_INTERNAL_colors;
motion = shownMotions(stepIndex,:);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[rearAxes, listAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.27 -0.08], [0.73 0.26]);
	held.Car = fcn_INTERNAL_drawCar(rearAxes, scene, colors.Body);
	set(rearAxes, 'XLim', [-1.6 1.6]);
	set(held.Car.Center, 'Visible', 'off');
	held.Bar = plot(rearAxes, 0, 0, '-', 'LineWidth', 7, 'Color', colors.Slack);
	for ith_side = 2:-1:1
		held.Shafts(ith_side) = plot(rearAxes, 0, 0, '-', 'LineWidth', 5, 'Color', colors.Bars(3,:));
		held.Heads(ith_side) = patch(rearAxes, 0, 0, colors.Bars(3,:), 'EdgeColor', 'none');
	end
	text(rearAxes, -1.55, 1.70, {'arrows: the bar''s', 'push on the body'}, 'FontWeight', 'bold', 'Color', colors.Bars(3,:), 'VerticalAlignment', 'top');
	text(rearAxes, 1.55, 1.70, {'the ANTI-ROLL BAR', 'gray: not twisted', 'red: twisted'}, 'FontWeight', 'bold', 'Color', colors.Bars(3,:), ...
		'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
	xlabel(rearAxes, sprintf('Seen from the rear: distance from the center of mass [m]; motion drawn x%g', scene.Gain), 'Interpreter', 'none');
	ylabel(rearAxes, 'Height [m]', 'Interpreter', 'none');
	set(listAxes, 'Visible', 'off', 'XLim', [0 3], 'YLim', [0 1]);
	names = {{'BOTH SIDES ALIKE', 'the bar does nothing'}, {'THE BODY LEANS', 'the bar pushes it back'}, {'ONE WHEEL GOES UP', 'the bar leans the body'}};
	for ith_motion = 3:-1:1
		held.Boxes(ith_motion) = rectangle(listAxes, 'Position', [ith_motion - 0.98, 0.05, 0.96, 0.9], 'Curvature', 0.15, 'EdgeColor', 'none');
		held.Names(ith_motion) = text(listAxes, ith_motion - 0.5, 0.5, names{ith_motion}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12);
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
points = fcn_INTERNAL_moveCar(held.Car, scene, [0 motion(4)], motion(1), motion(2), motion(3:4));

% The bar: its middle turns with the body, its two arms reach to the wheels
bodyPoints = points.SpringTops + [0.10 -0.07; -0.10 -0.07];
set(held.Bar, 'XData', [points.Axles{1}(2,1); bodyPoints(:,1); points.Axles{2}(2,1)], 'YData', [points.Axles{1}(2,2); bodyPoints(:,2); points.Axles{2}(2,2)]);
% Its push on the body: in proportion to how much longer the other side's spring
% is. 0 when both are alike
halfTrack = scene.Vehicle.DistancesRearTrack/2;
elongations = motion(1) + halfTrack*motion(2)*[1 -1] - motion(3:4);          % m, [left right]
pushes = elongations([2 1]) - elongations;
share = min(max(abs(pushes))/(2*halfTrack*3*pi/180), 1);                      % 1 at the largest lean shown
set(held.Bar, 'Color', (1 - share)*colors.Slack + share*colors.Bars(3,:));
for ith_side = 1:2
	arrowAcross = 1.25*[-1 1];
	arrowUp = 5.5*pushes(ith_side);                                           % 5.5 m per m: a drawing choice
	headUp = sign(arrowUp)*min(0.16, abs(arrowUp));
	set(held.Shafts(ith_side), 'XData', arrowAcross(ith_side)*[1 1], 'YData', 0.85 + [0, arrowUp - headUp]);
	set(held.Heads(ith_side), 'XData', arrowAcross(ith_side) + 0.09*[-1 1 0], 'YData', 0.85 + arrowUp - [headUp headUp 0]);
end
motionColors = [0.45 0.45 0.45; colors.Bars(3,:); colors.Bars(3,:)];
stepsPerMotion = size(shownMotions,1)/3;                                      % three motions
motionNow = mod(floor((stepIndex - 1)/stepsPerMotion), 3) + 1;
for ith_motion = 1:3
	if ith_motion == motionNow
		set(held.Boxes(ith_motion), 'FaceColor', motionColors(ith_motion,:));
		set(held.Names(ith_motion), 'Color', 'w');
	else
		set(held.Boxes(ith_motion), 'FaceColor', [0.93 0.93 0.93]);
		set(held.Names(ith_motion), 'Color', motionColors(ith_motion,:));
	end
end
end % Ends fcn_INTERNAL_drawMotions

%% fcn_INTERNAL_drawThree
function stepLines = fcn_INTERNAL_drawThree(demoAxes, scene, runs, frames, stepIndex, names, leftCurves, leftName, rightCurves, rightName)
% Panels 2, 3 and 5, one frame: three cars on top of each other from the rear,
% that differ only in their bars, and below them two curves of each. The steering
% they share is at the right; on a straight road, where the bump is, gray bands
% mark the time a right wheel is on it
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
lineWidths = [6 2.5 2.5];
times = runs(1).Times;
isSteered = any(runs(1).Steering);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[rearAxes, nameAxes, leftAxes, rightAxes, steerAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.40 0.40 -0.08 -0.08 0.45], [0.62 0.62 0.36 0.36 0.20]);
	plotBox = get(rearAxes, 'InnerPosition');
	set(rearAxes, 'InnerPosition', plotBox.*[1 1 0.56 1], 'XTick', [], 'YTick', []);
	set(nameAxes, 'InnerPosition', [plotBox(1) + 0.60*plotBox(3), plotBox(2), 0.40*plotBox(3), plotBox(4)], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
	steerBox = get(steerAxes, 'InnerPosition');
	set(steerAxes, 'InnerPosition', [plotBox(1) + 0.64*plotBox(3), steerBox(2), 0.36*plotBox(3), steerBox(4)]);
	fcn_INTERNAL_shareWidth(leftAxes, rightAxes);
	title(rearAxes, sprintf('from the rear, %g m/s, motion drawn x%g', runs(1).States(1,4), scene.Gain), 'FontSize', 10);
	plotSets = {leftAxes, leftCurves, leftName; rightAxes, rightCurves, rightName};
	timeLimits = times([min(frames) max(frames)])';
	for ith_plot = 1:2
		[plotAxes, curves, curveName] = plotSets{ith_plot,:};
		allValues = vertcat(curves{:});
		yLimits = [min([allValues; 0]), max([allValues; 0])];
		yLimits = yLimits + [-0.10 0.25]*diff(yLimits);
		set(plotAxes, 'XLim', timeLimits, 'YLim', yLimits);
		if isSteered
			xlabel(plotAxes, 'Time [s]');
		else
			fcn_INTERNAL_markBump(plotAxes, scene, runs(1));
		end
		for ith_run = 1:3
			held.Dots(ith_run,ith_plot) = fcn_INTERNAL_plotWithDot(plotAxes, times, curves{ith_run}, colors.Bars(ith_run,:), lineWidths(ith_run));
		end
		text(plotAxes, 0.02, 0.97, curveName, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	end
	text(nameAxes, 0, 0.92, 'anti-roll bars at both axles:', 'FontWeight', 'bold', 'FontSize', 12);
	for ith_run = 1:3
		held.Cars(ith_run) = fcn_INTERNAL_drawCar(rearAxes, scene, colors.Bars(ith_run,:));
		stick = held.Cars(ith_run).Stick;
		set(stick.Body, 'FaceColor', 'none', 'EdgeColor', colors.Bars(ith_run,:), 'LineWidth', lineWidths(ith_run));
		set([stick.Window; stick.Lights], 'Visible', 'off');
		if ith_run > 1
			set([held.Cars(ith_run).Road held.Cars(ith_run).RoadLine held.Cars(ith_run).Center], 'Visible', 'off');
			set([stick.Tires; stick.Axles; stick.Springs; stick.DamperRods; stick.DamperTubes], 'Visible', 'off');
		end
		text(nameAxes, 0, 0.92 - 0.11*ith_run, names{ith_run}, 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.85*colors.Bars(ith_run,:));
	end
	held.SteerDot = gobjects(0);
	if isSteered
		steering = 180/pi*runs(1).Steering;
		set(steerAxes, 'XLim', timeLimits, 'YLim', [min([steering; 0]), max(steering)] + [-0.1 0.45]*(max(steering) - min(steering)));
		held.SteerDot = fcn_INTERNAL_plotWithDot(steerAxes, times, steering, colors.Steering, 2);
		text(steerAxes, 0.03, 0.96, 'steering of all three, to the left [deg]', 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 9, 'Color', 0.85*colors.Steering);
	else
		set(steerAxes, 'Visible', 'off');
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
rearPlace = -scene.Vehicle.DistancesCGFromRearAxle;           % m, the rear axle, ahead of the center of mass
for ith_run = 1:3
	run = runs(ith_run);
	% The body above the rear axle, and the rear wheels (columns RL, RR)
	fcn_INTERNAL_moveCar(held.Cars(ith_run), scene, run.RoadHeights(now,[2 3]), run.States(now,11) - rearPlace*run.States(now,15), run.States(now,13), run.States(now,[19 21]));
	set(held.Dots(ith_run,1), 'XData', times(now), 'YData', leftCurves{ith_run}(now));
	set(held.Dots(ith_run,2), 'XData', times(now), 'YData', rightCurves{ith_run}(now));
end
set(held.SteerDot, 'XData', times(now), 'YData', 180/pi*runs(1).Steering(now));
end % Ends fcn_INTERNAL_drawThree

%% fcn_INTERNAL_drawAxles
function stepLines = fcn_INTERNAL_drawAxles(demoAxes, scene, runs, frames, stepIndex, names, yawRates)
% Panel 4, one frame: the three cars and their paths from above, and how much load
% has moved from the inner to the outer wheel, at the front and at the rear axle
stepLines = {};
colors = fcn_INTERNAL_colors;
now = frames(stepIndex);
lineWidths = [5 2.5 2.5];
times = runs(1).Times;
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	[mapAxes, nameAxes, frontAxes, rearAxes] = fcn_INTERNAL_makeAxes(demoAxes, [0.41 0.41 -0.08 -0.08], [0.59 0.59 0.36 0.36]);
	plotBox = get(mapAxes, 'InnerPosition');
	set(mapAxes, 'InnerPosition', plotBox.*[1 1 0.62 1], 'DataAspectRatio', [1 1 1]);
	set(nameAxes, 'InnerPosition', [plotBox(1) + 0.66*plotBox(3), plotBox(2), 0.34*plotBox(3), plotBox(4)], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
	fcn_INTERNAL_shareWidth(frontAxes, rearAxes);
	allPlaces = vertcat(runs.States);
	set(mapAxes, 'XLim', [min(allPlaces(:,1)) - 8, max(allPlaces(:,1)) + 8], 'YLim', [min(allPlaces(:,2)) - 8, max(allPlaces(:,2)) + 8]);
	xlabel(mapAxes, 'X [m]');
	ylabel(mapAxes, 'Y [m]');
	title(mapAxes, sprintf('from above, %g m/s, cars drawn x%g', runs(1).States(1,4), scene.CarGain), 'FontSize', 10);
	moved = arrayfun(@(run) [run.TireForces(:,4) - run.TireForces(:,1), run.TireForces(:,3) - run.TireForces(:,2)]/2000, runs, 'UniformOutput', false);   % kN, [front rear]
	held.Moved = moved;
	allMoved = vertcat(moved{:});
	axleAxes = [frontAxes rearAxes];
	axleNames = {'load moved to the outer FRONT wheel [kN]', 'load moved to the outer REAR wheel [kN]'};
	for ith_axle = 1:2
		set(axleAxes(ith_axle), 'XLim', times([1 end])', 'YLim', max(allMoved, [], 'all')*[-0.08 1.25]);
		xlabel(axleAxes(ith_axle), 'Time [s]');
		for ith_run = 1:3
			held.Dots(ith_run,ith_axle) = fcn_INTERNAL_plotWithDot(axleAxes(ith_axle), times, moved{ith_run}(:,ith_axle), colors.Axles(ith_run,:), lineWidths(ith_run));
		end
		text(axleAxes(ith_axle), 0.02, 0.97, axleNames{ith_axle}, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold');
	end
	text(nameAxes, 0, 0.92, {'the same steering,', 'and at the end it turns by:'}, 'FontWeight', 'bold', 'FontSize', 12);
	for ith_run = 1:3
		held.Paths(ith_run) = plot(mapAxes, 0, 0, '-', 'LineWidth', lineWidths(ith_run), 'Color', colors.Axles(ith_run,:));
		held.Cars(ith_run) = patch(mapAxes, 0, 0, colors.Axles(ith_run,:), 'EdgeColor', 'k', 'LineWidth', 1);
		text(nameAxes, 0, 0.92 - 0.20*ith_run, {names{ith_run}, sprintf('%.1f deg/s', yawRates(ith_run))}, 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.85*colors.Axles(ith_run,:));
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
outline = scene.CarGain*[2.2 0; 1.5 0.9; -2.2 0.9; -2.2 -0.9; 1.5 -0.9];      % m, its front is pointed
for ith_run = 1:3
	states = runs(ith_run).States;
	set(held.Paths(ith_run), 'XData', states(1:now,1), 'YData', states(1:now,2));
	heading = states(now,3);
	placed = states(now,1:2) + outline*[cos(heading) sin(heading); -sin(heading) cos(heading)];
	set(held.Cars(ith_run), 'XData', placed(:,1), 'YData', placed(:,2));
	for ith_axle = 1:2
		set(held.Dots(ith_run,ith_axle), 'XData', times(now), 'YData', held.Moved{ith_run}(now,ith_axle));
	end
end
end % Ends fcn_INTERNAL_drawAxles

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, turnRolls, turnSideways, swingRolls, smallestLoads, yawRates, bumpRolls)
% Panel 6: the main points, each with the numbers that show it. Only what the
% panels before it show belongs here (L042)
stepLines = {};
colors = fcn_INTERNAL_colors;
textAxes = fcn_INTERNAL_makeAxes(demoAxes, -0.12, 1.12);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 4]);
points = { ...
	'In a steady turn, anti-roll bars lean the car less', ...
	{sprintf('At %.2f g it leans %.1f degrees without bars, and %.1f degrees with the stiffest bars (panel 2).', turnSideways(1), turnRolls([1 3])), ...
	'With bars at both axles the car turns the same.'}, colors.Bars(3,:); ...
	'Steering from side to side, it leans less too', ...
	{sprintf('Up to %.1f degrees instead of %.1f degrees. The lightest tire keeps %.1f kN instead of %.1f kN (panel 3).', swingRolls([3 1]), smallestLoads([3 1]))}, colors.Bars(3,:); ...
	'A bar at one axle only changes how the car turns', ...
	{sprintf('With the same steering it turns at %.1f deg/s without a bar,', yawRates(1)), ...
	sprintf('at %.1f deg/s with a bar only in front, and at %.1f deg/s with one only at the rear (panel 4).', yawRates(2:3))}, colors.Axles(2,:); ...
	'Over a bump at one side, bars roll the car more', ...
	{sprintf('%.1f degrees instead of %.1f degrees: the bars push the body up on the side that the bump lifts (panel 5).', bumpRolls([3 1]))}, colors.Bars(1,:)};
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
function carHandles = fcn_INTERNAL_drawCar(rearAxes, scene, bodyColor)
% The road and the car on it, at rest, seen from the rear
colors = fcn_INTERNAL_colors;
carHandles.Road = patch(rearAxes, 0, 0, colors.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
carHandles.RoadLine = plot(rearAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', colors.Road);
carHandles.Stick = fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, struct(), ...
	PlotDetails=struct('AxesHandle', rearAxes, 'MotionDrawGain', scene.Gain, 'Color', bodyColor));
carHandles.Center = plot(rearAxes, 0, 0, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
set(rearAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-1.2 1.2], 'YLim', [-0.3 1.8]);
fcn_INTERNAL_moveCar(carHandles, scene, [0 0], 0, 0, [0 0]);
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_moveCar
function points = fcn_INTERNAL_moveCar(carHandles, scene, roadHeights, bodyHeight, bodyRoll, tireHeights)
% Puts a drawn car, and the road under each wheel ([left right]), where they are
% now. Road and motion are drawn with the same gain. points: the drawing's corners
roadAcross = [-1.6; -0.25; 0.25; 1.6];
roadUp = scene.Gain*roadHeights([1 1 2 2])';
set(carHandles.Road, 'XData', [roadAcross; 1.6; -1.6], 'YData', [roadUp; -0.6; -0.6]);
set(carHandles.RoadLine, 'XData', roadAcross, 'YData', roadUp);
vehicleStates = struct('BodyHeight', bodyHeight, 'BodyRoll', bodyRoll, 'TireHeights', tireHeights);
[~, points] = fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, vehicleStates, PlotDetails=struct('Handles', carHandles.Stick, 'MotionDrawGain', scene.Gain));
set(carHandles.Center, 'YData', scene.Vehicle.DistancesCGAboveGround + scene.Gain*bodyHeight);
end % Ends fcn_INTERNAL_moveCar

%% fcn_INTERNAL_plotWithDot
function dotHandle = fcn_INTERNAL_plotWithDot(plotAxes, across, up, lineColor, lineWidth)
% A curve that stands still, and the dot that moves along it
plot(plotAxes, across, up, '-', 'LineWidth', lineWidth, 'Color', lineColor, 'Marker', 'none');
dotHandle = plot(plotAxes, across(1), up(1), 'o', 'MarkerSize', lineWidth/2 + 7, 'MarkerFaceColor', lineColor, 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
end % Ends fcn_INTERNAL_plotWithDot

%% fcn_INTERNAL_markBump
function fcn_INTERNAL_markBump(plotAxes, scene, run)
% Gray bands while the front, and then the rear, right wheel is on the bump
colors = fcn_INTERNAL_colors;
yLimits = get(plotAxes, 'YLim');
rearPlace = -scene.Vehicle.DistancesCGFromRearAxle;
for wheelPlace = [rearPlace + scene.Vehicle.DistancesWheelbase, rearPlace]
	pastStart = run.States(:,1) + wheelPlace - scene.BumpStation;
	onBump = run.Times(pastStart >= 0 & pastStart <= scene.BumpLength);
	patch(plotAxes, onBump([1 end end 1]), yLimits([1 1 2 2]), colors.Road, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
end
set(plotAxes, 'Layer', 'top');
xlabel(plotAxes, 'Time [s]; gray: the front, then the rear wheel is on the bump', 'FontSize', 9);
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
% One thing keeps one color through all panels: a car is known by its bars
colors.Road = [0.55 0.55 0.55];
colors.Body = [0.85 0.33 0.10];                              % panel 1's car
colors.Steering = [0.10 0.50 0.50];
colors.Slack = [0.60 0.60 0.60];                             % panel 1: a bar that is not twisted
colors.Bars = [0.20 0.68 0.30; 0.95 0.45 0.65; 0.60 0.00 0.15];      % none, then stiffer, at both axles
colors.Axles = [colors.Bars(1,:); 0.10 0.35 0.75; 0.93 0.60 0.00];   % none, only in front, only at the rear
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
