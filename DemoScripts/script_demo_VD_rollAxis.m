%% script_demo_VD_rollAxis
% Demo: what the height of a car's roll axis does, in turns and over a bump, on
% the four-wheel car with 14 degrees of freedom. Panel 1a: the roll center of an
% axle. Panel 1b: the roll axis, and the lever that leans the body. Panel 2: a
% steady turn with the axis at three heights. Panel 3: a higher roll center at
% one axle only changes how the car turns. Panel 4: a bump under the right
% wheels, beside a car with anti-roll bars. Panel 5: the main points. All
% animations play once, in real time.
%
% The motion comes from fcn_VD_dt14dofRK4, with the roll centers that the option
% RollCenterHeights of fcn_VD_dt14dofParameters gives (W197); the drawing from
% fcn_VD_plotVehicleStickFigureRear and ...Side. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_rollAxis.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_rollAxis
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first, to a panel's number or its name:
%       demoStartPanel = '1b'; script_demo_VD_rollAxis
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, distances in m, angles in degrees (deg), turning in
% degrees per second (deg/s), forces in kN and accelerations in g (9.81 m/s^2).
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_rollAxis
%   % * First write (W197, D359, D370), after two rounds of pictures of it
%   % * Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   %   number, a unit on every number, and the axes' units in square brackets

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
axisHeights = [0 0.1 0.2];           % m above the road, panel 2; panels 1, 3 and 4 use the last one
turnSpeed = 20;                      % m/s, panels 2 and 3
turnSteering = 2;                    % deg at the front wheels, to the left, panel 2
axleSteering = 3;                    % deg, panel 3: a sharper turn, where front and rear differ more
barFactor = 0.25;                    % panel 4: bars this many times as stiff as a spring lean the car as the highest axis does
bumpHeight = 0.08;                   % m, panel 4: a bump under the right wheels
bumpLength = 1;                      % m
bumpStation = 8;                     % m, where it begins
bumpSpeed = 10;                      % m/s, panel 4
turnDrawGain = 4;                    % panel 2: the lean is drawn this many times larger
motionDrawGain = 2;                  % panel 4: the same for the motion and the road
carDrawGain = 2;                     % panel 3: the cars on the map are drawn this many times larger
secondsPerFrame = 0.04;              % s, all animations: also the time that passes in the run, so they play in real time
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_dt14dofRK4','file') || ~exist('fcn_VD_demoPanels','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: What the height of the roll axis does, in turns and over a bump', demoLabel);

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_rollAxis.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_rollAxis.mat');
resultSettings = struct('vehicleParameters', prius, 'axisHeights', axisHeights, 'turnSpeed', turnSpeed, 'turnSteering', turnSteering, ...
	'axleSteering', axleSteering, 'barFactor', barFactor, 'bumpHeight', bumpHeight, 'bumpLength', bumpLength, 'bumpStation', bumpStation, 'bumpSpeed', bumpSpeed);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about half a minute");
turnRuns = storedResults.TurnRuns;             % panel 2, one run per height; then the car with bars
axleRuns = storedResults.AxleRuns;             % panel 3: both on the road, only the front up, only the rear up
bumpRuns = storedResults.BumpRuns;             % panel 4: axis on the road, the same with bars, axis up

% The numbers the texts give
highest = axisHeights(end);
turnRolls = arrayfun(@(run) run.Roll(end), turnRuns);                                     % deg, at the end of the steady turn
turnSideways = turnRuns(1).Sideways(end);                                                 % g
tireRolls = arrayfun(@(run) run.TireRoll(end), turnRuns(1:3));                            % deg, the part that the tires give
axleYawRates = arrayfun(@(run) run.YawRate(end), axleRuns);                               % deg/s, at the end
bumpRolls = arrayfun(@(run) max(abs(run.Roll)), bumpRuns);                                % deg
bumpSideForces = arrayfun(@(run) max(abs(run.SideForces), [], 'all'), bumpRuns);          % kN

% Which samples the animations show, in real time. Each drive plays once, then
% stands still for a moment
frameEvery = @(run, first, last) find(run.Times >= first, 1):round(secondsPerFrame/(run.Times(2) - run.Times(1))):find(run.Times <= last + 1E-9, 1, 'last');
holdAtEnd = @(frames) [frames, repmat(frames(end), 1, round(secondsAtEnd/secondsPerFrame))];
turnFrames = holdAtEnd(frameEvery(turnRuns(1), 0, Inf));
axleFrames = holdAtEnd(frameEvery(axleRuns(1), 0, Inf));
bumpArrival = (bumpStation - prius.DistancesWheelbase + prius.DistancesCGFromRearAxle)/bumpSpeed;                    % s, front wheels
bumpFrames = holdAtEnd(frameEvery(bumpRuns(1), bumpArrival - 0.4, bumpArrival + 2));

% What the drawings need
c = fcn_INTERNAL_colors;
scene = struct('Vehicle', prius, 'Gain', motionDrawGain, 'CarGain', carDrawGain, 'BumpStation', bumpStation, 'BumpLength', bumpLength, 'Height', highest);
turnScene = scene;
turnScene.Gain = turnDrawGain;
centerHeight = prius.DistancesCGAboveGround;                                              % m, of the center of mass

%% The panels: one per step of the story
makePanel = @(name, heading, body, numSteps, seconds, drawFunction) struct('Name', name, 'Lines', {{heading; body}}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
rollPlot = @(run) run.Roll;
rollName = {'Roll of the body [deg]', '(+ right side down)'};

% Panels 2 and 4: three cars on top of each other, and two plots
turnSpec = struct('Runs', turnRuns(1:3), 'Colors', [c.Green; c.Sky; c.Violet], 'Title', sprintf('from the rear, %g m/s, motion drawn x%g', turnSpeed, turnDrawGain), ...
	'Heading', 'the roll axis:', 'Names', {[{'on the road'}, arrayfun(@(height) sprintf('%g m up', height), axisHeights(2:3), 'UniformOutput', false)]}, 'Note', 'gray: the tires'' part', ...
	'LeftName', {rollName}, 'LeftPlot', rollPlot, 'TirePart', @(run) run.TireRoll, 'RightName', {{'Acceleration', 'to the left [g]'}}, 'RightPlot', @(run) run.Sideways, 'HasBump', false);
bumpSpec = turnSpec;
bumpSpec.Runs = bumpRuns;
bumpSpec.Colors = [c.Green; c.Pink; c.Violet];
bumpSpec.Title = sprintf('from the rear, %g m/s, motion drawn x%g', bumpSpeed, motionDrawGain);
bumpSpec.Heading = 'over the bump:';
bumpSpec.Names = {'axis on the road', 'the same, with bars', sprintf('axis %g m up', highest)};
bumpSpec.Note = '';
bumpSpec.TirePart = [];
bumpSpec.RightName = {'Side force on the', 'right front tire [kN]'};
bumpSpec.RightPlot = @(run) run.SideForces(:,4);
bumpSpec.HasBump = true;

panels = [ ...
	makePanel('1a', 'Panel 1a: The roll center of an axle', ['Seen from the rear, the arms of an axle let the body lean about one point, the ROLL CENTER. How high it is depends on how the arms are mounted. ' ...
		'It matters because the arms pass the tires'' side forces to the body there: each force acts along the line from the tire''s contact with the road to the roll center. ' ...
		'This line is a drawing aid, not a part of the car.'], 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawCenters(demoAxes, scene)); ...
	makePanel('1b', 'Panel 1b: The roll axis, and the lever that leans the body', sprintf(['The ROLL AXIS joins the front and the rear roll center. In a turn, the body''s inertia pulls sideways at the center of mass, %.2f m above the road, ' ...
		'while the arms hold the body at the roll axis. The distance between the two is the LEVER that leans the body. With the axis on the road it is %.2f m; with the axis %g m up it is %.2f m. ' ...
		'The springs must hold the lean, so a shorter lever leans the car less.'], centerHeight, centerHeight, highest, centerHeight - highest), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawLevers(demoAxes, scene)); ...
	makePanel('2', 'Panel 2: Steady turn: the lean with the roll axis at three heights', sprintf(['The same turn to the left, at %g m/s and %.2f g, for three cars. With the roll axis on the road the body leans %.1f degrees, with it %g m up, %.1f degrees, ' ...
		'and with it %g m up, %.1f degrees. About %.1f degrees of each are the TIRES compressing at the outside of the turn (gray); the height of the axis hardly changes that. All three cars turn alike.'], ...
		turnSpeed, turnSideways, turnRolls(1), axisHeights(2), turnRolls(2), axisHeights(3), turnRolls(3), mean(tireRolls)), ...
		numel(turnFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, turnScene, turnSpec, turnFrames, stepIndex)); ...
	makePanel('3', 'Panel 3: Steady turn: a higher roll center at one axle only', sprintf(['A sharper turn, with %g degrees of steering, seen from above. Only ONE roll center is raised, by %g m. That axle then moves more load from its inner ' ...
		'to its outer wheel, and the other axle less (plots). Raised in FRONT, the car turns less: %.1f deg/s instead of %.1f deg/s. Raised at the REAR, it turns more: %.1f deg/s.'], axleSteering, highest, axleYawRates([2 1 3])), ...
		numel(axleFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawAxles(demoAxes, scene, axleRuns, axleFrames, stepIndex, axleYawRates)); ...
	makePanel('4', 'Panel 4: Bump under the right wheels: what a high roll axis costs', sprintf(['Straight ahead at %g m/s over a bump %g cm high. The pink car has ANTI-ROLL BARS instead of a high axis, chosen so that it leans as little in the turn of panel 2 (%.1f degrees). ' ...
		'The bars roll the car a little more over the bump. The high axis does not. But a wheel that swings about a high roll center also moves SIDEWAYS as it goes up, and the tire resists: with up to %.1f kN sideways instead of %.1f kN.'], ...
		bumpSpeed, 100*bumpHeight, turnRolls(4), bumpSideForces([3 1])), ...
		numel(bumpFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawThree(demoAxes, scene, bumpSpec, bumpFrames, stepIndex)); ...
	makePanel('5', 'Panel 5 (summary): What the panels showed', '', 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, { ...
		'A higher roll axis leans the car less in a turn', sprintf('At %.2f g it leans %.1f degrees with the axis on the road and %.1f degrees with it %g m up (panel 2).', turnSideways, turnRolls([1 3]), highest), c.Violet; ...
		'Raised at one axle only, it changes how the car turns', sprintf('%.1f deg/s with both on the road, %.1f deg/s raised in front, %.1f deg/s raised at the rear (panel 3).', axleYawRates), c.Blue; ...
		'Anti-roll bars that do as much in the turn roll the car more over the bump', sprintf('%.1f degrees instead of %.1f degrees with the high axis (panel 4).', bumpRolls(2:3)), c.Pink; ...
		'Over a bump, a high roll axis pushes the tires sideways', sprintf('With up to %.1f kN instead of %.1f kN (panel 4).', bumpSideForces([3 1])), c.Green}))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel: its name, '1b', or its number, 1, which opens 1a
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = find(ismember({panels.Name}, {char(string(demoStartPanel)), [char(string(demoStartPanel)) 'a']}), 1);
	assert(isscalar(startPanel), 'demoStartPanel must be one of: %s', strjoin({panels.Name}, ', '));
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_rollAxis', StartPanel=startPanel, FigureSize=[960 940]);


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
plainCar = fcn_VD_dt14dofParameters(settings.vehicleParameters);
carWithAxis = @(heights) fcn_VD_dt14dofParameters(settings.vehicleParameters, RollCenterHeights=heights);
carWithBars = fcn_VD_dt14dofParameters(settings.vehicleParameters, AntiRollStiffnesses=settings.barFactor*plainCar.Corners.SpringRates([1 2])');
highest = settings.axisHeights(end);
turnInto = @(degrees, endTime) [0 0 0; 0.5 0 0; 1 pi/180*degrees 0; endTime pi/180*degrees 0];                       % [t steering torque]

% Panel 2, and the turn of panel 4's car with bars
turnCars = [arrayfun(carWithAxis, settings.axisHeights, 'UniformOutput', false), {carWithBars}];
for ith_car = numel(turnCars):-1:1
	storedResults.TurnRuns(ith_car) = fcn_INTERNAL_drive(turnCars{ith_car}, [], settings.turnSpeed, turnInto(settings.turnSteering, 5));
end

% Panel 3: both roll centers on the road, only the front one up, only the rear one
onlyAt = highest*[0 0; 1 0; 0 1];
for ith_car = 3:-1:1
	storedResults.AxleRuns(ith_car) = fcn_INTERNAL_drive(carWithAxis(onlyAt(ith_car,:)), [], settings.turnSpeed, turnInto(settings.axleSteering, 7));
end

% Panel 4: a round bump at the right, on a straight road
across = linspace(0, 1, 41);
bump = [0, settings.bumpHeight/2*(1 - cos(2*pi*across)), 0];
bumpRoad = struct('Type', 'stGrid', 'ReferencePath', [0 0; settings.bumpStation + 200 0], 'Stations', [0, settings.bumpStation + settings.bumpLength*across, settings.bumpStation + 200], ...
	'Transverse', [-4 -0.3 0.3 4], 'Heights', [1; 1; 0; 0]*bump, 'Friction', []);
bumpCars = {plainCar, carWithBars, carWithAxis(highest)};
for ith_car = 3:-1:1
	storedResults.BumpRuns(ith_car) = fcn_INTERNAL_drive(bumpCars{ith_car}, bumpRoad, settings.bumpSpeed, [0 0 0; 3 0 0]);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(car, road, speed, steering)
% One drive at a steady speed, for as long as the steering is given; keeps what the
% drawings and plots need, one row per time
[states, run.Times, ~, results] = fcn_VD_dt14dofRK4([0 0 0 speed 0 0], 0.01, [0 steering(end,1)], steering, car, RoadSurface=road, SpeedToHold=speed, FigNum=-1);
run.Place = states(:,1:3);                                                                % X, Y, m, and the heading, rad
rearPlace = car.Layout.X(2);                                                              % m, the rear axle, ahead of the center of mass
run.RearHeight = states(:,11) - rearPlace*states(:,15);                                   % m, of the body above the rear axle
run.Roll = 180/pi*states(:,13);                                                           % deg
run.YawRate = 180/pi*states(:,6);                                                         % deg/s
run.RearWheels = states(:,[19 21]);                                                       % m, [left right]
run.RearRoad = results.RoadHeights(:,[2 3]);                                              % m, [left right]
run.TireRoll = 180/pi*(states(:,19) - states(:,21))/(car.Layout.Y(2) - car.Layout.Y(3));  % deg, the lean of a line through both rear wheels
run.Sideways = results.Acceleration(:,2)/9.81;                                            % g, to the left
run.TireForces = results.TireForces/1000;                                                 % kN, FL RL RR FR
run.SideForces = results.TireForcesLateral/1000;                                          % kN
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_drawCenters
function stepLines = fcn_INTERNAL_drawCenters(demoAxes, scene)
% Panel 1a: an axle with its roll center on the road, and with it higher, and the
% lines along which the side forces reach the body
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
heights = [0 scene.Height];
names = {'roll center on the road', sprintf('roll center %g m up', scene.Height)};
lineColors = [c.Green; c.Violet];
halfTrack = scene.Vehicle.DistancesRearTrack/2;
for ith_picture = 1:2
	carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, [0.06 + 0.48*(ith_picture - 1), 0.16, 0.44, 0.56]);
	for side = [-1 1]
		plot(carAxes, [halfTrack*side 0], [0 heights(ith_picture)], '-', 'Color', lineColors(ith_picture,:), 'LineWidth', 3);
		fcn_INTERNAL_arrow(carAxes, [halfTrack*side + 0.30, 0.03], [halfTrack*side - 0.12, 0.03], c.Teal);
	end
	plot(carAxes, 0, heights(ith_picture), 'o', 'MarkerSize', 15, 'MarkerFaceColor', lineColors(ith_picture,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
	text(carAxes, 0, heights(ith_picture) + 0.15, 'roll center', 'FontWeight', 'bold', 'Color', 0.85*lineColors(ith_picture,:), 'HorizontalAlignment', 'center');
	title(carAxes, names{ith_picture}, 'FontSize', 12, 'Color', 0.85*lineColors(ith_picture,:));
end
wordAxes = fcn_INTERNAL_blankTile(demoAxes, [0.02 0.04 0.96 0.06]);
text(wordAxes, 0.5, 0.5, {'\color[rgb]{0.08 0.42 0.42}teal: the side forces on the tires, in a turn to the left', '\color[rgb]{0.2 0.2 0.2}green and purple lines: along these the forces reach the body'}, ...
	'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', 'center');
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawCenters

%% fcn_INTERNAL_drawLevers
function stepLines = fcn_INTERNAL_drawLevers(demoAxes, scene)
% Panel 1b: the lever from the roll axis up to the center of mass, and the axis from
% the side
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
heights = [0 scene.Height];
names = {'roll axis on the road', sprintf('roll axis %g m up', scene.Height)};
axisColors = [c.Green; c.Violet];
massHeight = scene.Vehicle.DistancesCGAboveGround;
for ith_picture = 1:2
	carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, [0.06 + 0.48*(ith_picture - 1), 0.36, 0.44, 0.37]);
	plot(carAxes, [0 0], [heights(ith_picture) massHeight], '-', 'Color', 'k', 'LineWidth', 5);
	text(carAxes, 0.07, (heights(ith_picture) + massHeight)/2 - 0.03, {'lever', sprintf('%.2f m', massHeight - heights(ith_picture))}, 'FontWeight', 'bold', 'FontSize', 10);
	plot(carAxes, 0, heights(ith_picture), 'o', 'MarkerSize', 13, 'MarkerFaceColor', axisColors(ith_picture,:), 'MarkerEdgeColor', 'k', 'LineWidth', 1.5);
	fcn_INTERNAL_arrow(carAxes, [0.06 massHeight], [0.75 massHeight], c.Dark);
	text(carAxes, 0.10, massHeight + 0.13, 'inertia', 'FontWeight', 'bold');
	plot(carAxes, 0, massHeight, 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
	title(carAxes, names{ith_picture}, 'FontSize', 12, 'Color', 0.85*axisColors(ith_picture,:));
end
sideAxes = fcn_INTERNAL_tile(demoAxes, [0.06 0.02 0.92 0.27]);
patch(sideAxes, [-4 4 4 -4], [0 0 -0.6 -0.6], c.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
plot(sideAxes, [-4 4], [0 0], '-', 'Color', c.Road, 'LineWidth', 2.5);
fcn_VD_plotVehicleStickFigureSide(scene.Vehicle, struct(), PlotDetails=struct('AxesHandle', sideAxes, 'Color', c.Body));
axlePlaces = [-scene.Vehicle.DistancesCGFromRearAxle, scene.Vehicle.DistancesWheelbase - scene.Vehicle.DistancesCGFromRearAxle];
plot(sideAxes, axlePlaces, scene.Height*[1 1], '-', 'Color', c.Violet, 'LineWidth', 4);
plot(sideAxes, axlePlaces, scene.Height*[1 1], 'o', 'MarkerSize', 12, 'MarkerFaceColor', c.Violet, 'MarkerEdgeColor', 'k', 'LineStyle', 'none');
plot(sideAxes, 0, massHeight, 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
text(sideAxes, mean(axlePlaces), scene.Height + 0.15, sprintf('roll axis, %g m up', scene.Height), 'FontWeight', 'bold', 'Color', c.Violet, 'HorizontalAlignment', 'center');
set(sideAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-3.2 3.2], 'YLim', [-0.2 1.75], 'XTick', []);
title(sideAxes, 'from the side, front to the right', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawLevers

%% fcn_INTERNAL_drawStillCar
function carAxes = fcn_INTERNAL_drawStillCar(demoAxes, scene, place)
% The car at rest on its road, from the rear
c = fcn_INTERNAL_colors;
carAxes = fcn_INTERNAL_tile(demoAxes, place);
fcn_INTERNAL_drawCar(carAxes, scene, c.Body);
set(carAxes, 'XLim', [-1.35 1.35], 'YLim', [-0.3 1.7], 'XTick', []);
if place(1) < 0.3                                           % the left one speaks for both
	ylabel(carAxes, 'Height [m]', 'FontWeight', 'bold');
end
end % Ends fcn_INTERNAL_drawStillCar

%% fcn_INTERNAL_drawThree
function stepLines = fcn_INTERNAL_drawThree(demoAxes, scene, spec, frames, stepIndex)
% Panels 2 and 4, one frame: three cars on top of each other from the rear, and
% below them two plots with a curve per car. Where there is a bump, yellow bands
% mark when a right wheel is on it
stepLines = {};
now = frames(stepIndex);
lineWidths = [6 2.5 2.5];
times = spec.Runs(1).Times;
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	carAxes = fcn_INTERNAL_tile(demoAxes, [0.05 0.38 0.55 0.35]);
	title(carAxes, spec.Title, 'FontSize', 10);
	for ith_car = 1:3
		held.Cars(ith_car) = fcn_INTERNAL_drawCar(carAxes, scene, spec.Colors(ith_car,:));
		stick = held.Cars(ith_car).Stick;
		set(stick.Body, 'FaceColor', 'none', 'EdgeColor', spec.Colors(ith_car,:), 'LineWidth', lineWidths(ith_car));
		set([stick.Window; stick.Lights], 'Visible', 'off');
		if ith_car > 1
			set([held.Cars(ith_car).Road held.Cars(ith_car).RoadLine], 'Visible', 'off');
			set([stick.Tires; stick.Axles; stick.Springs; stick.DamperRods; stick.DamperTubes], 'Visible', 'off');
		end
	end
	set(carAxes, 'XLim', [-1.6 1.6], 'YLim', [-0.3 1.8], 'XTick', [], 'YTick', []);
	fcn_INTERNAL_listNames(demoAxes, spec.Heading, spec.Names, spec.Colors, spec.Note);
	plotSets = {spec.LeftPlot, spec.LeftName, spec.TirePart; spec.RightPlot, spec.RightName, []};
	for ith_plot = 1:2
		[measure, plotName, tirePart] = plotSets{ith_plot,:};
		plotAxes = fcn_INTERNAL_tile(demoAxes, [0.10 + 0.49*(ith_plot - 1), 0.065, 0.38, 0.25]);
		set(plotAxes, 'XLim', times([min(frames) max(frames)])');
		shownValues = [0; cell2mat(arrayfun(measure, spec.Runs(:), 'UniformOutput', false))];
		set(plotAxes, 'YLim', [min(shownValues) max(shownValues)] + [-0.1 0.1]*(max(shownValues) - min(shownValues)));
		if spec.HasBump
			fcn_INTERNAL_markBump(plotAxes, scene, spec.Runs(1));
		else
			xlabel(plotAxes, 'Time [s]', 'FontWeight', 'bold');
		end
		if ~isempty(tirePart)
			plot(plotAxes, times, tirePart(spec.Runs(3)), '-', 'Color', [0.68 0.68 0.68], 'LineWidth', 8);
		end
		held.Dots(:,ith_plot) = fcn_INTERNAL_plotCurves(plotAxes, spec.Runs, measure, spec.Colors, lineWidths);
		ylabel(plotAxes, plotName, 'FontWeight', 'bold');
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_car = 1:3
	run = spec.Runs(ith_car);
	fcn_INTERNAL_moveCar(held.Cars(ith_car), scene, run.RearRoad(now,:), run.RearHeight(now), pi/180*run.Roll(now), run.RearWheels(now,:));
end
fcn_INTERNAL_moveDots(held.Dots, times, now);
end % Ends fcn_INTERNAL_drawThree

%% fcn_INTERNAL_drawAxles
function stepLines = fcn_INTERNAL_drawAxles(demoAxes, scene, runs, frames, stepIndex, yawRates)
% Panel 3, one frame: three cars and their paths from above, and how much load has
% moved from the inner to the outer wheel, at the front and at the rear axle
stepLines = {};
c = fcn_INTERNAL_colors;
carColors = [c.Green; c.Blue; c.Orange];
now = frames(stepIndex);
lineWidths = [5 2.5 2.5];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	mapAxes = fcn_INTERNAL_tile(demoAxes, [0.09 0.40 0.51 0.33]);
	allPlaces = vertcat(runs.Place);
	set(mapAxes, 'DataAspectRatio', [1 1 1], 'XLim', [min(allPlaces(:,1)) - 8, max(allPlaces(:,1)) + 8], 'YLim', [min(allPlaces(:,2)) - 8, max(allPlaces(:,2)) + 8]);
	xlabel(mapAxes, 'X [m]', 'FontWeight', 'bold');
	ylabel(mapAxes, 'Y [m]', 'FontWeight', 'bold');
	title(mapAxes, sprintf('from above, cars drawn x%g', scene.CarGain), 'FontSize', 10);
	for ith_car = 1:3
		held.Paths(ith_car) = plot(mapAxes, 0, 0, '-', 'LineWidth', lineWidths(ith_car), 'Color', carColors(ith_car,:));
		held.Cars(ith_car) = patch(mapAxes, 0, 0, carColors(ith_car,:), 'EdgeColor', 'k', 'LineWidth', 1);
	end
	places = {'both on the road', sprintf('only the FRONT %g m up', scene.Height), sprintf('only the REAR %g m up', scene.Height)};
	names = arrayfun(@(ith_car) {places{ith_car}, sprintf('%.1f deg/s', yawRates(ith_car))}, 1:3, 'UniformOutput', false);
	fcn_INTERNAL_listNames(demoAxes, 'the same steering, and it turns by:', names, carColors, '');
	wheelPairs = [4 1; 3 2];                                % outer and inner wheel, in front and at the rear
	plotNames = {{'Load moved to the', 'outer FRONT wheel [kN]'}, {'Load moved to the', 'outer REAR wheel [kN]'}};
	for ith_plot = 2:-1:1
		measure = @(run) (run.TireForces(:,wheelPairs(ith_plot,1)) - run.TireForces(:,wheelPairs(ith_plot,2)))/2;
		plotAxes(ith_plot) = fcn_INTERNAL_tile(demoAxes, [0.10 + 0.49*(ith_plot - 1), 0.065, 0.38, 0.25]);
		held.Dots(:,ith_plot) = fcn_INTERNAL_plotCurves(plotAxes(ith_plot), runs, measure, carColors, lineWidths);
		largest(ith_plot) = max(arrayfun(@(run) max(measure(run)), runs));
		xlabel(plotAxes(ith_plot), 'Time [s]', 'FontWeight', 'bold');
		ylabel(plotAxes(ith_plot), plotNames{ith_plot}, 'FontWeight', 'bold');
	end
	set(plotAxes, 'XLim', runs(1).Times([1 end])', 'YLim', max(largest)*[-0.08 1.1]);
	setappdata(demoAxes, 'demoPanels_held', held);
end
outline = scene.CarGain*[2.2 0; 1.5 0.9; -2.2 0.9; -2.2 -0.9; 1.5 -0.9];                  % m, its front is pointed
for ith_car = 1:3
	place = runs(ith_car).Place;
	heading = place(now,3);
	corners = place(now,1:2) + outline*[cos(heading) sin(heading); -sin(heading) cos(heading)];
	set(held.Paths(ith_car), 'XData', place(1:now,1), 'YData', place(1:now,2));
	set(held.Cars(ith_car), 'XData', corners(:,1), 'YData', corners(:,2));
end
fcn_INTERNAL_moveDots(held.Dots, runs(1).Times, now);
end % Ends fcn_INTERNAL_drawAxles

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, points)
% Panel 5: the main points, each with the numbers that show it. Only what the
% panels before it show belongs here (L042)
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
numPoints = size(points, 1);
textAxes = fcn_INTERNAL_blankTile(demoAxes, [0.04 0.06 0.92 0.68]);
set(textAxes, 'YLim', [0 numPoints]);
for ith_point = 1:numPoints
	rowMiddle = numPoints + 0.5 - ith_point;
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 1, 0.86], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none');
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 0.075, 0.86], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none');
	text(textAxes, 0.037, rowMiddle, sprintf('%d', ith_point), 'FontSize', 20, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.10, rowMiddle + 0.15, points{ith_point,1}, 'FontSize', 13, 'FontWeight', 'bold');
	text(textAxes, 0.10, rowMiddle - 0.15, points{ith_point,2}, 'FontSize', 11, 'Color', [0.25 0.25 0.25]);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_plotCurves
function dots = fcn_INTERNAL_plotCurves(plotAxes, runs, measure, carColors, lineWidths)
% One curve per car, and dots that will move along them. Each dot keeps its values
for ith_car = 1:numel(runs)
	plot(plotAxes, runs(ith_car).Times, measure(runs(ith_car)), '-', 'LineWidth', lineWidths(ith_car), 'Color', carColors(ith_car,:));
end
for ith_car = numel(runs):-1:1
	values = measure(runs(ith_car));
	dots(ith_car,1) = plot(plotAxes, 0, values(1), 'o', 'MarkerSize', 8, 'MarkerFaceColor', carColors(ith_car,:), 'MarkerEdgeColor', 'k', 'UserData', values);
end
end % Ends fcn_INTERNAL_plotCurves

%% fcn_INTERNAL_moveDots
function fcn_INTERNAL_moveDots(dots, times, now)
% Puts every dot at this sample of its curve
for ith_dot = 1:numel(dots)
	set(dots(ith_dot), 'XData', times(now), 'YData', dots(ith_dot).UserData(now));
end
end % Ends fcn_INTERNAL_moveDots

%% fcn_INTERNAL_listNames
function fcn_INTERNAL_listNames(demoAxes, heading, names, nameColors, note)
% Beside the cars: what each color stands for
nameAxes = fcn_INTERNAL_blankTile(demoAxes, [0.64 0.38 0.35 0.35]);
text(nameAxes, 0, 0.95, heading, 'FontWeight', 'bold', 'FontSize', 11);
for ith_name = 1:numel(names)
	text(nameAxes, 0, 1.02 - 0.22*ith_name, names{ith_name}, 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.85*nameColors(ith_name,:), 'VerticalAlignment', 'top');
end
text(nameAxes, 0, 0.04, note, 'FontWeight', 'bold', 'FontSize', 11, 'Color', [0.5 0.5 0.5]);
end % Ends fcn_INTERNAL_listNames

%% fcn_INTERNAL_markBump
function fcn_INTERNAL_markBump(plotAxes, scene, run)
% Yellow bands while the front, and then the rear, right wheel is on the bump
yLimits = get(plotAxes, 'YLim');
rearPlace = -scene.Vehicle.DistancesCGFromRearAxle;
for wheelPlace = [rearPlace + scene.Vehicle.DistancesWheelbase, rearPlace]
	pastStart = run.Place(:,1) + wheelPlace - scene.BumpStation;
	onBump = run.Times(pastStart >= 0 & pastStart <= scene.BumpLength);
	patch(plotAxes, onBump([1 end end 1]), yLimits([1 1 2 2]), [1 0.85 0.30], 'FaceAlpha', 0.35, 'EdgeColor', 'none');
end
set(plotAxes, 'Layer', 'top');
xlabel(plotAxes, 'Time [s]; yellow: front, then rear wheel on the bump', 'FontWeight', 'bold', 'FontSize', 9);
end % Ends fcn_INTERNAL_markBump

%% fcn_INTERNAL_drawCar
function carHandles = fcn_INTERNAL_drawCar(rearAxes, scene, bodyColor)
% The road and the car on it, at rest, seen from the rear
c = fcn_INTERNAL_colors;
carHandles.Road = patch(rearAxes, 0, 0, c.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
carHandles.RoadLine = plot(rearAxes, 0, 0, '-', 'LineWidth', 2.5, 'Color', c.Road);
carHandles.Stick = fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, struct(), PlotDetails=struct('AxesHandle', rearAxes, 'MotionDrawGain', scene.Gain, 'Color', bodyColor));
set(rearAxes, 'DataAspectRatio', [1 1 1]);
fcn_INTERNAL_moveCar(carHandles, scene, [0 0], 0, 0, [0 0]);
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_moveCar
function fcn_INTERNAL_moveCar(carHandles, scene, roadHeights, bodyHeight, bodyRoll, tireHeights)
% Puts a drawn car, and the road under each wheel ([left right]), where they are
% now. Road and motion are drawn with the same gain
roadAcross = [-1.8; -0.25; 0.25; 1.8];
roadUp = scene.Gain*roadHeights([1 1 2 2])';
set(carHandles.Road, 'XData', [roadAcross; 1.8; -1.8], 'YData', [roadUp; -0.6; -0.6]);
set(carHandles.RoadLine, 'XData', roadAcross, 'YData', roadUp);
vehicleStates = struct('BodyHeight', bodyHeight, 'BodyRoll', bodyRoll, 'TireHeights', tireHeights);
fcn_VD_plotVehicleStickFigureRear(scene.Vehicle, vehicleStates, PlotDetails=struct('Handles', carHandles.Stick, 'MotionDrawGain', scene.Gain));
end % Ends fcn_INTERNAL_moveCar

%% fcn_INTERNAL_arrow
function fcn_INTERNAL_arrow(thisAxes, from, to, arrowColor)
% A thick arrow
along = (to - from)/norm(to - from);
across = [-along(2) along(1)];
headLength = min(0.17, 0.7*norm(to - from));
headBase = to - headLength*along;
plot(thisAxes, [from(1) headBase(1)], [from(2) headBase(2)], '-', 'Color', arrowColor, 'LineWidth', 5);
head = [to; headBase + 0.09*across; headBase - 0.09*across];
patch(thisAxes, head(:,1), head(:,2), arrowColor, 'EdgeColor', 'none');
end % Ends fcn_INTERNAL_arrow

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels: a car is known by its roll axis
c = struct('Road', [0.55 0.55 0.55], 'Body', [0.85 0.33 0.10], 'Teal', [0.10 0.50 0.50], 'Dark', [0.2 0.2 0.2], ...
	'Green', [0.20 0.68 0.30], 'Sky', [0.30 0.70 0.90], 'Violet', [0.45 0.20 0.65], ...     % axis on the road, 0.1 m and 0.2 m up
	'Pink', [0.95 0.45 0.65], 'Blue', [0.10 0.35 0.75], 'Orange', [0.93 0.60 0.00]);        % with bars; only the front, only the rear up
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_blankTile
function thisAxes = fcn_INTERNAL_blankTile(demoAxes, place)
% Axes that only hold words
thisAxes = fcn_INTERNAL_tile(demoAxes, place);
set(thisAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
end % Ends fcn_INTERNAL_blankTile

%% fcn_INTERNAL_tile
function thisAxes = fcn_INTERNAL_tile(demoAxes, place)
% New axes between the narration and the control strip. place: [left bottom width
% height]; left and width are fractions of the figure, bottom and height go from 0,
% just above the strip, to 0.77, just below the narration. The navigator deletes
% every axes tagged 'demoPanels_tile' before the next panel (fcn_VD_demoPanels)
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
figurePixels = getpixelposition(demoFigure);
lowest = 180/figurePixels(4);                               % the strip is 172 pixels tall
scaleUp = (plotBox(2) + plotBox(4) - lowest)/0.77;
thisAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', [place(1), lowest + scaleUp*place(2), place(3), scaleUp*place(4)]);
hold(thisAxes, 'on');
grid(thisAxes, 'on');
box(thisAxes, 'on');
end % Ends fcn_INTERNAL_tile
