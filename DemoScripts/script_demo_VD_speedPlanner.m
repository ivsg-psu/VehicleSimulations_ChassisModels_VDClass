%% script_demo_VD_speedPlanner
% Demo: planning the fastest safe speed along a road. Panel 1: a road with a bend,
% and the two limits on the speed. Panel 2: the plan for the bend, and how turning
% and braking share the friction. Panel 3: an obstacle ahead, with braking in time
% and too late. Panel 4: the same with less and with more friction. Panel 5: an
% obstacle on the Penn State test track, reached in both directions. Panel 6: why
% one direction takes longer. Panel 7: the main points. Panels 2, 3 and 5 are
% animated, once each.
%
% The plans come from fcn_VD_computeSpeedProfile and, with an obstacle, from
% fcn_VD_computePredictiveSafetySpeedProfile. Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_speedPlanner.md.
%
% It replaces two demonstrations by Jaime Rodriguez, of 2026_07_10 and
% 2026_07_18, in Functions/SpeedPlannerCodes: panels 3 and 4 are after
% script_demo_predictiveSafetySpeedPlanning_basic, and panels 5 and 6 after
% script_demo_predictiveSafetySpeedPlanning, with its obstacle, speed and friction.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_speedPlanner
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_speedPlanner
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s and distances in m.
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_speedPlanner
%   % * First write (W204), after pictures of it

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
friction = 0.6;                      % all panels; panel 4 compares it with the others
frictionsCompared = [0.2 0.4 0.6 0.8 1.0];   % panel 4; friction must be one of them
frictionMargin = 0.9;                % the share of the friction that the plans may use
straightLength = 100;                % m, before and after the bend, panels 1 and 2
spiralLength = 30;                   % m, over which the road begins, and ends, to turn
bendRadius = 50;                     % m
bendSpeed = 25;                      % m/s, the posted speed, panels 1 and 2
obstacleSpeed = 20;                  % m/s, panels 3 to 7
lateDistance = 25;                   % m before the obstacle, where the late driver brakes, panel 3
trackObstacle = [441.120 97.029];    % m, [East North], panels 5 and 6
timesFaster = 2;                     % panel 2 plays this many times faster than real time; 3 and 5 in real time
secondsPerFrame = 0.04;              % s, all animations
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_computeSpeedProfile','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Plan a safe speed: a bend, an obstacle, and a test track', demoLabel);

%% The work: every result the panels show, computed first
% It takes about a second, so nothing is stored in a file
clear demoRecompute
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
usableFriction = @(mu) frictionMargin*mu*9.81;                                             % m/s^2, the most a plan may use

% Panels 1 and 2: a road with one bend, and its plan
bendPlan = fcn_INTERNAL_planBend(friction, frictionMargin, [straightLength spiralLength bendRadius], bendSpeed);

% Panels 3 and 4: an obstacle on a straight road, far enough away to stop in time
plannerSettings = struct('U_posted', obstacleSpeed, 'U_initial', obstacleSpeed, 'U_terminal', 0, 'lambda', frictionMargin, 'g', 9.81);
farAway = ceil(obstacleSpeed^2/(2*usableFriction(min(frictionsCompared)))) + 20;           % m
clear stopPlans trackDrives   % another demo run from the same menu may have left its own (B025)
for ith_friction = numel(frictionsCompared):-1:1
	stopPlans(ith_friction) = fcn_INTERNAL_planStop([0 0; farAway+20 0], [farAway -2; farAway 2], frictionsCompared(ith_friction), plannerSettings);
end
dryPlan = stopPlans(frictionsCompared == friction);
latePlan = fcn_INTERNAL_planStop([0 0; lateDistance+20 0], [lateDistance -2; lateDistance 2], friction, plannerSettings);

% Panels 5 and 6: the test track, counter-clockwise and then clockwise
testTrack = fcn_INTERNAL_loadTrack(trackObstacle);
trackPlans = [fcn_INTERNAL_planStop(testTrack.Center, testTrack.Obstacle, friction, plannerSettings), ...
	fcn_INTERNAL_planStop(flipud(testTrack.Center), testTrack.Obstacle, friction, plannerSettings)];

% The numbers the texts give
bendSpeedLimit = sqrt(usableFriction(friction)*bendRadius);                                % m/s, by hand
bendBrakingDistance = bendPlan.ArcStation(1) - bendPlan.BrakingStation;                    % m, before the tightest part
brakingDistances = [stopPlans.BrakingDistance];                                            % m, one per friction
trackDistances = [trackPlans.BrakingDistance];                                             % m, counter-clockwise, clockwise
whileBraking = @(plan) plan.Station >= -plan.BrakingDistance;
mostTurning = arrayfun(@(plan) max(plan.TurningShare(whileBraking(plan))), trackPlans);    % shares of the usable friction
leastBraking = arrayfun(@(plan) min(plan.BrakingShare(whileBraking(plan))), trackPlans);
frictionRatio = friction/frictionsCompared(1);

% What the animations show: where each car is at each frame. Each plays once, then
% stands still for a moment
driveAt = @(station, speed, factor) fcn_INTERNAL_driveInTime(station, speed, secondsPerFrame*factor);
bendDrive = driveAt(bendPlan.Station, bendPlan.Speed, timesFaster);
cruiseFrom = -50;                                                                          % m from the obstacle, panel 3
isShown = dryPlan.Station >= cruiseFrom;
stopDrives = [driveAt(dryPlan.Station(isShown), dryPlan.Speed(isShown), 1), ...
	driveAt([cruiseFrom; latePlan.Station], [obstacleSpeed; latePlan.LateSpeed], 1)];
trackFrom = -ceil(max(trackDistances)) - 8;                                                % m from the obstacle, panel 5
for ith_way = 2:-1:1
	isShown = trackPlans(ith_way).Station >= trackFrom;
	trackDrives(ith_way) = driveAt(trackPlans(ith_way).Station(isShown), trackPlans(ith_way).Speed(isShown), 1);
end
numFrames = @(drives) max(arrayfun(@(drive) numel(drive.Times), drives)) + round(secondsAtEnd/secondsPerFrame);

%% The panels: one per step of the story
makePanel = @(heading, body, numSteps, seconds, drawFunction) struct('Lines', {[{heading}; cellstr(body)]}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
panels = [ ...
	makePanel('Panel 1 (goal): Plan the fastest safe speed on a road', sprintf(['First for a bend, then for an obstacle, then on a test track. Here the posted speed is %g m/s. In the bend, friction (%g) allows only %.1f m/s: ' ...
		'faster, and the car slides out. The plans keep %.0f%% of the friction in reserve. Where must the car start to brake?'], bendSpeed, friction, bendSpeedLimit, 100*(1 - frictionMargin)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawGoal(demoAxes, prius, bendPlan)); ...
	makePanel('Panel 2: The plan for the bend', sprintf(['Braking starts %.1f m before the tightest part of the bend, while the road is still straight. Turning and braking share the friction: as turning takes more, less is left for braking. ' ...
		'In the tightest part turning takes all of it, so the speed is constant. Then the car speeds up again. Shown %g times faster than real time.'], bendBrakingDistance, timesFaster), ...
		numFrames(bendDrive), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawBend(demoAxes, prius, bendPlan, bendDrive, stepIndex)); ...
	makePanel('Panel 3: An obstacle blocks the road', sprintf(['Two drives on a straight road, both at %g m/s, with friction %g. Black, the plan: braking starts %.1f m before the obstacle, and the car just stops. ' ...
		'Pink: braking starts only %g m before it, and the car hits the obstacle at %.1f m/s. Shown in real time.'], obstacleSpeed, friction, dryPlan.BrakingDistance, lateDistance, latePlan.HitSpeed), ...
		numFrames(stopDrives), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawObstacle(demoAxes, prius, stopDrives, latePlan.HitSpeed, stepIndex)); ...
	makePanel('Panel 4: The same obstacle with other friction', sprintf(['Still from %g m/s. Friction %.1f needs %.1f m to stop, %.1f needs %.1f m, and %.1f needs %.1f m: with %g times less friction, the distance is %.0f times longer. ' ...
		'The gray line is worked out by hand: speed^2 / (2 x %g x friction x 9.81 m/s^2).'], obstacleSpeed, frictionsCompared(end), brakingDistances(end), friction, dryPlan.BrakingDistance, ...
		frictionsCompared(1), brakingDistances(1), frictionRatio, brakingDistances(1)/dryPlan.BrakingDistance, frictionMargin), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawFrictions(demoAxes, stopPlans, friction, obstacleSpeed, usableFriction)); ...
	makePanel('Panel 5: The Penn State test track, in both directions', sprintf(['The obstacle stands where a turn begins, or ends. Two separate drives, drawn together, both at %g m/s with friction %g. The colored lines and bars grow while a car brakes. ' ...
		'Counter-clockwise, braking takes %.1f m, and clockwise %.1f m: %.0f%% more, for the same obstacle. Shown in real time.'], obstacleSpeed, friction, trackDistances, 100*(trackDistances(2)/trackDistances(1) - 1)), ...
		numFrames(trackDrives), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawTrack(demoAxes, prius, testTrack, trackPlans, trackDrives, stepIndex)); ...
	makePanel('Panel 6: Friction for turning is not there for braking', sprintf(['Clockwise, the turn is tighter: turning uses up to %.0f%% of the friction while the car brakes, which leaves %.0f%% for braking there. (The squares of the two shares add up to 1, not the shares.) ' ...
		'Counter-clockwise, turning uses at most %.0f%%, which leaves %.0f%%: almost a straight road (black).'], 100*mostTurning(2), 100*leastBraking(2), 100*mostTurning(1), 100*leastBraking(1)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawShares(demoAxes, dryPlan, trackPlans, trackFrom)); ...
	makePanel('Panel 7 (main points): Brake early enough, and earlier still in a turn or on a slippery road', { ...
		'1. Friction limits the speed in a bend, so braking starts before the bend (panel 2).', ...
		sprintf('2. Braking too late means a hit: at %.1f m/s here (panel 3). With %g times less friction, braking takes %.0f times the distance (panel 4).', latePlan.HitSpeed, frictionRatio, brakingDistances(1)/dryPlan.BrakingDistance), ...
		'3. Turning takes friction away from braking, so braking in a turn must start earlier (panels 5 and 6).'}', ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawDistances(demoAxes, stopPlans([end 1]), dryPlan, trackPlans, obstacleSpeed))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_speedPlanner', StartPanel=startPanel, FigureSize=[1000 900]);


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

%% fcn_INTERNAL_planBend
function plan = fcn_INTERNAL_planBend(friction, frictionMargin, lengths, postedSpeed)
% The road of panels 1 and 2, and the speed plan on it. lengths: [straight spiral
% radius], m. The spirals turn the road a part of its 90 degrees, and the arc the rest
[straightLength, spiralLength, bendRadius] = deal(lengths(1), lengths(2), lengths(3));
roadPieces = struct( ...
	'type',    {'straight', 'spiral', 'arc', 'spiral', 'straight'}, ...
	'length',  {straightLength, spiralLength, [], spiralLength, straightLength}, ...
	'radius',  {[], [], bendRadius, [], []}, ...
	'angle',   {[], [], pi/2 - spiralLength/bendRadius, [], []}, ...
	'k_start', {[], 0, [], 1/bendRadius, []}, ...
	'k_end',   {[], 1/bendRadius, [], 0, []}, ...
	'grade',   []);
frictionPieces = struct('mu_default', friction, 's_start', [], 's_end', [], 'mu', []);
[road, mu] = fcn_VD_buildSampleRoad(roadPieces, frictionPieces, 0.1, -1);
settings = struct('U_posted', postedSpeed, 'U_initial', postedSpeed, 'U_terminal', postedSpeed, 'lambda', frictionMargin, 'g', 9.81);
[speed, details] = fcn_VD_computeSpeedProfile(road, mu, settings, -1);
usableFriction = frictionMargin*friction*9.81;                                             % m/s^2
plan = struct('Station', road.s, 'X', road.x, 'Y', road.y, 'Heading', road.psi, 'Speed', speed, ...
	'PostedSpeed', postedSpeed, 'BendLimit', sqrt(usableFriction./max(abs(road.kappa), 1E-9)), ...
	'TurningShare', abs(details.a_y)/usableFriction, 'ForwardShare', details.a_x/usableFriction, ...
	'ArcStation', road.segments(3,:), 'BrakingStation', road.s(find(speed < postedSpeed - 1E-3, 1)), 'Radius', bendRadius);
end % Ends fcn_INTERNAL_planBend

%% fcn_INTERNAL_planStop
function plan = fcn_INTERNAL_planStop(path, obstacle, friction, settings)
% The plan to stop before an obstacle. Station is measured from the obstacle, so it
% is negative before it
[speed, road, ~, obstacleStation, ~, brakingDistance, details] = fcn_VD_computePredictiveSafetySpeedProfile(path, obstacle, friction, settings, 0.1, []);
usableFriction = settings.lambda*friction*settings.g;                                      % m/s^2
brakingShare = max(-details.a_x, 0)/usableFriction;
brakingShare(end) = brakingShare(end-1);                                                   % at rest, the last point, the planner gives 0
plan = struct('Friction', friction, 'Station', road.s - obstacleStation, 'X', road.x, 'Y', road.y, 'Heading', road.psi, ...
	'Speed', speed, 'TurningShare', abs(details.a_y)/usableFriction, 'BrakingShare', brakingShare, 'BrakingDistance', brakingDistance, ...
	'LateSpeed', details.U_actual_predicted, 'HitSpeed', details.U_impact_predicted);      % braking as hard as allowed from the start of the path
end % Ends fcn_INTERNAL_planStop

%% fcn_INTERNAL_loadTrack
function track = fcn_INTERNAL_loadTrack(obstacleNear)
% The mapped edges of the test track, the path in the middle between them, and an
% obstacle across 60% of the track, at the point of that path nearest obstacleNear
edges = load(fullfile('Data', 'testTrackBoundariesXY.mat'), 'outerBoundaryXY', 'innerBoundaryXY');
outerEdge = fcn_INTERNAL_openLoop(edges.outerBoundaryXY);
innerEdge = fcn_INTERNAL_openLoop(edges.innerBoundaryXY);

% Both edges in the same direction, from the same place
if sign(fcn_INTERNAL_loopArea(outerEdge)) ~= sign(fcn_INTERNAL_loopArea(innerEdge))
	innerEdge = flipud(innerEdge);
end
[~, nearest] = min(vecnorm(innerEdge - outerEdge(1,:), 2, 2));
innerEdge = innerEdge([nearest:end 1:nearest-1],:);

% The same number of points on each, and the path between them, counter-clockwise
numPoints = 1200;
outerPoints = fcn_INTERNAL_evenPoints(outerEdge, numPoints);
innerPoints = fcn_INTERNAL_evenPoints(innerEdge, numPoints);
if fcn_INTERNAL_loopArea(outerPoints + innerPoints) < 0
	outerPoints = flipud(outerPoints);
	innerPoints = flipud(innerPoints);
end
center = (outerPoints + innerPoints)/2;

[~, here] = min(vecnorm(center - obstacleNear, 2, 2));
along = center(mod(here, numPoints) + 1,:) - center(mod(here - 2, numPoints) + 1,:);
across = [-along(2) along(1)]/norm(along);
halfLength = 0.3*norm(outerPoints(here,:) - innerPoints(here,:));                          % m
track = struct('Outer', outerEdge([1:end 1],:), 'Inner', innerEdge([1:end 1],:), 'Center', center, 'Obstacle', center(here,:) + halfLength*[-across; across]);
end % Ends fcn_INTERNAL_loadTrack

%% fcn_INTERNAL_openLoop
function points = fcn_INTERNAL_openLoop(points)
% A loop's points without empty rows, and without the first point again at the end
points = points(~any(isnan(points), 2),:);
if norm(points(end,:) - points(1,:)) < 1E-6
	points = points(1:end-1,:);
end
end % Ends fcn_INTERNAL_openLoop

%% fcn_INTERNAL_loopArea
function area = fcn_INTERNAL_loopArea(points)
% The area inside a loop, positive when the points go counter-clockwise
nextPoints = points([2:end 1],:);
area = sum(points(:,1).*nextPoints(:,2) - nextPoints(:,1).*points(:,2))/2;
end % Ends fcn_INTERNAL_loopArea

%% fcn_INTERNAL_evenPoints
function evenPoints = fcn_INTERNAL_evenPoints(points, numPoints)
% numPoints points at even distances along a loop
points = points([1:end 1],:);
station = [0; cumsum(vecnorm(diff(points), 2, 2))];
evenPoints = interp1(station/station(end), points, linspace(0, 1, numPoints + 1)');
evenPoints = evenPoints(1:numPoints,:);
end % Ends fcn_INTERNAL_evenPoints

%% fcn_INTERNAL_driveInTime
function drive = fcn_INTERNAL_driveInTime(station, speed, deltaT)
% Where the car is, and how fast, at times deltaT apart. Between two points the
% acceleration is taken as constant, so the time is the distance over the mean speed
timeAtStation = [0; cumsum(diff(station)./((speed(1:end-1) + speed(2:end))/2))];            % s
times = [0:deltaT:timeAtStation(end), timeAtStation(end)]';
drive = struct('Times', times, 'Station', interp1(timeAtStation, station, times), 'Speed', interp1(timeAtStation, speed, times));
end % Ends fcn_INTERNAL_driveInTime

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, vehicleParameters, plan)
% Panel 1: the road from above, and the two limits on the speed
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
fcn_INTERNAL_bendRoad(demoAxes, vehicleParameters, plan);
limitAxes = fcn_INTERNAL_namedTile(demoAxes, [0.55 0.08 0.42 0.67], 'Distance along the road [m]', 'Speed [m/s]');
fcn_INTERNAL_speedLimits(limitAxes, plan);
set(limitAxes, 'XLim', plan.Station([1 end])', 'YLim', [0 1.6*plan.PostedSpeed]);
text(limitAxes, mean(plan.ArcStation), min(plan.BendLimit) - 1.5, sprintf('%.1f m/s', min(plan.BendLimit)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12, 'Color', c.Turning);
legend(limitAxes, {'posted speed', 'limit in the bend'}, 'Location', 'southwest', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawBend
function stepLines = fcn_INTERNAL_drawBend(demoAxes, vehicleParameters, plan, drive, stepIndex)
% Panel 2, one frame: the car on the road, the plan, and the shares of the friction
stepLines = {};
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	c = fcn_INTERNAL_colors;
	[held.Car, held.BigCar] = fcn_INTERNAL_bendRoad(demoAxes, vehicleParameters, plan);
	held.Words = text(held.Car.Axes, 0.05, 0.90, '', 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 13);
	speedAxes = fcn_INTERNAL_namedTile(demoAxes, [0.55 0.45 0.42 0.31], '', 'Speed [m/s]');
	fcn_INTERNAL_speedLimits(speedAxes, plan);
	plot(speedAxes, plan.Station, plan.Speed, '-', 'LineWidth', 2.5, 'Color', c.Plan);
	plot(speedAxes, plan.BrakingStation, plan.PostedSpeed, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Braking, 'MarkerEdgeColor', 'none');
	legend(speedAxes, {'posted speed', 'limit in the bend', 'plan', 'braking starts'}, 'Location', 'southwest', 'FontSize', 10, 'AutoUpdate', 'off');
	set(speedAxes, 'YLim', plan.PostedSpeed*[0.2 1.2]);
	shareAxes = fcn_INTERNAL_namedTile(demoAxes, [0.55 0.07 0.42 0.31], 'Distance along the road [m]', 'Share of the friction');
	plot(shareAxes, plan.Station, plan.TurningShare, '-', 'LineWidth', 4, 'Color', c.Turning);
	plot(shareAxes, plan.Station, max(-plan.ForwardShare, 0), '-', 'LineWidth', 2.5, 'Color', c.Braking);
	plot(shareAxes, plan.Station, max(plan.ForwardShare, 0), '-', 'LineWidth', 2.5, 'Color', c.Faster);
	legend(shareAxes, {'turning', 'braking', 'speeding up'}, 'Location', 'west', 'FontSize', 10, 'AutoUpdate', 'off');
	set(shareAxes, 'YLim', [0 1.1]);
	set([speedAxes shareAxes], 'XLim', plan.Station([1 end])');
	held.Dot = plot(speedAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Plan, 'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
	held.ShareDots = [fcn_INTERNAL_dot(shareAxes, c.Turning), fcn_INTERNAL_dot(shareAxes, c.Braking), fcn_INTERNAL_dot(shareAxes, c.Faster)];
	setappdata(demoAxes, 'demoPanels_held', held);
end
now = min(stepIndex, numel(drive.Times));
station = drive.Station(now);
pose = interp1(plan.Station, [plan.X plan.Y plan.Heading plan.TurningShare plan.ForwardShare], station);
fcn_INTERNAL_placeCar(held.BigCar, held.Car, pose(1:3));
set(held.Dot, 'XData', station, 'YData', drive.Speed(now));
shares = [pose(4), max(-pose(5), 0), max(pose(5), 0)];
for ith_dot = 1:3
	set(held.ShareDots(ith_dot), 'XData', station, 'YData', shares(ith_dot), 'Visible', ith_dot == 1 || shares(ith_dot) > 1E-3);
end
set(held.Words, 'String', sprintf('%4.1f s   %4.1f m/s', drive.Times(now), drive.Speed(now)));
end % Ends fcn_INTERNAL_drawBend

%% fcn_INTERNAL_drawObstacle
function stepLines = fcn_INTERNAL_drawObstacle(demoAxes, vehicleParameters, drives, hitSpeed, stepIndex)
% Panel 3, one frame: a road for each drive, and below them the speeds
stepLines = {};
c = fcn_INTERNAL_colors;
driveColors = [c.Plan; c.Late];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	across = [drives(1).Station(1) - 5, 4];                                                % m, shown before and after the obstacle
	for ith_drive = 2:-1:1
		roadAxes = fcn_INTERNAL_tile(demoAxes, [0.09, 0.42 + 0.18*(2 - ith_drive), 0.88, 0.125]);
		patch(roadAxes, across([1 2 2 1]), [-2 -2 2 2], c.Road, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
		plot(roadAxes, [0 0], [-2 2], '-', 'LineWidth', 7, 'Color', c.Obstacle);
		held.Cars(ith_drive) = fcn_VD_plotVehicleStickFigure(vehicleParameters, struct('X', across(1), 'Y', 0, 'Phi', 0), ...
			PlotDetails=struct('BodyType', "doubleTrack", 'AxesHandle', roadAxes, 'Color', driveColors(ith_drive,:)));
		held.Words(ith_drive) = text(roadAxes, 0.5, 1.18, '', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 12, 'Color', driveColors(ith_drive,:));
		set(roadAxes, 'DataAspectRatio', [1 1 1], 'XLim', across, 'YLim', [-2.6 2.6], 'YTick', [], 'XTickLabel', {});
		text(roadAxes, 1, 1.18, 'obstacle', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 12, 'Color', c.Obstacle);
	end
	speedAxes = fcn_INTERNAL_namedTile(demoAxes, [0.09 0.07 0.88 0.31], 'Distance from the obstacle [m]', 'Speed [m/s]');
	lateLine = plot(speedAxes, drives(2).Station, drives(2).Speed, '-', 'LineWidth', 6, 'Color', c.Late);
	planLine = plot(speedAxes, drives(1).Station, drives(1).Speed, '-', 'LineWidth', 2.5, 'Color', c.Plan);
	plot(speedAxes, [0 0], [0 1.15*drives(1).Speed(1)], '-', 'LineWidth', 5, 'Color', c.Obstacle);
	held.Dots = [fcn_INTERNAL_dot(speedAxes, c.Plan), fcn_INTERNAL_dot(speedAxes, c.Late)];
	legend(speedAxes, [planLine lateLine], {'plan', 'brakes too late'}, 'Location', 'southwest', 'FontSize', 11, 'AutoUpdate', 'off');
	set(speedAxes, 'XLim', across, 'YLim', [0 1.15*drives(1).Speed(1)]);
	setappdata(demoAxes, 'demoPanels_held', held);
end
ends = {'stopped', sprintf('hits the obstacle at %.1f m/s', hitSpeed)};
for ith_drive = 1:2
	drive = drives(ith_drive);
	now = min(stepIndex, numel(drive.Times));
	fcn_INTERNAL_placeCar(vehicleParameters, held.Cars(ith_drive), [drive.Station(now) 0 0]);
	set(held.Dots(ith_drive), 'XData', drive.Station(now), 'YData', drive.Speed(now));
	if now == numel(drive.Times)
		words = ends{ith_drive};
	elseif drive.Speed(now) < drive.Speed(1) - 1E-3
		words = sprintf('brakes: %.1f m/s', drive.Speed(now));
	else
		words = sprintf('%.1f m/s', drive.Speed(now));
	end
	set(held.Words(ith_drive), 'String', words);
end
end % Ends fcn_INTERNAL_drawObstacle

%% fcn_INTERNAL_drawFrictions
function stepLines = fcn_INTERNAL_drawFrictions(demoAxes, plans, friction, startSpeed, usableFriction)
% Panel 4: the plan for each friction, and the braking distance against friction
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
frictions = [plans.Friction];
distances = [plans.BrakingDistance];
leftAxes = fcn_INTERNAL_namedTile(demoAxes, [0.09 0.08 0.38 0.67], 'Distance from the obstacle [m]', 'Speed [m/s]');
rightAxes = fcn_INTERNAL_namedTile(demoAxes, [0.59 0.08 0.38 0.67], 'Friction coefficient', 'Braking distance [m]');
manyFrictions = linspace(0.75*min(frictions), 1.05*max(frictions), 200);
byHand = plot(rightAxes, manyFrictions, startSpeed^2./(2*usableFriction(manyFrictions)), '-', 'LineWidth', 3, 'Color', c.Posted);
for ith_plan = 1:numel(plans)
	thisColor = fcn_INTERNAL_frictionColor(frictions(ith_plan), friction);
	lines(ith_plan) = plot(leftAxes, plans(ith_plan).Station, plans(ith_plan).Speed, '-', 'LineWidth', 3, 'Color', thisColor); %#ok<AGROW>
	dots(ith_plan) = plot(rightAxes, frictions(ith_plan), distances(ith_plan), 'o', 'MarkerSize', 11, 'MarkerFaceColor', thisColor, 'MarkerEdgeColor', 'none'); %#ok<AGROW>
	text(rightAxes, frictions(ith_plan) + 0.03, distances(ith_plan) + 0.03*max(distances), sprintf('%.1f m', distances(ith_plan)), 'FontWeight', 'bold', 'FontSize', 11, 'Color', 0.8*thisColor);
end
plot(leftAxes, [0 0], [0 1.15*startSpeed], '-', 'LineWidth', 5, 'Color', c.Obstacle);
set(leftAxes, 'XLim', [-1.1*max(distances) 0.03*max(distances)], 'YLim', [0 1.15*startSpeed]);
legend(leftAxes, lines, compose('friction %.1f', frictions), 'Location', 'southwest', 'FontSize', 11);
set(rightAxes, 'XLim', [0 1.2*max(frictions)], 'YLim', [0 1.3*max(distances)]);
legend(rightAxes, [byHand dots(frictions == friction)], {'by hand', 'planner'}, 'Location', 'northeast', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawFrictions

%% fcn_INTERNAL_drawTrack
function stepLines = fcn_INTERNAL_drawTrack(demoAxes, vehicleParameters, track, plans, drives, stepIndex)
% Panel 5, one frame: the track, the place of the obstacle with a car from each side,
% and below them the two braking distances as bars that grow while the cars brake
stepLines = {};
c = fcn_INTERNAL_colors;
wayColors = [c.CounterClockwise; c.Clockwise];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	obstacle = mean(track.Obstacle);
	edgesX = {track.Outer(:,1), track.Inner(:,1)};
	edgesY = {track.Outer(:,2), track.Inner(:,2)};
	wholeAxes = fcn_INTERNAL_namedTile(demoAxes, [0.08 0.33 0.38 0.40], 'East [m]', 'North [m]');
	nearAxes = fcn_INTERNAL_namedTile(demoAxes, [0.57 0.33 0.40 0.40], 'East [m]', 'North [m]');
	for ith_edge = 1:2
		plot(wholeAxes, edgesX{ith_edge}, edgesY{ith_edge}, '-', 'LineWidth', 1.5, 'Color', c.Road);
		plot(nearAxes, edgesX{ith_edge}, edgesY{ith_edge}, '-', 'LineWidth', 2, 'Color', c.Road);
	end
	nearBox = obstacle([1 1 2 2]) + [-70 60 -50 60];                                       % m, the part shown larger
	plot(wholeAxes, nearBox([1 2 2 1 1]), nearBox([3 3 4 4 3]), '-', 'LineWidth', 1.5, 'Color', c.Plan);
	plot(wholeAxes, obstacle(1), obstacle(2), 's', 'MarkerSize', 8, 'MarkerFaceColor', c.Obstacle, 'MarkerEdgeColor', 'none');
	set(wholeAxes, 'DataAspectRatio', [1 1 1], 'XLim', [min(track.Outer(:,1)) max(track.Outer(:,1))] + [-30 60], 'YLim', [min(track.Outer(:,2)) max(track.Outer(:,2))] + [-30 30]);
	title(wholeAxes, 'The whole track');
	set(nearAxes, 'DataAspectRatio', [1 1 1], 'XLim', nearBox(1:2), 'YLim', nearBox(3:4));
	title(nearAxes, 'Inside the box (cars drawn 2 times larger)');
	held.BigCar = fcn_INTERNAL_largerCar(vehicleParameters, 2);
	barAxes = fcn_INTERNAL_namedTile(demoAxes, [0.22 0.07 0.75 0.14], 'Distance since braking started [m]', '');
	set(barAxes, 'XLim', [0 1.3*max([plans.BrakingDistance])], 'YLim', [0.4 2.6], 'YTick', [1 2], 'YTickLabel', {'clockwise', 'counter-clockwise'}, 'YGrid', 'off', 'FontSize', 11);
	for ith_way = 2:-1:1
		held.Trails(ith_way) = plot(nearAxes, NaN, NaN, '-', 'LineWidth', 3, 'Color', wayColors(ith_way,:));
		held.Cars(ith_way) = fcn_VD_plotVehicleStickFigure(held.BigCar, struct('X', obstacle(1), 'Y', obstacle(2), 'Phi', 0), ...
			PlotDetails=struct('BodyType', "doubleTrack", 'AxesHandle', nearAxes, 'Color', wayColors(ith_way,:)));
		held.Bars(ith_way) = patch(barAxes, [0 0 0 0], 3 - ith_way + 0.36*[-1 -1 1 1], wayColors(ith_way,:), 'EdgeColor', 'none');
		held.Words(ith_way) = text(barAxes, 0, 3 - ith_way, '', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 0.8*wayColors(ith_way,:));
	end
	plot(nearAxes, track.Obstacle(:,1), track.Obstacle(:,2), '-', 'LineWidth', 6, 'Color', c.Obstacle);
	text(nearAxes, obstacle(1) + 5, obstacle(2) - 3, 'obstacle', 'FontWeight', 'bold', 'FontSize', 11, 'Color', c.Obstacle);
	setappdata(demoAxes, 'demoPanels_held', held);
end
areDone = false(1, 2);
for ith_way = 1:2
	plan = plans(ith_way);
	drive = drives(ith_way);
	now = min(stepIndex, numel(drive.Times));
	station = drive.Station(now);
	areDone(ith_way) = now == numel(drive.Times);
	fcn_INTERNAL_placeCar(held.BigCar, held.Cars(ith_way), interp1(plan.Station, [plan.X plan.Y plan.Heading], station));
	isBraked = plan.Station >= -plan.BrakingDistance & plan.Station <= station;
	set(held.Trails(ith_way), 'XData', plan.X(isBraked), 'YData', plan.Y(isBraked));
	braked = max(station + plan.BrakingDistance, 0);                                       % m
	set(held.Bars(ith_way), 'XData', [0 braked braked 0]);
	set(held.Words(ith_way), 'Position', [braked + 0.6, 3 - ith_way, 0], 'String', sprintf('%.1f m', braked));
end
if all(areDone)
	set(held.Words(2), 'String', sprintf('%.1f m: %.1f m more', plans(2).BrakingDistance, plans(2).BrakingDistance - plans(1).BrakingDistance));
end
end % Ends fcn_INTERNAL_drawTrack

%% fcn_INTERNAL_drawShares
function stepLines = fcn_INTERNAL_drawShares(demoAxes, straightPlan, trackPlans, showFrom)
% Panel 6: speed, and the shares of the friction, on a straight road and on the track
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
plans = [straightPlan trackPlans];
planColors = [c.Plan; c.CounterClockwise; c.Clockwise];
widths = [7 3 3];
measures = {'Speed', 'Speed [m/s]', [0 1.15*max(straightPlan.Speed)]; 'TurningShare', 'Share for turning', [0 1.1]; 'BrakingShare', 'Share for braking', [0 1.1]};
for ith_plot = 1:3
	[measure, upName, upLimits] = measures{ith_plot,:};
	plotAxes = fcn_INTERNAL_namedTile(demoAxes, [0.09, 0.07 + 0.235*(3 - ith_plot), 0.88, 0.20], '', upName);
	for ith_plan = 1:3
		isShown = plans(ith_plan).Station >= showFrom;
		plot(plotAxes, plans(ith_plan).Station(isShown), plans(ith_plan).(measure)(isShown), '-', 'LineWidth', widths(ith_plan), 'Color', planColors(ith_plan,:));
	end
	set(plotAxes, 'XLim', [showFrom 1], 'YLim', upLimits);
	if ith_plot == 1
		legend(plotAxes, {'straight road', 'counter-clockwise', 'clockwise'}, 'Location', 'southwest', 'FontSize', 11);
	end
end
xlabel(plotAxes, 'Distance from the obstacle [m]', 'FontWeight', 'bold');
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawShares

%% fcn_INTERNAL_drawDistances
function stepLines = fcn_INTERNAL_drawDistances(demoAxes, otherPlans, dryPlan, trackPlans, startSpeed)
% Panel 7: every braking distance of panels 3 to 6, side by side
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
plans = [otherPlans(1) dryPlan trackPlans otherPlans(2)];
barColors = [fcn_INTERNAL_frictionColor(plans(1).Friction, dryPlan.Friction); c.Plan; c.CounterClockwise; c.Clockwise; fcn_INTERNAL_frictionColor(plans(5).Friction, dryPlan.Friction)];
places = {'straight road', 'straight road', 'track, counter-clockwise', 'track, clockwise', 'straight road'};
distances = [plans.BrakingDistance];
names = cell(1, 5);
barAxes = fcn_INTERNAL_namedTile(demoAxes, [0.30 0.08 0.67 0.63], sprintf('Braking distance from %g m/s [m]', startSpeed), '');
for ith_bar = 1:5
	barh(barAxes, ith_bar, distances(ith_bar), 0.62, 'FaceColor', barColors(ith_bar,:), 'EdgeColor', 'none');
	text(barAxes, distances(ith_bar) + 1.5, ith_bar, sprintf('%.1f m', distances(ith_bar)), 'FontWeight', 'bold', 'FontSize', 13);
	names{ith_bar} = sprintf('%s, friction %.1f', places{ith_bar}, plans(ith_bar).Friction);
end
set(barAxes, 'YDir', 'reverse', 'YTick', 1:5, 'YTickLabel', names, 'YGrid', 'off', 'XLim', [0 1.18*max(distances)], 'YLim', [0.4 5.6], 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawDistances

%% fcn_INTERNAL_bendRoad
function [carHandles, largerCar] = fcn_INTERNAL_bendRoad(demoAxes, vehicleParameters, plan)
% The road of panels 1 and 2 from above, 4 m wide, with the car at its start
c = fcn_INTERNAL_colors;
roadAxes = fcn_INTERNAL_namedTile(demoAxes, [0.08 0.16 0.38 0.55], 'X [m] (the car is drawn 3 times larger)', 'Y [m]');
for side = [-2 2]                                                                          % m, the two edges
	plot(roadAxes, plan.X - side*sin(plan.Heading), plan.Y + side*cos(plan.Heading), '-', 'LineWidth', 2, 'Color', c.Road);
end
isArc = plan.Station >= plan.ArcStation(1) & plan.Station <= plan.ArcStation(2);
plot(roadAxes, plan.X(isArc), plan.Y(isArc), '-', 'LineWidth', 4, 'Color', c.Turning);
text(roadAxes, mean(plan.X(isArc)) - 15, mean(plan.Y(isArc)) + 15, sprintf('radius %g m', plan.Radius), 'HorizontalAlignment', 'right', 'FontWeight', 'bold', 'FontSize', 11, 'Color', c.Turning);
set(roadAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-15 max(plan.X) + 10], 'YLim', [-15 max(plan.Y) + 10]);
largerCar = fcn_INTERNAL_largerCar(vehicleParameters, 3);
carHandles = fcn_VD_plotVehicleStickFigure(largerCar, struct('X', 0, 'Y', 0, 'Phi', 0), PlotDetails=struct('BodyType', "doubleTrack", 'AxesHandle', roadAxes, 'Color', c.Plan));
end % Ends fcn_INTERNAL_bendRoad

%% fcn_INTERNAL_speedLimits
function fcn_INTERNAL_speedLimits(plotAxes, plan)
% The posted speed and the limit in the bend, along the road
c = fcn_INTERNAL_colors;
plot(plotAxes, plan.Station([1 end]), plan.PostedSpeed*[1 1], '-', 'LineWidth', 7, 'Color', c.Posted);
plot(plotAxes, plan.Station, plan.BendLimit, '-', 'LineWidth', 5, 'Color', c.Turning);
end % Ends fcn_INTERNAL_speedLimits

%% fcn_INTERNAL_largerCar
function largerCar = fcn_INTERNAL_largerCar(vehicleParameters, factor)
% The car's outline, this many times larger, so it can be seen on a long road
largerCar = struct('TireRadius', 0.3*factor, 'TireWidth', 0.2*factor);                    % m
for fieldName = ["DistancesWheelbase", "DistancesCGFromRearAxle", "DistancesFrontOverhang", "DistancesRearOverhang", "DistancesWidth", "DistancesFrontTrack", "DistancesRearTrack"]
	largerCar.(fieldName) = factor*vehicleParameters.(fieldName);
end
end % Ends fcn_INTERNAL_largerCar

%% fcn_INTERNAL_placeCar
function fcn_INTERNAL_placeCar(descriptor, carHandles, pose)
% Moves a drawn car. pose: [X Y heading] of its front bumper, the point the planner
% moves; the drawing needs the center of gravity, a little behind it
toFront = descriptor.DistancesWheelbase - descriptor.DistancesCGFromRearAxle + descriptor.DistancesFrontOverhang;
fcn_VD_plotVehicleStickFigure(descriptor, struct('X', pose(1) - toFront*cos(pose(3)), 'Y', pose(2) - toFront*sin(pose(3)), 'Phi', pose(3)), ...
	PlotDetails=struct('BodyType', "doubleTrack", 'Handles', carHandles));
end % Ends fcn_INTERNAL_placeCar

%% fcn_INTERNAL_dot
function dot = fcn_INTERNAL_dot(plotAxes, dotColor)
% A dot that an animation moves along a curve
dot = plot(plotAxes, NaN, NaN, 'o', 'MarkerSize', 10, 'MarkerFaceColor', dotColor, 'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
end % Ends fcn_INTERNAL_dot

%% fcn_INTERNAL_frictionColor
function thisColor = fcn_INTERNAL_frictionColor(thisFriction, usualFriction)
% Black for the friction of the other panels; for the rest, darker with more friction
c = fcn_INTERNAL_colors;
if abs(thisFriction - usualFriction) < 1E-9
	thisColor = c.Plan;
else
	thisColor = interp1([0 1.5], [0.60 0.90 0.90; 0 0.15 0.20], min(max(thisFriction, 0), 1.5));
end
end % Ends fcn_INTERNAL_frictionColor

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels
c = struct('Plan', [0 0 0], 'Late', [0.95 0.20 0.65], ...                                 % the plan with the usual friction, not in the track's turn; the late driver
	'Turning', [0.50 0.10 0.65], 'Braking', [0.85 0.10 0.10], 'Faster', [0.00 0.60 0.25], ...  % what the friction is used for
	'CounterClockwise', [0.00 0.35 0.85], 'Clockwise', [0.95 0.50 0.00], ...               % the two directions on the track
	'Obstacle', [0.50 0.25 0.05], 'Road', [0.60 0.60 0.60], 'Posted', [0.70 0.70 0.70]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_namedTile
function thisAxes = fcn_INTERNAL_namedTile(demoAxes, place, acrossName, upName)
% A tile for a plot, with the names of its axes
thisAxes = fcn_INTERNAL_tile(demoAxes, place);
xlabel(thisAxes, acrossName, 'FontWeight', 'bold');
ylabel(thisAxes, upName, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_namedTile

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
