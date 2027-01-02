%% script_demo_VD_parking
% Demo: a path into a parking spot with one turn: drive straight (approach), turn,
% and drive straight again (exit). Panel 1: the goal. Panel 2: the one standard turn.
% Panel 3: the path into one spot. Panel 4: any place and direction. Panel 5: which
% spots one turn can reach, and what backing up adds. Panel 6: a steering controller
% drives the path, and the area its body sweeps is checked against the parked cars.
% Panel 7: how wide the aisle must be for spots at 90, 60 and 45 degrees. Panel 8:
% the same paths through a T-intersection. Panel 9: the main points. Panels 2 and 5
% to 8 are animated, once each.
%
% The paths come from fcn_VD_parkingCalcEntryArcExitPaths (backing up with its input
% flagAllowBackingUp), the turn from fcn_VD_parkingFillStandardParkingTurnPath, and
% the spots from fcn_VD_parkingPlotParkingSpot. In panel 6 the car is
% fcn_VD_kinematicBicycleDerivatives, steered by fcn_VD_controllerDriverPath.
% Explained panel by panel in
% Documents/Documentation_VD_DemoExplanation_parking.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_parking
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 7; script_demo_VD_parking
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: distances in m, speeds in m/s, times in s and angles in degrees (deg).
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_parking
%   % * First write (W198), after Sean's review of pictures of it

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
goalPose = [12 10 90];               % m, m, deg: the spot of panels 1, 3, 4 and 6, for a car that starts at [0 0 0]
backingGoals = [4 10; 14 4; 5 6; 14 1]; % m, panel 5: too near ahead, and too near to the side, at 90 deg and then at 45 deg
forwardGoals = [12 10; 13 9];        % m, panel 5: reached without backing up, at 90 deg and at 45 deg
driveSpeed = 1;                      % m/s, panel 6
lookAheadDistance = 1.5;             % m, of the steering controller, ahead of the rear axle
maxSteering = 25;                    % deg, where a typical car's steering stops
spotAngles = [90 60 45];             % deg, panel 7
sideRoom = 0.5;                      % m, panel 7: kept free between the car and the spots while it drives along the aisle
laneWidth = 3.66;                    % m, panel 8: 12 feet
curbRadius = 6;                      % m, panel 8: of the two rounded curbs
timesFaster = 4;                     % panel 6 plays this many times faster than real time
secondsPerFrame = 0.04;              % s, all animations
secondsPerStill = 3;                 % s, how long a still panel shows while playing; to read on, pause (L044)
secondsAtEnd = 1;                    % s, how long an animation stands still at its end before the next panel

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_parkingCalcEntryArcExitPaths','file') || ~exist('fcn_VD_demoPanels','file')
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
goalText = sprintf('%s: Park with one turn, or drive through an intersection', demoLabel);

%% The work: every result the panels show, computed first
% The swept areas take a while, so they are worked out once and kept in
% Data/demoData_parking.mat (fcn_VD_demoStoredResults). They are worked out again
% when a setting changes, or after typing demoRecompute = true before running this
% script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_parking.mat');
resultSettings = struct('vehicleParameters', prius, 'goalPose', goalPose, 'backingGoals', backingGoals, 'forwardGoals', forwardGoals, 'driveSpeed', driveSpeed, ...
	'lookAheadDistance', lookAheadDistance, 'maxSteering', maxSteering, 'spotAngles', spotAngles, 'sideRoom', sideRoom, 'laneWidth', laneWidth, 'curbRadius', curbRadius);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 10 s");
standardTurn = storedResults.StandardTurn;     % panel 2: poses along the turn, and how far before the corner it starts
spotPath = storedResults.SpotPath;             % panels 1, 3, 4 and 6: the path into one spot
placedPaths = storedResults.PlacedPaths;       % panel 4: the same task at three places
reachPaths = storedResults.ReachPaths;         % panel 5: rows 90 and 45 deg; columns forward, back up first, back up after
driveRun = storedResults.DriveRun;             % panel 6: the controller's drive, and its swept area
aisleRuns = storedResults.AisleRuns;           % panel 7, one per angle of the spots
crossings = storedResults.Crossings;           % panel 8, one per way through the intersection

% The numbers the texts give
turnRadius = standardTurn.Radius;                                                         % m, of the rear axle
turnDistances = interp1(standardTurn.Headings, standardTurn.CornerDistances, [45 90 135]); % m
approachDistance = spotPath.ApproachDistance;                                             % m
exitDistance = spotPath.ExitDistance;                                                     % m
cornerDistance = approachDistance + turnDistances(2);                                     % m, ahead of the car
largestOffset = max(abs(driveRun.Offsets));                                               % m
largestSteering = max(abs(driveRun.Steering));                                            % deg
driveClosest = driveRun.ClosestDistance;                                                  % m, to a parked car
closestWanted = 0.5;                                                                      % m, panel 7: the distance the text compares
aislesNeeded = arrayfun(@(run) fcn_INTERNAL_aisleFor(run, closestWanted), aisleRuns);     % m, for that distance
crossingMargins = [crossings.Margin];                                                     % m, from the swept area to the edge of its lanes

% The steps of each animation: every row is one frame
holdFrames = round(secondsAtEnd/secondsPerFrame);
turnFrames = [linspace(0, 135, 110), 135*ones(1, holdFrames)];                            % deg, the heading shown
driveEvery = round(secondsPerFrame*timesFaster/(driveRun.Times(2) - driveRun.Times(1)));
driveFrames = [1:driveEvery:numel(driveRun.Times), numel(driveRun.Times)*ones(1, 2*holdFrames)];
partFrames = @(numMoving, numStill) [linspace(0, 1, numMoving), ones(1, numStill)]';
reachFrames = [repelem((1:3)', 85 + 15), repmat(partFrames(85, 15), 3, 1)];               % [stage, share of its path]
crossingFrames = [repelem((1:4)', 65 + 10), repmat(partFrames(65, 10), 4, 1)];
aisleFrames = [];                                                                         % [angle, share of the path, which aisle width]
for ith_angle = 1:numel(spotAngles)
	numWidths = numel(aisleRuns(ith_angle).Aisles);
	shares = [partFrames(65, 35); ones(5*numWidths + 25, 1)];
	widths = [ones(100, 1); repelem((1:numWidths)', 5); numWidths*ones(25, 1)];
	aisleFrames = [aisleFrames; ith_angle*ones(size(shares)), shares, widths]; %#ok<AGROW>
end
c = fcn_INTERNAL_colors;

%% The panels: one per step of the story
makePanel = @(heading, body, numSteps, seconds, drawFunction) struct('Lines', {{heading; body}}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
panels = [ ...
	makePanel('Panel 1 (goal): Park with one turn', ['A car is in the aisle of a parking lot, and one spot is empty. Find a path into the spot that the car can drive slowly, with one turn, ' ...
		'and check that its body passes the parked cars.'], ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawGoal(demoAxes, prius, spotPath)); ...
	makePanel('Panel 2: One standard turn', sprintf(['The front wheels are held at 20 deg, and the rear axle follows a circle of %.1f m radius. Most cars can steer to about %g deg: the 5 deg left over are for a controller, ' ...
		'which must be able to steer more than the path asks for. The lines along the car before and after the turn cross at a CORNER. The more the car turns, the farther before the corner it must start: ' ...
		'%.1f m for 45 deg, %.1f m for 90 deg and %.1f m for 135 deg.'], turnRadius, maxSteering, turnDistances), ...
		numel(turnFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawTurn(demoAxes, prius, standardTurn, turnFrames(stepIndex))); ...
	makePanel('Panel 3: The path into one spot', sprintf(['The line ahead of the car and the line through the spot cross at the corner, %.1f m ahead of the car. A turn of 90 deg starts %.1f m before the corner, ' ...
		'so the APPROACH is %.1f m. It ends %.1f m after the corner, and the spot is %.1f m after it, so the EXIT is %.1f m. All distances are for the middle of the rear axle.'], ...
		cornerDistance, turnDistances(2), approachDistance, turnDistances(2), turnDistances(2) + exitDistance, exitDistance), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawPath(demoAxes, prius, spotPath, cornerDistance)); ...
	makePanel('Panel 4: Any place, any direction, left or right', sprintf(['Left: three cars, each with its own spot. Right: the same paths, each seen from its car. Paths 1 and 2 are the same path, and path 3 is its mirror image. ' ...
		'So one turn is enough for all: each approach is %.1f m, and each exit %.1f m.'], approachDistance, exitDistance), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawPlaces(demoAxes, prius, placedPaths)); ...
	makePanel('Panel 5: Which spots one turn can reach, without and with backing up', sprintf(['First, forward only: the rear axle can end anywhere in the green area. For spots at 90 deg that is %.1f m or more ahead and to the side. ' ...
		'The red cars are out of reach. Then the car may BACK UP BEFORE the turn: it reaches the red cars that are too near ahead (blue area). Last, it may BACK UP AFTER the turn: it reaches the red cars that are too near to the side (yellow area).'], turnDistances(2)), ...
		size(reachFrames, 1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawReach(demoAxes, prius, reachPaths, standardTurn, reachFrames(stepIndex,:))); ...
	makePanel('Panel 6: A controller drives the path, and its swept area is checked', sprintf(['The steering controller looks %g m ahead and drives the car at %g m/s. It stays within %.0f cm of the path, and steers up to %.0f deg. The light purple area is all the ground that the car''s ' ...
		'body covers: its SWEPT AREA. It touches no parked car; the closest distance is %.2f m. Shown %g times faster than real time.'], ...
		lookAheadDistance, driveSpeed, ceil(100*largestOffset), largestSteering, driveClosest, timesFaster), ...
		numel(driveFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawDrive(demoAxes, prius, spotPath, driveRun, driveFrames(stepIndex))); ...
	makePanel('Panel 7: How wide must the aisle be?', sprintf(['The swept area shows how much AISLE the car needs (black line), and how close it comes to a parked car (red line). One point on the right is one such drive. Then the car drives farther from the spots: ' ...
		'the aisle must be wider, and the closest distance grows. Along the aisle it always stays %g m or more from the spots. To stay %g m from the parked cars, the car needs %.1f m of aisle for spots at %g deg, %.1f m at %g deg, and %.1f m at %g deg.'], ...
		sideRoom, closestWanted, aislesNeeded(1), spotAngles(1), aislesNeeded(2), spotAngles(2), aislesNeeded(3), spotAngles(3)), ...
		size(aisleFrames, 1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawAisle(demoAxes, prius, aisleRuns, spotAngles, aisleFrames(stepIndex,:))); ...
	makePanel('Panel 8: Not only for parking: the same paths through an intersection', sprintf(['The start is now one lane, and the goal another. With lanes of %.2f m (12 feet) and curbs of %g m radius, the same function gives all six ways through: two straight, two right turns, two left turns. ' ...
		'Each swept area stays inside its own lanes, before and after the turn. The smallest distance to the edge of a lane is %.2f m.'], laneWidth, curbRadius, min(crossingMargins)), ...
		size(crossingFrames, 1), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawCrossings(demoAxes, prius, crossings, laneWidth, curbRadius, crossingFrames(stepIndex,:))); ...
	makePanel('Panel 9 (summary): What the panels showed', '', 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, { ...
		'A path with one turn has three parts: approach, turn and exit', sprintf('For the spot of panel 3: %.1f m straight, a turn of 90 deg, and %.1f m straight.', approachDistance, exitDistance), c.Green; ...
		'One standard turn serves for every place and direction', sprintf('20 deg of steering, so that a controller has steering left to correct the path (panels 2, 4 and 6).'), c.Blue; ...
		'Backing up, before or after the turn, reaches the spots that are too near', sprintf('Without it, a spot at 90 deg must be %.1f m ahead and to the side (panel 5).', turnDistances(2)), c.Orange; ...
		'The swept area tells whether the body fits, and angled spots need less aisle', sprintf('To stay %g m from a parked car: %.1f m of aisle at %g deg, but %.1f m at %g deg (panel 7).', closestWanted, aislesNeeded(1), spotAngles(1), aislesNeeded(3), spotAngles(3)), c.Purple; ...
		'The same paths serve at low-speed intersections', sprintf('All six ways through a T-intersection stay in their lanes (panel 8).'), c.Dark}))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_parking', StartPanel=startPanel, FigureSize=[960 940]);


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
% Every path, drive and swept area of the demo, from the settings alone. A pose is
% [X Y heading] of the middle of the rear axle, in m, m and rad
car = settings.vehicleParameters;
[turnPath, turnT, turnU] = fcn_VD_parkingFillStandardParkingTurnPath(-1);
solve = @(startPose, goalPose, flagAllowBackingUp) fcn_INTERNAL_solve(turnPath, turnT, turnU, startPose, goalPose, flagAllowBackingUp);

% Panel 2: the turn itself
cornerDistances = turnT;
cornerDistances(1) = 0;                                                                   % no turn, no distance (the table has NaN)
storedResults.StandardTurn = struct('Poses', turnPath, 'Headings', 180/pi*turnPath(:,3), 'CornerDistances', cornerDistances, ...
	'Radius', norm(turnPath(2,1:2))/(2*sin(turnPath(2,3)/2)));                            % m, from the chord of the first step

% Panels 1, 3 and 6: one spot; panel 4: the same task at three places, the third a turn to the right
goalPose = [settings.goalPose(1:2), pi/180*settings.goalPose(3)];
storedResults.SpotPath = solve([0 0 0], goalPose, false);
places = [0 0 0; -6 18 pi/180*20; 27 14 pi/180*160];
for ith_place = 3:-1:1
	thisGoal = goalPose;
	if ith_place == 3
		thisGoal = [goalPose(1), -goalPose(2), -goalPose(3)];
	end
	storedResults.PlacedPaths(ith_place) = solve(places(ith_place,:), fcn_INTERNAL_place(thisGoal, places(ith_place,:)), false);
end

% Panel 5: a spot reached forward, one by backing up first, one by backing up after
reachHeadings = pi/180*[90 45];
for ith_heading = 2:-1:1
	heading = reachHeadings(ith_heading);
	goals = [settings.forwardGoals(ith_heading,:); settings.backingGoals(2*ith_heading + (-1:0),:)];
	for ith_goal = 3:-1:1
		storedResults.ReachPaths(ith_heading,ith_goal) = solve([0 0 0], [goals(ith_goal,:) heading], ith_goal > 1);
	end
end

% Panel 6: the controller drives the path of panel 3; its swept area and the parked cars
run = fcn_INTERNAL_drive(settings, storedResults.SpotPath);
sweptArea = fcn_INTERNAL_sweep(car, run.Poses([1:10:end, end],:));
[~, parked] = fcn_INTERNAL_spotRow(car, goalPose, 2);
[run.ClosestDistance, run.ClosestPoints] = fcn_INTERNAL_closest(sweptArea, parked);
storedResults.DriveRun = run;

% Panel 7: the spots' entrances are at Y = 0 and the aisle is below. The longer the
% exit, the farther from the spots the car drives along the aisle
for ith_angle = numel(settings.spotAngles):-1:1
	heading = pi/180*settings.spotAngles(ith_angle);
	spotLines = fcn_INTERNAL_spotRow(car, [0 0 heading], 0);
	rowGoal = [0, -min(spotLines(:,2)), heading];
	turnDistance = interp1(turnPath(:,3), cornerDistances, heading);                      % m, from the corner to the end of the turn
	shortestExit = max(0, (rowGoal(2) + car.DistancesWidth/2 + settings.sideRoom)/sin(heading) - turnDistance);
	[~, parked] = fcn_INTERNAL_spotRow(car, rowGoal, 2);
	mostRoom = (18/2*0.3048) - car.DistancesWidth;                                        % m, between two cars in neighboring spots, 9 feet apart
	aisleRun = struct('Goal', rowGoal, 'Paths', [], 'Outlines', {{}}, 'Aisles', [], 'Closest', [], 'ClosestPoints', {{}});
	for extraExit = 0:0.25:4
		goalToCorner = turnDistance + shortestExit + extraExit;
		startPose = [rowGoal(1:2) - goalToCorner*[cos(heading) sin(heading)] - [turnDistance + 3, 0], 0];
		thisPath = solve(startPose, rowGoal, true);                                       % (true: an exit of exactly 0 may come out a hair below)
		sweptArea = fcn_INTERNAL_sweep(car, fcn_INTERNAL_samplePath(thisPath));
		[closestDistance, closestPoints] = fcn_INTERNAL_closest(sweptArea, parked);
		aisleRun.Paths = [aisleRun.Paths, thisPath];
		aisleRun.Outlines{end+1} = fcn_INTERNAL_outline(sweptArea);
		aisleRun.Aisles(end+1) = -min(sweptArea.Vertices(:,2));                           % m, from the spots to the far edge of the swept area
		aisleRun.Closest(end+1) = closestDistance;
		aisleRun.ClosestPoints{end+1} = closestPoints;
		if closestDistance > mostRoom - 0.02
			break                                                                         % the car parked in the spot is as close: more aisle does not help
		end
	end
	storedResults.AisleRuns(ith_angle) = aisleRun;
end

% Panel 8: the six ways through a T-intersection, on the right side of the road.
% Starts and goals are in the middle of a lane, 16 m from the center
middle = settings.laneWidth/2;
far = 16;
ways = { ...                                                                              % name, start, goal, stage of the animation
	'straight', [-far, -middle, 0], [far - 3, -middle, 0], 1; ...
	'straight', [far, middle, pi], [-far + 3, middle, pi], 1; ...
	'right', [-far, -middle, 0], [-middle, -far + 3, -pi/2], 2; ...
	'right', [middle, -far, pi/2], [far - 3, -middle, 0], 2; ...
	'left', [far, middle, pi], [-middle, -far + 3, -pi/2], 3; ...
	'left', [middle, -far, pi/2], [-far + 3, middle, pi], 4};
for ith_way = size(ways, 1):-1:1
	thisPath = solve(ways{ith_way,2}, ways{ith_way,3}, false);
	sweptArea = fcn_INTERNAL_sweep(car, fcn_INTERNAL_samplePath(thisPath));
	allowedArea = fcn_INTERNAL_allowedLanes(ways{ith_way,2}, ways{ith_way,3}, settings.laneWidth, settings.curbRadius);
	if area(subtract(sweptArea, allowedArea)) > 1E-9
		margin = -1;                                                                      % it leaves its lanes
	else
		margin = fcn_INTERNAL_closest(sweptArea, allowedArea, true);
	end
	storedResults.Crossings(ith_way) = struct('Name', ways{ith_way,1}, 'Path', thisPath, 'Stage', ways{ith_way,4}, 'Margin', margin);
end
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_aisleFor
function aisle = fcn_INTERNAL_aisleFor(run, closestWanted)
% The narrowest aisle, in m, whose closest distance is the one wanted
firstEnough = find(run.Closest >= closestWanted, 1);
if firstEnough == 1
	aisle = run.Aisles(1);                                                                % even the narrowest one shown is enough
else
	between = firstEnough + [-1 0];
	aisle = interp1(run.Closest(between), run.Aisles(between), closestWanted);
end
end % Ends fcn_INTERNAL_aisleFor

%% fcn_INTERNAL_solve
function path = fcn_INTERNAL_solve(turnPath, turnT, turnU, startPose, goalPose, flagAllowBackingUp)
% The library's path with one turn; a negative approach or exit means backing up
[approachPart, turnPart, exitPart, approachDistance, turnAngle, exitDistance] = ...
	fcn_VD_parkingCalcEntryArcExitPaths(turnPath, turnT, turnU, startPose, goalPose, flagAllowBackingUp, -1);
path = struct('Start', startPose, 'Goal', goalPose, 'Approach', approachPart, 'Turn', turnPart([1:5:end-1, end],:), 'Exit', exitPart, ...
	'ApproachDistance', approachDistance, 'TurnAngle', turnAngle, 'ExitDistance', exitDistance);
end % Ends fcn_INTERNAL_solve

%% fcn_INTERNAL_samplePath
function [poses, steering] = fcn_INTERNAL_samplePath(path)
% Poses about every 0.1 m along the three parts, and the steering at each, in rad
samplePart = @(part) part(1,:) + linspace(0, 1, max(2, ceil(norm(part(end,1:2) - part(1,1:2))/0.1) + 1))'.*(part(end,:) - part(1,:));
approachPoses = samplePart(path.Approach);
exitPoses = samplePart(path.Exit);
poses = [approachPoses; path.Turn; exitPoses];
steering = [zeros(size(approachPoses,1),1); sign(path.TurnAngle)*pi/180*20*ones(size(path.Turn,1),1); zeros(size(exitPoses,1),1)];
end % Ends fcn_INTERNAL_samplePath

%% fcn_INTERNAL_drive
function run = fcn_INTERNAL_drive(settings, path)
% The kinematic car, steered by the library's controller 'lookAheadP'. Both work at
% the rear axle, the point the path is for. The gain is the one with which a car on
% a circle needs no sideways error: a point lookAhead ahead of a car on a circle of
% radius R is lookAhead^2/(2R) outside it, and the circle needs wheelbase/R of steering
wheelbase = settings.vehicleParameters.DistancesWheelbase;
parameters = struct('LookAheadDistance', settings.lookAheadDistance, 'ProportionalGain', 2*wheelbase/settings.lookAheadDistance^2, ...
	'MaxSteeringAngle', pi/180*settings.maxSteering);
deltaT = 0.01;                                                                            % s
goalDirection = [cos(path.Goal(3)) sin(path.Goal(3))];
referencePath = [path.Approach(1,1:2); path.Turn(:,1:2); path.Goal(1:2) + 5*goalDirection]; % goes on past the goal, for the point ahead
pose = path.Start';
run = struct('Times', [], 'Poses', [], 'Steering', [], 'Offsets', []);
maxSteps = round(60/deltaT);
for ith_step = 1:maxSteps
	vehicleState = struct('X', pose(1), 'Y', pose(2), 'Phi', pose(3));
	steering = fcn_VD_controllerDriverPath('lookAheadP', vehicleState, [], referencePath, parameters, deltaT, FigNum=-1);
	run.Times(ith_step,1) = (ith_step - 1)*deltaT;
	run.Poses(ith_step,:) = pose';
	run.Steering(ith_step,1) = 180/pi*steering;
	run.Offsets(ith_step,1) = fcn_VD_pathLateralOffset(pose(1:2)', referencePath, FigNum=-1);
	if (pose(1:2)' - path.Goal(1:2))*goalDirection' >= 0
		break                                                                             % it is in the spot
	end
	slopeAt = @(atPose) fcn_VD_kinematicBicycleDerivatives(atPose, steering, settings.driveSpeed, wheelbase, -1);
	slope1 = slopeAt(pose);                                                               % one Runge-Kutta step
	slope2 = slopeAt(pose + deltaT/2*slope1);
	slope3 = slopeAt(pose + deltaT/2*slope2);
	slope4 = slopeAt(pose + deltaT*slope3);
	pose = pose + deltaT/6*(slope1 + 2*slope2 + 2*slope3 + slope4);
end
end % Ends fcn_INTERNAL_drive

%% fcn_INTERNAL_bodies
function corners = fcn_INTERNAL_bodies(car, poses)
% The four corners of the car's body at each pose: 4 rows per pose
ahead = car.DistancesWheelbase + car.DistancesFrontOverhang;
side = car.DistancesWidth/2;
bodyCorners = [-car.DistancesRearOverhang -side; ahead -side; ahead side; -car.DistancesRearOverhang side];
corners = zeros(4*size(poses,1), 2);
for ith_pose = 1:size(poses,1)
	heading = poses(ith_pose,3);
	corners(4*ith_pose + (-3:0),:) = poses(ith_pose,1:2) + bodyCorners*[cos(heading) sin(heading); -sin(heading) cos(heading)];
end
end % Ends fcn_INTERNAL_bodies

%% fcn_INTERNAL_sweep
function sweptArea = fcn_INTERNAL_sweep(car, poses)
% All the ground the body covers: the outlines at two neighboring poses, with a band
% stretched around both, for every pair, joined into one shape
corners = fcn_INTERNAL_bodies(car, poses);
pieces = repmat(polyshape, 1, 0);
for ith_pose = 1:size(poses,1) - 1
	if norm(poses(ith_pose + 1,:) - poses(ith_pose,:)) < 1E-9
		continue
	end
	bothOutlines = corners(4*ith_pose + (-3:4),:);
	band = convhull(bothOutlines, 'Simplify', true);
	pieces(end+1) = polyshape(bothOutlines(band(1:end-1),:), 'Simplify', false); %#ok<AGROW>
end
sweptArea = union(pieces);
end % Ends fcn_INTERNAL_sweep

%% fcn_INTERNAL_outline
function outline = fcn_INTERNAL_outline(shape)
% The outer edge of a shape without holes, as rows of [X Y]
[edgeX, edgeY] = boundary(shape, 1);
outline = [edgeX edgeY];
end % Ends fcn_INTERNAL_outline

%% fcn_INTERNAL_closest
function [closestDistance, closestPoints] = fcn_INTERNAL_closest(sweptArea, others, flagInside)
% The smallest distance from the swept area to other shapes, and the two points where
% it occurs; 0 if they touch. With flagInside: to the edge of a shape around it
if nargin < 3
	flagInside = false;
end
closestDistance = inf;
closestPoints = nan(2);
sweptEdge = fcn_INTERNAL_outline(sweptArea);
for ith_shape = 1:numel(others)
	if ~flagInside && overlaps(sweptArea, others(ith_shape))
		closestDistance = 0;
		return
	end
	otherEdge = fcn_INTERNAL_outline(others(ith_shape));
	[distance1, points1] = fcn_INTERNAL_pointsToEdge(sweptEdge, otherEdge);
	[distance2, points2] = fcn_INTERNAL_pointsToEdge(otherEdge, sweptEdge);
	if min(distance1, distance2) < closestDistance
		closestDistance = min(distance1, distance2);
		if distance1 <= distance2
			closestPoints = points1;
		else
			closestPoints = flipud(points2);
		end
	end
end
end % Ends fcn_INTERNAL_closest

%% fcn_INTERNAL_pointsToEdge
function [smallest, bothPoints] = fcn_INTERNAL_pointsToEdge(points, edge)
% The smallest distance from points to a closed line of straight pieces
smallest = inf;
bothPoints = nan(2);
for ith_piece = 1:size(edge,1) - 1
	piece = edge(ith_piece + 1,:) - edge(ith_piece,:);
	along = min(max((points - edge(ith_piece,:))*piece'/max(piece*piece', eps), 0), 1);
	onPiece = edge(ith_piece,:) + along.*piece;
	[distance, nearest] = min(vecnorm(points - onPiece, 2, 2));
	if distance < smallest
		smallest = distance;
		bothPoints = [points(nearest,:); onPiece(nearest,:)];
	end
end
end % Ends fcn_INTERNAL_pointsToEdge

%% fcn_INTERNAL_spotRow
function [spotLines, parked, parkedPoses] = fcn_INTERNAL_spotRow(car, goalPose, numEachSide)
% The lines of a row of spots along X, with the goal's spot in the middle, and the
% cars parked in the others
spotVehicle = struct('a', car.DistancesWheelbase - car.DistancesCGFromRearAxle, 'b', car.DistancesCGFromRearAxle, 'DistancesFrontOverhang', car.DistancesFrontOverhang);
[~, oneSpot] = fcn_VD_parkingPlotParkingSpot(spotVehicle, [0 0 0], true, -1);
spotWidth = oneSpot(7,2) - oneSpot(4,2);
spotLines = zeros(0, 2);
parked = repmat(polyshape, 1, 0);
parkedPoses = zeros(0, 3);
for ith_spot = -numEachSide:numEachSide
	pose = goalPose + [ith_spot*spotWidth/abs(sin(goalPose(3) + 1E-12)), 0, 0];
	[~, spotPoints] = fcn_VD_parkingPlotParkingSpot(spotVehicle, pose, true, -1);
	spotLines = [spotLines; nan(1,2); spotPoints(4:end,:)]; %#ok<AGROW>                   % rows 1 and 2 are the car's own line
	if ith_spot ~= 0
		parked(end+1) = polyshape(fcn_INTERNAL_bodies(car, pose)); %#ok<AGROW>
		parkedPoses(end+1,:) = pose; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_spotRow

%% fcn_INTERNAL_allowedLanes
function allowedArea = fcn_INTERNAL_allowedLanes(startPose, goalPose, laneWidth, curbRadius)
% Where a car may be on its way through the intersection: its own lane before, the
% square where the roads cross, and its own lane after; for a right turn also the
% rounded corner at the curb
startLane = fcn_INTERNAL_lane(startPose, laneWidth, -40);
goalLane = fcn_INTERNAL_lane(goalPose, laneWidth, 40);
crossingSquare = polyshape(laneWidth*[-1 1 1 -1], laneWidth*[-1 -1 1 1]);
allowedArea = union([startLane, goalLane, crossingSquare]);
isRightTurn = sin(goalPose(3) - startPose(3)) < -0.5;
if isRightTurn
	allowedArea = union(allowedArea, fcn_INTERNAL_curbCorner(sign(startPose(1) + goalPose(1)), laneWidth, curbRadius));
end
end % Ends fcn_INTERNAL_allowedLanes

%% fcn_INTERNAL_lane
function lane = fcn_INTERNAL_lane(pose, laneWidth, along)
% A strip of a lane's width, from the center of the intersection along the pose's heading
% (along negative: where the car comes from)
ahead = [cos(pose(3)) sin(pose(3))];
left = [-ahead(2) ahead(1)];
middleLine = pose(1:2) - (pose(1:2)*ahead')*ahead;                                        % the lane's point nearest to the center
lane = polyshape([middleLine + laneWidth/2*left; middleLine + along*ahead + laneWidth/2*left; middleLine + along*ahead - laneWidth/2*left; middleLine - laneWidth/2*left]);
end % Ends fcn_INTERNAL_lane

%% fcn_INTERNAL_curbCorner
function corner = fcn_INTERNAL_curbCorner(side, laneWidth, curbRadius)
% The road between the square corner and the rounded curb; side: -1 left, +1 right
angles = linspace(0, pi/2, 41)';
center = -(laneWidth + curbRadius)*[1 1];
corner = polyshape([side*-1*[-laneWidth; center(1) + curbRadius*cos(angles)], [-laneWidth; center(2) + curbRadius*sin(angles)]]);
end % Ends fcn_INTERNAL_curbCorner

%% fcn_INTERNAL_place
function newPose = fcn_INTERNAL_place(pose, origin)
% A pose given as seen from origin, on the map
heading = origin(3);
newPose = [origin(1:2) + pose(1:2)*[cos(heading) sin(heading); -sin(heading) cos(heading)], pose(3) + heading];
end % Ends fcn_INTERNAL_place

%% fcn_INTERNAL_seenFrom
function seen = fcn_INTERNAL_seenFrom(poses, origin)
% Poses on the map, as seen from origin: the reverse of fcn_INTERNAL_place
heading = origin(3);
seen = [(poses(:,1:2) - origin(1:2))*[cos(heading) -sin(heading); sin(heading) cos(heading)], poses(:,3) - heading];
end % Ends fcn_INTERNAL_seenFrom

%% fcn_INTERNAL_drawGoal
function stepLines = fcn_INTERNAL_drawGoal(demoAxes, car, path)
% Panel 1: the car, the row of spots, and the empty one
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.09 0.08 0.88 0.60], [-3 20], [-3 16]);
fcn_INTERNAL_drawRow(mapAxes, car, path.Goal, 2);
fcn_INTERNAL_drawCar(mapAxes, car, path.Start, 0);
text(mapAxes, 1.4, -1.9, 'The car now', 'HorizontalAlignment', 'center', 'FontSize', 13);
text(mapAxes, path.Goal(1), path.Goal(2) + 1.4, {'Empty', 'spot'}, 'HorizontalAlignment', 'center', 'FontSize', 13);
text(mapAxes, path.Goal(1) - 4.1, path.Goal(2) + 5, 'Parked cars', 'HorizontalAlignment', 'center', 'FontSize', 13);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawTurn
function stepLines = fcn_INTERNAL_drawTurn(demoAxes, car, turn, headingNow)
% Panel 2, one frame: the car on the turn, the corner where its two lines cross, and
% the distance to that corner on the right
stepLines = {};
pose = interp1(turn.Headings, turn.Poses, headingNow);
distance = interp1(turn.Headings, turn.CornerDistances, headingNow);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	c = fcn_INTERNAL_colors;
	mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.07 0.08 0.50 0.60], [-2 20], [-3 18]);
	plot(mapAxes, turn.Poses(:,1), turn.Poses(:,2), '-', 'LineWidth', 4, 'Color', c.Blue);
	held.Lines = plot(mapAxes, 0, 0, '-', 'LineWidth', 1.5, 'Color', c.Dark);
	held.Car = fcn_INTERNAL_drawCar(mapAxes, car, pose, 20);
	held.Corner = plot(mapAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Red, 'MarkerEdgeColor', 'k');
	text(mapAxes, 0.97, 0.05, 'red dot: the corner', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 11, 'Color', c.Red);
	held.Words = text(mapAxes, 0.97, 0.95, '', 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 13, 'FontWeight', 'bold');
	plotAxes = fcn_INTERNAL_tile(demoAxes, [0.68 0.08 0.29 0.60]);
	plot(plotAxes, turn.Headings, turn.CornerDistances, '-', 'LineWidth', 4, 'Color', c.Blue);
	held.Dot = plot(plotAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', c.Red, 'MarkerEdgeColor', 'k');
	set(plotAxes, 'XLim', [0 150], 'YLim', [0 25], 'XTick', 0:45:135);
	xlabel(plotAxes, 'Change of heading [deg]', 'FontWeight', 'bold');
	ylabel(plotAxes, 'Distance from start to corner [m]', 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
fcn_INTERNAL_moveCar(held.Car, car, pose, 20);
set(held.Lines, 'XData', [0 distance pose(1)], 'YData', [0 0 pose(2)]);
set(held.Corner, 'XData', distance, 'YData', 0);
set(held.Dot, 'XData', headingNow, 'YData', distance);
set(held.Words, 'String', sprintf('turned by %.0f deg: %.1f m', headingNow, distance));
end % Ends fcn_INTERNAL_drawTurn

%% fcn_INTERNAL_drawPath
function stepLines = fcn_INTERNAL_drawPath(demoAxes, car, path, cornerDistance)
% Panel 3: the corner, the three parts of the path, and their lengths
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.09 0.08 0.88 0.60], [-3 20], [-4 15.5]);
plot(mapAxes, [-3 20], [0 0], '-', 'LineWidth', 1.5, 'Color', c.Parked);
plot(mapAxes, cornerDistance*[1 1], [-4 15.5], '-', 'LineWidth', 1.5, 'Color', c.Parked);
fcn_INTERNAL_drawRow(mapAxes, car, path.Goal, 0);
partLines = fcn_INTERNAL_drawParts(mapAxes, path, 6);
fcn_INTERNAL_drawCar(mapAxes, car, path.Start, 0);
fcn_INTERNAL_drawCar(mapAxes, car, path.Goal, 0);
plot(mapAxes, cornerDistance, 0, 'o', 'MarkerSize', 11, 'MarkerFaceColor', c.Red, 'MarkerEdgeColor', 'k');
text(mapAxes, cornerDistance + 0.4, -0.8, 'Corner', 'FontSize', 13, 'Color', c.Red);
turnDistance = cornerDistance - path.ApproachDistance;
fcn_INTERNAL_drawLength(mapAxes, [0 -2.2], [path.ApproachDistance -2.2], [0 -0.8], path.ApproachDistance, c.Green);
fcn_INTERNAL_drawLength(mapAxes, [path.ApproachDistance -2.2], [cornerDistance -2.2], [0 -0.8], turnDistance, c.Blue);
fcn_INTERNAL_drawLength(mapAxes, [cornerDistance+2.6 0], [cornerDistance+2.6 turnDistance], [1.2 0], turnDistance, c.Blue);
fcn_INTERNAL_drawLength(mapAxes, [cornerDistance+2.6 turnDistance], [cornerDistance+2.6 path.Goal(2)], [1.2 0], path.ExitDistance, c.Orange);
legend(mapAxes, partLines, {'approach', 'turn', 'exit'}, 'Location', 'northwest', 'FontSize', 12);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawPath

%% fcn_INTERNAL_drawPlaces
function stepLines = fcn_INTERNAL_drawPlaces(demoAxes, car, paths)
% Panel 4: three tasks on the map, and the same three seen from each car
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
leftAxes = fcn_INTERNAL_mapTile(demoAxes, [0.07 0.08 0.50 0.60], [-10 32], [-4 38]);
rightAxes = fcn_INTERNAL_mapTile(demoAxes, [0.66 0.08 0.31 0.60], [-3 17], [-16 16]);
xlabel(rightAxes, 'Ahead of the car''s start [m]', 'FontWeight', 'bold');
ylabel(rightAxes, 'Left of the car''s start [m]', 'FontWeight', 'bold');
for ith_path = 1:3
	path = paths(ith_path);
	[spotLines, ~] = fcn_INTERNAL_spotLinesAt(car, path.Goal);
	plot(leftAxes, spotLines(:,1), spotLines(:,2), '-', 'LineWidth', 2, 'Color', fcn_INTERNAL_colors().Spot);
	partLines = fcn_INTERNAL_drawParts(leftAxes, path, 4);
	fcn_INTERNAL_drawCar(leftAxes, car, path.Start, 0);
	fcn_INTERNAL_drawCar(leftAxes, car, path.Goal, 0);
	behind = path.Start(1:2) - 2.6*[cos(path.Start(3)) sin(path.Start(3))];
	text(leftAxes, behind(1), behind(2), sprintf('%d', ith_path), 'FontSize', 15, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
	% The same path, seen from its own start
	seenPath = path;
	for part = ["Approach" "Turn" "Exit" "Goal"]
		seenPath.(part) = fcn_INTERNAL_seenFrom(path.(part), path.Start);
	end
	fcn_INTERNAL_drawParts(rightAxes, seenPath, 5);
	fcn_INTERNAL_drawCar(rightAxes, car, seenPath.Goal, 0);
end
fcn_INTERNAL_drawCar(rightAxes, car, [0 0 0], 0);
text(rightAxes, 7.5, 12, '1 and 2', 'FontSize', 15, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(rightAxes, 8.5, -12, '3', 'FontSize', 15, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
legend(leftAxes, partLines, {'approach', 'turn', 'exit'}, 'Location', 'northeast', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawPlaces

%% fcn_INTERNAL_drawReach
function stepLines = fcn_INTERNAL_drawReach(demoAxes, car, paths, turn, frame)
% Panel 5, one frame: the areas reached so far, and a car on its way to a spot in
% each plot. Stages: forward only, back up before the turn, back up after it
stepLines = {};
stage = frame(1);
c = fcn_INTERNAL_colors;
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	headings = [90 45];
	xRange = [-7 20];
	yRange = [-3 16];
	window = polyshape(xRange([1 2 2 1]), yRange([1 1 2 2]));
	for ith_plot = 1:2
		heading = pi/180*headings(ith_plot);
		mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.07 + 0.50*(ith_plot - 1), 0.12, 0.41, 0.50], xRange, yRange);
		title(mapAxes, sprintf('Spots at %g deg', headings(ith_plot)), 'FontSize', 13);
		% The areas are wedges from the place where a turn without approach and exit ends
		turnEnd = interp1(turn.Headings, turn.Poses(:,1:2), headings(ith_plot));
		ahead = 60*[1 0];
		along = 60*[cos(heading) sin(heading)];
		wedges = {ahead, along; -ahead, along; ahead, -along};
		for ith_area = 1:3
			wedge = polyshape([turnEnd; turnEnd + wedges{ith_area,1}; turnEnd + wedges{ith_area,1} + wedges{ith_area,2}; turnEnd + wedges{ith_area,2}]);
			if ith_area == 3
				wedge = intersect(wedge, polyshape([-60 60 60 -60], [0 0 60 60]));          % a turn to the left does not end to the right of the start line here
			end
			held.Areas(ith_plot,ith_area) = plot(mapAxes, intersect(wedge, window), 'FaceColor', c.Areas(ith_area,:), 'FaceAlpha', 1, 'EdgeColor', 'none');
		end
		for ith_goal = 3:-1:1
			thisPath = paths(ith_plot,ith_goal);
			held.Parts(ith_plot,ith_goal,1:3) = fcn_INTERNAL_drawParts(mapAxes, thisPath, 5);
			if ith_goal > 1
				held.Waiting{ith_plot,ith_goal} = fcn_INTERNAL_drawCar(mapAxes, car, thisPath.Goal, 0, c.Red);
			end
			[held.Poses{ith_plot,ith_goal}, held.Steering{ith_plot,ith_goal}] = fcn_INTERNAL_samplePath(thisPath);
		end
		held.Cars{ith_plot} = fcn_INTERNAL_drawCar(mapAxes, car, [0 0 0], 0);
		held.Words(ith_plot) = text(mapAxes, 0.03, 0.06, '', 'Units', 'normalized', 'FontSize', 13, 'FontWeight', 'bold');
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
stageNames = {'forward only', 'back up before the turn', 'back up after the turn'};
for ith_plot = 1:2
	poses = held.Poses{ith_plot,stage};
	row = 1 + round(frame(2)*(size(poses,1) - 1));
	fcn_INTERNAL_moveCar(held.Cars{ith_plot}, car, poses(row,:), 180/pi*held.Steering{ith_plot,stage}(row));
	set(held.Words(ith_plot), 'String', stageNames{stage});
	for ith_goal = 1:3
		set(held.Areas(ith_plot,ith_goal), 'Visible', ith_goal <= stage);
		set(held.Parts(ith_plot,ith_goal,:), 'Visible', ith_goal == stage);
		if ith_goal > 1                                                                   % a red car waits until its spot is reached
			fcn_INTERNAL_showCar(held.Waiting{ith_plot,ith_goal}, ith_goal > stage || (ith_goal == stage && frame(2) < 1));
		end
	end
end
end % Ends fcn_INTERNAL_drawReach

%% fcn_INTERNAL_drawDrive
function stepLines = fcn_INTERNAL_drawDrive(demoAxes, car, path, run, now)
% Panel 6, one frame: the car on its path, and the area its body has swept so far
stepLines = {};
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	c = fcn_INTERNAL_colors;
	mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.09 0.08 0.88 0.60], [-3 20], [-3 16]);
	held.Every = 10;                                                                      % one outline every 0.1 s is 0.1 m apart
	held.Sweep = fcn_INTERNAL_drawSweep(mapAxes, car, run.Poses([1:held.Every:end, end],:), c.PurpleLight);
	fcn_INTERNAL_drawRow(mapAxes, car, path.Goal, 2);
	fcn_INTERNAL_drawParts(mapAxes, path, 4);
	held.Car = fcn_INTERNAL_drawCar(mapAxes, car, run.Poses(1,:), 0);
	held.Closest = fcn_INTERNAL_drawClosest(mapAxes);
	held.Words = text(mapAxes, 0.02, 0.94, '', 'Units', 'normalized', 'FontSize', 13, 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
isParked = now == numel(run.Times);
fcn_INTERNAL_growSweep(held.Sweep, ceil(now/held.Every) + isParked);
fcn_INTERNAL_moveCar(held.Car, car, run.Poses(now,:), run.Steering(now)*~isParked);
fcn_INTERNAL_moveClosest(held.Closest, run.ClosestPoints, run.ClosestDistance, isParked);
set(held.Words, 'String', sprintf('%4.1f s   steering %3.0f deg', run.Times(now), round(run.Steering(now)*~isParked) + 0));             % (+ 0: no "-0")
end % Ends fcn_INTERNAL_drawDrive

%% fcn_INTERNAL_drawAisle
function stepLines = fcn_INTERNAL_drawAisle(demoAxes, car, runs, spotAngles, frame)
% Panel 7, one frame. Left: the drive into spots at one angle, its swept area, the
% aisle it needs and its closest distance to a parked car. Right: that pair of
% numbers as a point, and the points so far as a curve
stepLines = {};
thisAngle = frame(1);
c = fcn_INTERNAL_colors;
run = runs(thisAngle);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	held.Map = fcn_INTERNAL_mapTile(demoAxes, [0.07 0.08 0.52 0.60], [-12.5 7.5], [-11.8 7.2]);
	held.Plot = fcn_INTERNAL_tile(demoAxes, [0.69 0.08 0.28 0.60]);
	set(held.Plot, 'XLim', [0 12], 'YLim', [0 1.2]);
	xlabel(held.Plot, 'Aisle width the car needs [m]', 'FontWeight', 'bold');
	ylabel(held.Plot, 'Closest distance to a parked car [m]', 'FontWeight', 'bold');
	patch(held.Plot, car.DistancesWidth*[0 1 1 0], [0 0 1.2 1.2], [0.9 0.9 0.9], 'EdgeColor', 'none');
	text(held.Plot, car.DistancesWidth/2, 0.03, 'narrower than the car', 'Rotation', 90, 'FontSize', 11, 'Color', [0.35 0.35 0.35]);
	for ith_angle = 1:numel(runs)
		held.Curves(ith_angle) = plot(held.Plot, NaN, NaN, '-', 'LineWidth', 4, 'Color', c.Angles(ith_angle,:));
		held.Names(ith_angle) = text(held.Plot, 0.97, 0.19 - 0.05*ith_angle, sprintf('spots at %g deg', spotAngles(ith_angle)), 'Units', 'normalized', ...
			'HorizontalAlignment', 'right', 'FontSize', 12, 'FontWeight', 'bold', 'Color', c.Angles(ith_angle,:));
	end
	held.Dot = plot(held.Plot, NaN, NaN, 'o', 'MarkerSize', 11, 'MarkerFaceColor', c.Angles(1,:), 'MarkerEdgeColor', 'k');
	held.Angle = 0;
end
if held.Angle ~= thisAngle                                                                % a new row of spots
	delete(allchild(held.Map));
	xlabel(held.Map, 'X [m]', 'FontWeight', 'bold');                                      % (the labels were deleted too)
	ylabel(held.Map, 'Y [m]', 'FontWeight', 'bold');
	tint = 0.25*c.Angles(thisAngle,:) + 0.75;
	held.Area = patch(held.Map, NaN, NaN, tint, 'EdgeColor', c.Angles(thisAngle,:), 'LineWidth', 1);
	[held.Poses, held.Steering] = fcn_INTERNAL_samplePath(run.Paths(1));
	held.Sweep = fcn_INTERNAL_drawSweep(held.Map, car, held.Poses, tint);
	fcn_INTERNAL_drawRow(held.Map, car, run.Goal, 2);
	held.Parts = fcn_INTERNAL_drawParts(held.Map, run.Paths(1), 3);
	held.Car = fcn_INTERNAL_drawCar(held.Map, car, held.Poses(1,:), 0);
	held.AisleLine = plot(held.Map, NaN, NaN, '-', 'LineWidth', 3, 'Color', c.Dark);
	held.AisleEdges = plot(held.Map, NaN, NaN, '-', 'LineWidth', 1.5, 'Color', c.Dark);
	held.AisleWords = text(held.Map, 0, 0, '', 'FontSize', 13, 'FontWeight', 'bold');
	held.Closest = fcn_INTERNAL_drawClosest(held.Map);
	held.Angle = thisAngle;
end
setappdata(demoAxes, 'demoPanels_held', held);

% The car on its way in the narrowest aisle, or parked while the aisle grows wider
isParked = frame(2) >= 1;
width = frame(3);
row = 1 + round(frame(2)*(size(held.Poses,1) - 1));
fcn_INTERNAL_moveCar(held.Car, car, held.Poses(row,:), 180/pi*held.Steering(row));
fcn_INTERNAL_growSweep(held.Sweep, row*~isParked);
if isParked
	outline = run.Outlines{width};
	set(held.Area, 'XData', outline(:,1), 'YData', outline(:,2), 'Visible', 'on');
	shownPath = run.Paths(width);
else
	set(held.Area, 'Visible', 'off');
	shownPath = run.Paths(1);
end
partNames = ["Approach" "Turn" "Exit"];
for ith_part = 1:3
	set(held.Parts(ith_part), 'XData', shownPath.(partNames(ith_part))(:,1), 'YData', shownPath.(partNames(ith_part))(:,2));
end
aisle = run.Aisles(width);
set(held.AisleLine, 'XData', [6.9 6.9], 'YData', [0 -aisle], 'Visible', isParked);
set(held.AisleEdges, 'XData', [-12.5 7.5 NaN -12.5 7.5], 'YData', [0 0 NaN -aisle -aisle], 'Visible', isParked);
set(held.AisleWords, 'Position', [6.7 -aisle/2], 'HorizontalAlignment', 'right', 'String', {'aisle', sprintf('%.1f m', aisle)}, 'Visible', isParked);
fcn_INTERNAL_moveClosest(held.Closest, run.ClosestPoints{width}, run.Closest(width), isParked);

% The plot: whole curves for the angles before, this one up to now
for ith_angle = 1:numel(runs)
	numPoints = numel(runs(ith_angle).Aisles)*(ith_angle < thisAngle) + width*isParked*(ith_angle == thisAngle);
	set(held.Curves(ith_angle), 'XData', runs(ith_angle).Aisles(1:numPoints), 'YData', runs(ith_angle).Closest(1:numPoints));
	set(held.Names(ith_angle), 'Visible', ith_angle <= thisAngle);
end
set(held.Dot, 'XData', aisle, 'YData', run.Closest(width), 'MarkerFaceColor', c.Angles(thisAngle,:), 'Visible', isParked);
end % Ends fcn_INTERNAL_drawAisle

%% fcn_INTERNAL_drawCrossings
function stepLines = fcn_INTERNAL_drawCrossings(demoAxes, car, crossings, laneWidth, curbRadius, frame)
% Panel 8, one frame: the intersection, the ways shown so far with their swept areas,
% and a car on each way of this stage
stepLines = {};
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	c = fcn_INTERNAL_colors;
	mapAxes = fcn_INTERNAL_mapTile(demoAxes, [0.09 0.08 0.88 0.60], [-18 18], [-18 6]);
	set(mapAxes, 'Color', [0.90 0.95 0.88], 'XGrid', 'off', 'YGrid', 'off');
	road = union([polyshape(40*[-1 1 1 -1], laneWidth*[-1 -1 1 1]), polyshape(laneWidth*[-1 1 1 -1], [-40 -40 0 0]), ...
		fcn_INTERNAL_curbCorner(-1, laneWidth, curbRadius), fcn_INTERNAL_curbCorner(1, laneWidth, curbRadius)]);
	plot(mapAxes, road, 'FaceColor', c.Road, 'FaceAlpha', 1, 'EdgeColor', c.Spot, 'LineWidth', 2);
	for ith_way = 1:numel(crossings)
		[held.Poses{ith_way}, held.Steering{ith_way}] = fcn_INTERNAL_samplePath(crossings(ith_way).Path);
		held.Sweeps(ith_way) = fcn_INTERNAL_drawSweep(mapAxes, car, held.Poses{ith_way}, c.SweepLight);
	end
	% The middle line of each road, up to where the curbs begin
	roadEnd = laneWidth + curbRadius;
	plot(mapAxes, [-40 -roadEnd NaN roadEnd 40 NaN 0 0], [0 0 NaN 0 0 NaN -40 -roadEnd], '-', 'LineWidth', 3, 'Color', c.Yellow);
	for ith_way = 1:numel(crossings)
		held.Parts(ith_way,1:3) = fcn_INTERNAL_drawParts(mapAxes, crossings(ith_way).Path, 4);
		held.Cars{ith_way} = fcn_INTERNAL_drawCar(mapAxes, car, crossings(ith_way).Path.Start, 0);
	end
	held.Words = text(mapAxes, 0.02, 0.06, '', 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold');
	legend(mapAxes, held.Parts(1,:), {'approach', 'turn', 'exit'}, 'Location', 'southeast', 'FontSize', 12, 'AutoUpdate', 'off');
	setappdata(demoAxes, 'demoPanels_held', held);
end
stageNames = {'straight on', 'right turns', 'left turn into the side road', 'left turn out of the side road'};
set(held.Words, 'String', stageNames{frame(1)});
for ith_way = 1:numel(crossings)
	stage = crossings(ith_way).Stage;
	numPoses = size(held.Poses{ith_way}, 1);
	row = 1 + round(frame(2)*(numPoses - 1));
	if stage < frame(1)
		row = numPoses;
	elseif stage > frame(1)
		row = 0;
	end
	fcn_INTERNAL_growSweep(held.Sweeps(ith_way), row);
	set(held.Parts(ith_way,:), 'Visible', stage <= frame(1));
	fcn_INTERNAL_showCar(held.Cars{ith_way}, stage == frame(1));
	if stage == frame(1)
		fcn_INTERNAL_moveCar(held.Cars{ith_way}, car, held.Poses{ith_way}(row,:), 180/pi*held.Steering{ith_way}(row));
	end
end
end % Ends fcn_INTERNAL_drawCrossings

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, points)
% Panel 9: the main points, each with the numbers that show it. Only what the
% panels before it show belongs here (L042)
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
numPoints = size(points, 1);
textAxes = fcn_INTERNAL_tile(demoAxes, [0.04 0.06 0.92 0.68]);
set(textAxes, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 numPoints]);
for ith_point = 1:numPoints
	rowMiddle = numPoints + 0.5 - ith_point;
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 1, 0.86], 'Curvature', 0.1, 'FaceColor', [0.96 0.96 0.96], 'EdgeColor', 'none');
	rectangle(textAxes, 'Position', [0, rowMiddle - 0.43, 0.075, 0.86], 'Curvature', 0.1, 'FaceColor', points{ith_point,3}, 'EdgeColor', 'none');
	text(textAxes, 0.037, rowMiddle, sprintf('%d', ith_point), 'FontSize', 20, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center');
	text(textAxes, 0.10, rowMiddle + 0.17, points{ith_point,1}, 'FontSize', 13, 'FontWeight', 'bold');
	text(textAxes, 0.10, rowMiddle - 0.17, points{ith_point,2}, 'FontSize', 11, 'Color', [0.25 0.25 0.25]);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_drawCar
function carHandles = fcn_INTERNAL_drawCar(mapAxes, car, rearPose, steering, carColor)
% The car from above, to scale. rearPose: middle of the rear axle; steering in deg
if nargin < 5
	carColor = fcn_INTERNAL_colors().Dark;
end
carHandles = fcn_VD_plotVehicleStickFigure(car, fcn_INTERNAL_carStates(car, rearPose, steering), ...
	PlotDetails=struct('BodyType', "doubleTrack", 'AxesHandle', mapAxes, 'Color', carColor));
end % Ends fcn_INTERNAL_drawCar

%% fcn_INTERNAL_moveCar
function fcn_INTERNAL_moveCar(carHandles, car, rearPose, steering)
fcn_VD_plotVehicleStickFigure(car, fcn_INTERNAL_carStates(car, rearPose, steering), PlotDetails=struct('BodyType', "doubleTrack", 'Handles', carHandles));
end % Ends fcn_INTERNAL_moveCar

%% fcn_INTERNAL_showCar
function fcn_INTERNAL_showCar(carHandles, isShown)
for part = ["Body" "Frame" "Wheels"]
	set(carHandles.(part), 'Visible', isShown);
end
end % Ends fcn_INTERNAL_showCar

%% fcn_INTERNAL_carStates
function states = fcn_INTERNAL_carStates(car, rearPose, steering)
% The drawing is placed by the center of gravity, the paths are of the rear axle
toCenter = car.DistancesCGFromRearAxle;
states = struct('X', rearPose(1) + toCenter*cos(rearPose(3)), 'Y', rearPose(2) + toCenter*sin(rearPose(3)), 'Phi', rearPose(3), 'SteeringAngles', pi/180*[steering 0]);
end % Ends fcn_INTERNAL_carStates

%% fcn_INTERNAL_drawRow
function fcn_INTERNAL_drawRow(mapAxes, car, goalPose, numEachSide)
% A row of spots, with parked cars in all but the goal's
c = fcn_INTERNAL_colors;
[spotLines, ~, parkedPoses] = fcn_INTERNAL_spotRow(car, goalPose, numEachSide);
plot(mapAxes, spotLines(:,1), spotLines(:,2), '-', 'LineWidth', 2, 'Color', c.Spot);
for ith_car = 1:size(parkedPoses, 1)
	fcn_INTERNAL_drawCar(mapAxes, car, parkedPoses(ith_car,:), 0, c.Parked);
end
end % Ends fcn_INTERNAL_drawRow

%% fcn_INTERNAL_spotLinesAt
function [spotLines, spotVehicle] = fcn_INTERNAL_spotLinesAt(car, pose)
% One spot at any heading
spotVehicle = struct('a', car.DistancesWheelbase - car.DistancesCGFromRearAxle, 'b', car.DistancesCGFromRearAxle, 'DistancesFrontOverhang', car.DistancesFrontOverhang);
[~, spotPoints] = fcn_VD_parkingPlotParkingSpot(spotVehicle, pose, true, -1);
spotLines = spotPoints(4:end,:);
end % Ends fcn_INTERNAL_spotLinesAt

%% fcn_INTERNAL_drawParts
function partLines = fcn_INTERNAL_drawParts(mapAxes, path, lineWidth)
% The three parts of a path, each in its color
c = fcn_INTERNAL_colors;
partNames = ["Approach" "Turn" "Exit"];
partColors = [c.Green; c.Blue; c.Orange];
for ith_part = 3:-1:1
	partLines(ith_part) = plot(mapAxes, path.(partNames(ith_part))(:,1), path.(partNames(ith_part))(:,2), '-', 'LineWidth', lineWidth, 'Color', partColors(ith_part,:));
end
end % Ends fcn_INTERNAL_drawParts

%% fcn_INTERNAL_drawLength
function fcn_INTERNAL_drawLength(mapAxes, from, to, wordsShift, distance, lineColor)
% A line with end marks and its length in words
plot(mapAxes, [from(1) to(1)], [from(2) to(2)], '-', 'LineWidth', 3, 'Color', lineColor);
across = 0.25*[-(to(2) - from(2)), to(1) - from(1)]/norm(to - from);
for endPoint = [from; to]'
	plot(mapAxes, endPoint(1) + across(1)*[-1 1], endPoint(2) + across(2)*[-1 1], '-', 'LineWidth', 3, 'Color', lineColor);
end
middle = (from + to)/2 + wordsShift;
text(mapAxes, middle(1), middle(2), sprintf('%.1f m', distance), 'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold', 'Color', lineColor);
end % Ends fcn_INTERNAL_drawLength

%% fcn_INTERNAL_drawSweep
function sweepPatch = fcn_INTERNAL_drawSweep(mapAxes, car, poses, sweepColor)
% The body's outline at every pose, as one patch that can show the first few only
corners = fcn_INTERNAL_bodies(car, poses);
allFaces = reshape(1:size(corners,1), 4, [])';
sweepPatch = patch(mapAxes, 'Vertices', corners, 'Faces', allFaces(1,:), 'FaceColor', sweepColor, 'EdgeColor', sweepColor, 'LineWidth', 1.5, 'UserData', allFaces);
end % Ends fcn_INTERNAL_drawSweep

%% fcn_INTERNAL_growSweep
function fcn_INTERNAL_growSweep(sweepPatch, numShown)
% Shows the first outlines only; 0 hides them all
allFaces = sweepPatch.UserData;
set(sweepPatch, 'Faces', allFaces(1:min(max(numShown, 1), end),:), 'Visible', numShown > 0);
end % Ends fcn_INTERNAL_growSweep

%% fcn_INTERNAL_drawClosest
function closestHandles = fcn_INTERNAL_drawClosest(mapAxes)
% A red line where the swept area is closest to a parked car, and its length
c = fcn_INTERNAL_colors;
closestHandles = struct('Line', plot(mapAxes, NaN, NaN, '-', 'LineWidth', 5, 'Color', c.Red), ...
	'Pointer', plot(mapAxes, NaN, NaN, '-', 'LineWidth', 1.5, 'Color', c.Red), ...
	'Words', text(mapAxes, 0, 0, '', 'FontSize', 13, 'FontWeight', 'bold', 'Color', c.Red, 'BackgroundColor', 'w', 'Margin', 2));
end % Ends fcn_INTERNAL_drawClosest

%% fcn_INTERNAL_moveClosest
function fcn_INTERNAL_moveClosest(closestHandles, points, distance, isShown)
middle = mean(points, 1);
wordsAt = middle + [1.3 -1.7];                                                            % m, below and to the right, in the aisle
set(closestHandles.Line, 'XData', points(:,1), 'YData', points(:,2), 'Visible', isShown);
set(closestHandles.Pointer, 'XData', [middle(1) wordsAt(1)], 'YData', [middle(2) wordsAt(2)], 'Visible', isShown);
set(closestHandles.Words, 'Position', wordsAt, 'String', {'closest', sprintf('%.2f m', distance)}, 'Visible', isShown);
end % Ends fcn_INTERNAL_moveClosest

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels
c = struct('Green', [0.00 0.60 0.20], 'Blue', [0.00 0.35 0.85], 'Orange', [0.90 0.45 0.00], ...   % approach, turn, exit
	'Red', [0.80 0.10 0.10], 'Dark', [0.1 0.1 0.1], 'Parked', [0.62 0.62 0.62], 'Spot', [0.35 0.35 0.35], ... % corner, closest distance and cars out of reach; the car
	'Purple', [0.50 0.10 0.65], 'PurpleLight', [0.875 0.775 0.9125], 'SweepLight', [0.80 0.88 0.97], ...      % swept areas
	'Angles', [0.50 0.10 0.65; 0.85 0.35 0.65; 0.00 0.55 0.55], ...                                   % spots at 90, 60 and 45 deg
	'Areas', [0.80 0.95 0.80; 0.80 0.88 1.00; 1.00 0.94 0.70], ...                                    % forward, back up before, back up after
	'Road', [0.80 0.80 0.80], 'Yellow', [0.95 0.75 0.10]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_mapTile
function mapAxes = fcn_INTERNAL_mapTile(demoAxes, place, xRange, yRange)
% A tile that is a map: 1 m is as long along X as along Y
mapAxes = fcn_INTERNAL_tile(demoAxes, place);
set(mapAxes, 'DataAspectRatio', [1 1 1], 'XLim', xRange, 'YLim', yRange);
xlabel(mapAxes, 'X [m]', 'FontWeight', 'bold');
ylabel(mapAxes, 'Y [m]', 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_mapTile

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
