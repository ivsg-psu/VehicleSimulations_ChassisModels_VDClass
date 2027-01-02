%% script_demo_VD_washboard
% Demo: driving on a washboard, a gravel road with waves straight across it. Panel
% 1: the problem: what is a good strategy? Panel 2: faster, the body bounces less.
% Panel 3: the bouncing goes into the tires, which leave the road. Panel 4: two cars
% in the same curve, one on a smooth road and one on the washboard. Panel 5: how fast
% the curve can be taken, and how hard the car can turn at other speeds. Panel 6: why
% the steering stops working, and whether the car oversteers. Panel 7: a good
% strategy. Panels 1, 2, 4 and 5 are animated, once each.
%
% Every drive comes from fcn_VD_dt14dofRK4, the four-wheel car on its suspension. In
% the curves it has the options TireRelaxationLength (a tire must roll to build up its
% side force) and SteeringController (a driver who steers along the road). The road is
% the library's own washboard, from fcn_VD_fillStandardRoadSurface. Explained panel by
% panel in Documents/Documentation_VD_DemoExplanation_washboard.md.
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_washboard
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 4; script_demo_VD_washboard
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: speeds in m/s, times in s, distances in m or cm, loads in kN, sideways
% accelerations in m/s^2 and angles in degrees (deg).
%
% This script was written on 2027_01_01 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_washboard
%   % * First write (W194, D356, Q476 to Q480), after two rounds of pictures of it

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
waveLength = 0.8;                    % m, from crest to crest
waveHeight = 0.02;                   % m, up and down from the middle
roadFriction = 0.5;                  % gravel
straightSpeeds = [1 2 3 5 6 7 8 10 15 20 30 35];             % m/s, panels 2 and 3; it must have the next two
slowSpeed = 5;                       % m/s, panel 1, and panel 2 at the left
fastSpeed = 30;                      % m/s, panel 2 at the right
curveRadius = 100;                   % m, panels 4 and 5
roadWidth = 5;                       % m
leavesAt = 1.5;                      % m off the road's middle: the car's side is then about at the edge
pairSpeed = 16;                      % m/s, panel 4; both lists of speeds below must have it
smoothSpeeds = [5 10 16 18 20 21];   % m/s, panel 5, left
washboardSpeeds = [5 10 14 15 16];   % m/s, panel 5, left
limitSpeeds = [10 20 35];            % m/s, panel 5, right
slipSpeed = 20;                      % m/s, panel 6; one of limitSpeeds
tightening = 0.25;                   % m/s^2 per s: how fast the curve of panels 5 (right) and 6 gets sharper, slow enough for the car to follow
relaxationLength = "rollingRadius";  % of the tires, or a number of m: how far they roll to build up side force
timesSlowerRide = 4;                 % panel 1 plays this many times slower than real time
timesSlowerWaves = 10;               % panel 2 plays this many times slower
secondsPanelCurve = 7;               % s, panel 4, in real time
secondsPanelLimits = 4;              % s, panel 5
secondsPerFrame = 0.04;              % s, all animations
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
goalText = sprintf('%s: A washboard road: a smoother ride, and less steering', demoLabel);

%% The work: every result the panels show, computed first
% The runs take a while, so they are done once and kept in
% Data/demoData_washboard.mat (fcn_VD_demoStoredResults). They are done
% again when a setting changes, or after typing demoRecompute = true before
% running this script; the menu's test does that
vehicleFile = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
prius = vehicleFile.vehicleParameters;
runsFile = fullfile('Data', 'demoData_washboard.mat');
resultSettings = struct('vehicleParameters', prius, 'waveLength', waveLength, 'waveHeight', waveHeight, 'roadFriction', roadFriction, ...
	'straightSpeeds', straightSpeeds, 'slowSpeed', slowSpeed, 'fastSpeed', fastSpeed, 'curveRadius', curveRadius, 'pairSpeed', pairSpeed, ...
	'smoothSpeeds', smoothSpeeds, 'washboardSpeeds', washboardSpeeds, 'limitSpeeds', limitSpeeds, 'tightening', tightening, 'relaxationLength', relaxationLength);
flagRecompute = exist('demoRecompute','var') && isequal(demoRecompute, true);
clear demoRecompute
storedResults = fcn_VD_demoStoredResults(runsFile, resultSettings, @fcn_INTERNAL_computeResults, ...
	Recompute=flagRecompute, ComputeTime="about 2.5 min");
ride = storedResults.Ride;                     % panels 2 and 3: one value per speed
rideRuns = storedResults.RideRuns;             % panels 1 and 2: the slow and the fast drive
curveRuns = storedResults.CurveRuns;           % panels 4 and 5: {smooth, washboard}, one drive per speed
sharperRuns = storedResults.SharperRuns;       % panels 5 and 6: one row per speed, [smooth washboard]

% How fast each road lets the car take the curve: the last speed before it leaves
roadSpeeds = {smoothSpeeds, washboardSpeeds};
numHeld = cellfun(@(runs) find([[runs.FarthestOff] Inf] > leavesAt, 1) - 1, curveRuns);
topSpeeds = [smoothSpeeds(numHeld(1)), washboardSpeeds(numHeld(2))];                      % m/s, [smooth washboard]
pairRuns = [curveRuns{1}(smoothSpeeds == pairSpeed), curveRuns{2}(washboardSpeeds == pairSpeed)];
leaveRow = find(abs(pairRuns(2).Off) > leavesAt, 1);
leaveTime = pairRuns(2).Times(leaveRow);                                                  % s after the curve begins
steadySteering = pairRuns(1).MeanSteering;                                              % deg, on the smooth road

% How hard the car can turn
hardestTurns = reshape([sharperRuns.HardestTurn], size(sharperRuns));                     % m/s^2, [smooth washboard]
turnShares = 100*hardestTurns(:,2)./hardestTurns(:,1);                                    % percent
slipRuns = sharperRuns(limitSpeeds == slipSpeed,:);
slipAt = @(run, level) run.FrontSlip(find(run.Sideways >= level, 1));                     % deg, front tires, at a sideways acceleration
slipRatios = [slipAt(slipRuns(2), 1)/slipAt(slipRuns(1), 1), slipAt(slipRuns(2), 2)/slipAt(slipRuns(1), 2)];       % washboard over smooth, at 1 and 2 m/s^2
smallestUndersteer = arrayfun(@(run) min(run.FrontSlip - run.RearSlip), slipRuns);        % deg: above 0, the front always slips more

% The numbers the texts give
rideAt = @(speed) find(straightSpeeds == speed);
airborneRow = rideAt(10);                                                                 % near 10 m/s the loads are largest
[largestLoad, largestRow] = max(ride.LargestLoads(:,1));                                  % kN, a front tire
wavesPerSecond = fastSpeed/waveLength;
smoothRideFrom = straightSpeeds(find(ride.BodyHalf < 0.1, 1));                            % m/s: from here on the body moves less than 0.1 cm

% Which samples the animations show. Each plays once, then stands still for a moment
frameRows = @(times, secondsInRun) round(interp1(times, 1:numel(times), times(1):secondsInRun:times(end), 'nearest'));
holdAtEnd = @(frames) [frames, repmat(frames(end), 1, round(secondsAtEnd/secondsPerFrame))];
rideFrames = holdAtEnd(frameRows(rideRuns(1).Times, secondsPerFrame/timesSlowerRide));
waveTimes = holdAtEnd(0:secondsPerFrame/timesSlowerWaves:3*waveLength/slowSpeed);          % s, panel 2
pairTimes = holdAtEnd(0:secondsPerFrame:secondsPanelCurve);                                % s after the curve begins
limitShares = holdAtEnd(linspace(0, 1, round(secondsPanelLimits/secondsPerFrame)));        % panel 5: how much of each curve is drawn
c = fcn_INTERNAL_colors;

%% The panels: one per step of the story
makePanel = @(heading, body, numSteps, seconds, drawFunction) struct('Lines', {{heading; body}}, 'Nsteps', numSteps, 'Seconds', seconds, ...
	'DrawFcn', drawFunction, 'InPlace', true);
panels = [ ...
	makePanel('Panel 1 (goal): What''s a good strategy to drive on gravel roads with washboards?', sprintf(['Let''s define the problem here. A WASHBOARD is a road with waves straight across it. Here they are %g m long, ' ...
		'%g cm up and %g cm down, on gravel (friction %g). The car drives at %g m/s, shown %g times slower than real time.'], waveLength, 100*waveHeight, 100*waveHeight, roadFriction, slowSpeed, timesSlowerRide), ...
		numel(rideFrames), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawRide(demoAxes, prius, rideRuns(1), [waveLength waveHeight], rideFrames, stepIndex)); ...
	makePanel('Panel 2: Does driving faster on washboards result in less bounce on the driver''s body?', sprintf(['Yes. At %g m/s the body moves %.1f cm up and down, and at %g m/s %.1f cm. At %g m/s it stands almost still: %.0f waves pass each second, ' ...
		'and even the wheel moves only %.1f cm. The dots move %g times slower than real time.'], straightSpeeds(1), ride.BodyHalf(1), slowSpeed, ride.BodyHalf(rideAt(slowSpeed)), fastSpeed, wavesPerSecond, ride.WheelHalf(rideAt(fastSpeed),1), timesSlowerWaves), ...
		numel(waveTimes), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawWaves(demoAxes, rideRuns, straightSpeeds, ride, [waveLength waveHeight], waveTimes, stepIndex)); ...
	makePanel('Panel 3: If the body bounces less, where does the bouncing go?', sprintf(['Into the tires. At %g m/s a front tire is pressed with up to %.1f kN, %.1f times its load at rest (left). Between the waves it leaves the road: ' ...
		'at %g m/s the front tires are in the air for %.0f%% of the time, and the rear tires for %.0f%% (right). Faster, neither keeps growing.'], straightSpeeds(largestRow), largestLoad, largestLoad/ride.RestLoads(1), ...
		straightSpeeds(airborneRow), ride.Airborne(airborneRow,:)), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawTires(demoAxes, straightSpeeds, ride)); ...
	makePanel('Panel 4: Does bouncing due to washboard affect the steering required?', sprintf(['Two cars in the same curve of %g m radius, both at %g m/s, in real time. On the smooth road %.1f deg of steering hold the car in the curve. ' ...
		'On the washboard it drifts outward and leaves the road after %.1f s. The driver steers more and more, and the car still does not follow.'], curveRadius, pairSpeed, steadySteering, leaveTime), ...
		numel(pairTimes), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawCurve(demoAxes, prius, pairRuns, [roadWidth leavesAt waveLength], pairTimes, stepIndex)); ...
	makePanel('Panel 5: How fast can the car take the curve, and does going even faster help?', sprintf(['On the washboard it holds the %g m curve up to %g m/s, and on the smooth road up to %g m/s (left). Going faster does not help: ' ...
		'at every speed tried from %g to %g m/s, the car can turn only %.0f to %.0f%% as hard as on the smooth road (right). Each dot is a drive.'], curveRadius, topSpeeds([2 1]), limitSpeeds([1 end]), min(turnShares), max(turnShares)), ...
		numel(limitShares), secondsPerFrame, @(demoAxes, stepIndex) fcn_INTERNAL_drawLimits(demoAxes, roadSpeeds, curveRuns, numHeld, limitSpeeds, hardestTurns, curveRadius, limitShares, stepIndex)); ...
	makePanel('Panel 6: Why does the steering stop working, and does the car oversteer?', sprintf(['At %g m/s, a tire that loses its load on every wave needs %.1f to %.1f times the SLIP ANGLE, the angle between where it points and where it goes (left). ' ...
		'The car does not oversteer at %g m/s: on both roads the front slips more than the rear, which is UNDERSTEER (right). On the washboard the front lets go at %.1f m/s^2 instead of %.1f.'], ...
		slipSpeed, slipRatios, slipSpeed, hardestTurns(limitSpeeds == slipSpeed,[2 1])), ...
		1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSlips(demoAxes, slipRuns)); ...
	makePanel('Panel 7 (summary): So what is a good strategy on a washboard road?', '', 1, secondsPerStill, @(demoAxes, stepIndex) fcn_INTERNAL_drawSummary(demoAxes, { ...
		'Going faster does smooth the ride', sprintf('The body moves by %.1f cm at %g m/s, and by less than 0.1 cm from %g m/s on (panel 2).', ride.BodyHalf(1), straightSpeeds(1), smoothRideFrom), c.Body; ...
		'But the tires pay for it', sprintf('At %g m/s the front tires are in the air for %.0f%% of the time, and the rear tires for %.0f%% (panel 3).', straightSpeeds(airborneRow), ride.Airborne(airborneRow,:)), c.Front; ...
		'The car loses a large part of its steering', sprintf('It holds the %g m curve up to %g m/s. On a smooth road that is %g m/s (panels 4 and 5).', curveRadius, topSpeeds([2 1])), c.Washboard; ...
		'Going faster still does not bring it back', sprintf('From %g to %g m/s it can turn only %.0f to %.0f%% as hard as on a smooth road (panel 5).', limitSpeeds([1 end]), min(turnShares), max(turnShares)), c.Middle; ...
		'A good strategy: slow down before each curve', sprintf('In this curve, to %g m/s or less, which is %.0f%% of what a smooth road allows (panel 5).', topSpeeds(2), 100*topSpeeds(2)/topSpeeds(1)), c.Smooth}))];

%% Play the panels
% A reader (or an explanation file) may set demoStartPanel to open the demo at
% that panel
startPanel = 1;
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
end
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_washboard', StartPanel=startPanel, FigureSize=[1000 900]);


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

% Panels 1 to 3: straight ahead, one drive per speed
numSpeeds = numel(settings.straightSpeeds);
ride = struct('BodyHalf', zeros(numSpeeds,1), 'WheelHalf', zeros(numSpeeds,2), 'LargestLoads', zeros(numSpeeds,2), 'Airborne', zeros(numSpeeds,2), ...
	'RestLoads', car.Corners.TireRestForces([1 2])'/1000);                            % cm, cm, kN, percent, kN; columns: [front rear]
for ith_speed = numSpeeds:-1:1
	speed = settings.straightSpeeds(ith_speed);
	run = fcn_INTERNAL_driveStraight(settings, car, speed);
	ride.BodyHalf(ith_speed) = 100*(max(run.Body) - min(run.Body))/2;
	ride.WheelHalf(ith_speed,:) = 100*(max(run.Wheels(:,[1 2])) - min(run.Wheels(:,[1 2])))/2;
	ride.LargestLoads(ith_speed,:) = max(run.Loads)/1000;
	ride.Airborne(ith_speed,:) = 100*mean(run.Loads <= 0);
	isKept = [settings.slowSpeed settings.fastSpeed] == speed;
	if any(isKept)
		rideRuns(isKept) = rmfield(run, 'Loads'); %#ok<AGROW>
	end
end
storedResults.Ride = ride;
storedResults.RideRuns = rideRuns;

% Panels 4 and 5: the curve, at each speed
heights = [0 settings.waveHeight];                                                        % m: the smooth road, the washboard
speedLists = {settings.smoothSpeeds, settings.washboardSpeeds};
for ith_road = 2:-1:1
	for ith_speed = numel(speedLists{ith_road}):-1:1
		runs(ith_speed) = fcn_INTERNAL_driveCurve(settings, car, heights(ith_road), speedLists{ith_road}(ith_speed), 0);
	end
	storedResults.CurveRuns{ith_road} = runs;
	clear runs
end

% Panels 5 and 6: a curve that gets sharper until the front tires slide
for ith_speed = numel(settings.limitSpeeds):-1:1
	for ith_road = 2:-1:1
		sharperRuns(ith_speed,ith_road) = fcn_INTERNAL_driveCurve(settings, car, heights(ith_road), settings.limitSpeeds(ith_speed), settings.tightening); %#ok<AGROW>
	end
end
storedResults.SharperRuns = sharperRuns;
end % Ends fcn_INTERNAL_computeResults

%% fcn_INTERNAL_driveStraight
function run = fcn_INTERNAL_driveStraight(settings, car, speed)
% One drive straight ahead over the waves. The first 3 s, in which the start dies
% out, are left out. No side forces here, so the tires need no relaxation length
settleTime = 3;                                                                       % s
keptTime = max(1.2, 1.2*settings.waveLength/speed);                                       % s: always more than one wave
deltaT = 0.001;                                                                           % s: the loads change quickly
firstWave = settings.waveLength;                                                          % m, where the waves begin
endPlace = firstWave + speed*(settleTime + keptTime) + 8;
road = fcn_INTERNAL_washboard(settings, car, endPlace);
[states, times, ~, results] = fcn_VD_dt14dofRK4([firstWave + car.Vehicle.b, 0, 0, speed, 0, 0], deltaT, [0 settleTime + keptTime], [0 0 0; 100 0 0], car, ...
	RoadSurface=road, TireShape="point", SpeedToHold=speed, FrictionCoefficient=settings.roadFriction, FigNum=-1);
isKept = times >= settleTime - deltaT/2;
frontPlaces = states(isKept,1) + car.Vehicle.a - firstWave;                               % m along the waves, of the front wheels
run = struct('Times', times(isKept) - settleTime, 'FrontPlace', frontPlaces, 'Body', states(isKept,11), 'Pitch', states(isKept,15), ...
	'Wheels', states(isKept,17:2:23), 'Loads', results.TireForces(isKept,[1 2]));
end % Ends fcn_INTERNAL_driveStraight

%% fcn_INTERNAL_driveCurve
function run = fcn_INTERNAL_driveCurve(settings, car, waveHeight, speed, tightening)
% One drive into a curve to the left, with a driver who follows the road's middle.
% tightening 0: the curve has the settings' radius. Above 0: it gets sharper, so that
% the sideways acceleration it asks for grows by that much each second, and twice as
% fast at first, where the tires are far from sliding
timeBefore = 1.5;                                                                         % s, straight ahead on the same road
isSharper = tightening > 0;
if isSharper
	easyTime = 1.5/(2*tightening);                                                        % s, up to 1.5 m/s^2
	timeInCurve = easyTime + (3.6 - 1.7*(waveHeight > 0))/tightening;                     % then on, until the front tires slide
elseif speed < 11
	timeInCurve = 6.5;                                                                    % s: far from its limit the car settles soon
else
	timeInCurve = 12 - 3*(speed == settings.pairSpeed);                                   % near its limit it swings longer; panel 4 shows less
end
distances = (0:0.5:speed*(timeBefore + timeInCurve + 2.5) + 20)';                         % m along the road's middle
inCurve = max(distances - speed*timeBefore, 0);
if isSharper
	curveTimes = inCurve/speed;                                                           % s
	curvatures = tightening*(curveTimes + min(curveTimes, easyTime))/speed^2;             % 1/m
else
	curvatures = min(inCurve/(1.5*speed), 1)/settings.curveRadius;                        % it begins over 1.5 s
end
headings = cumtrapz(distances, curvatures);
centerline = [cumtrapz(distances, cos(headings)), cumtrapz(distances, sin(headings))];
road = [];
if waveHeight > 0
	road = fcn_INTERNAL_washboard(settings, car, distances(end));
	road.ReferencePath = centerline;                                                      % the waves now run straight across the curved road
end

% The driver looks 0.8 s ahead. The gain is the steering that brings this car back to
% the road over that distance on a smooth road; it is the same on both roads
vehicle = car.Vehicle;
understeer = vehicle.m/vehicle.L*(vehicle.b/(vehicle.Ca(1) + vehicle.Ca(4)) - vehicle.a/(vehicle.Ca(2) + vehicle.Ca(3)));       % rad per m/s^2
lookAhead = max(0.8*speed, 5);                                                            % m
gain = 2*(vehicle.L + understeer*speed^2)/lookAhead^2;                                    % rad per m
driver = struct('Type', 'lookAheadPID', 'ReferencePath', centerline, 'Parameters', struct('LookAheadDistance', lookAhead, 'ProportionalGain', gain, ...
	'IntegralGain', 0.5*gain, 'DerivativeGain', 0.25*gain, 'MaxSteeringAngle', 30*pi/180));
deltaT = 0.005;                                                                           % s: the driver steers this often
[states, times, inputsUsed, results] = fcn_VD_dt14dofRK4([0 0 0 speed 0 0], deltaT, [0 timeBefore + timeInCurve], [0 0 0; 1000 0 0], car, RoadSurface=road, TireShape="point", SpeedToHold=speed, ...
	FrictionCoefficient=settings.roadFriction, TireRelaxationLength=settings.relaxationLength, SteeringController=driver, InternalStep=0.002, StopSpeed=0.5*speed, FigNum=-1);

% Means over half a second, taken twice, take out the shaking at each wave
average = @(values) movmean(movmean(values, 101), 101);
steering = inputsUsed(:,1);
U = states(:,4); V = states(:,5); yawRate = states(:,6);
slipAngles = atan2(V + yawRate*car.Layout.X', U - yawRate*car.Layout.Y') - steering*car.Layout.Front';
off = fcn_INTERNAL_offMiddle(states(:,1:2), centerline);
frontSlip = average(-180/pi*mean(slipAngles(:,[1 4]), 2));
rearSlip = average(-180/pi*mean(slipAngles(:,[2 3]), 2));
sideways = average(results.Acceleration(:,2));                                            % with dV/dt: a car whose slide grows turns less than U*r says
lastRow = find([frontSlip; Inf] > 20, 1) - 1;                                             % from here on the front tires only slide
isLate = times > times(end) - min(6, timeInCurve - 3);                                    % once it has settled
isKept = (1:2:numel(times))';
isKept = isKept(times(isKept) >= timeBefore - 1E-9);
if isSharper
	isKept = isKept(isKept <= lastRow);
elseif speed ~= settings.pairSpeed
	isKept = isKept(1:0);                                                                 % only panel 4 shows the drive itself
end
run = struct('Times', times(isKept) - timeBefore, 'Places', states(isKept,1:2), 'Heading', states(isKept,3), 'Steering', 180/pi*steering(isKept), 'Off', off(isKept), ...
	'Sideways', sideways(isKept), 'FrontSlip', frontSlip(isKept), 'RearSlip', rearSlip(isKept), 'MeanSteering', 180/pi*mean(steering(isLate)), ...
	'FarthestOff', max(abs(off)), 'HardestTurn', max(sideways(1:lastRow)), 'Centerline', centerline(1:end*~isempty(isKept),:), 'CurveStart', speed*timeBefore);
end % Ends fcn_INTERNAL_driveCurve

%% fcn_INTERNAL_washboard
function road = fcn_INTERNAL_washboard(settings, car, roadLength)
% A road along X with the library's washboard from one wave length on, as the round
% tires feel it. To save time, a circle of the tire's size is rolled over a few waves
% only, and one of the waves it gives is repeated to the end of the road. The drives
% then ask for TireShape "point", since the rolling is done
waveLength = settings.waveLength;
fewWaves = fcn_VD_fillStandardRoadSurface('washboard', ReferencePath=[0 0; 7*waveLength 0], PatchStart=waveLength, PatchLength=5*waveLength, ...
	FeatureLength=waveLength, FeatureHeight=settings.waveHeight);
rolled = fcn_VD_roadSurfaceTireEnvelope(fewWaves, car.Corners.TireRadii(1), FigNum=-1);
isInside = rolled.Stations > 3*waveLength + 1E-6 & rolled.Stations < 4*waveLength - 1E-6;
oneWave = [0, rolled.Stations(isInside) - 3*waveLength];                                  % m from the wave's start
waveStart = interp1(rolled.Stations, rolled.Heights(1,:), 3*waveLength);
waveHeights = [waveStart, rolled.Heights(1,isInside)];
numWaves = ceil(roadLength/waveLength) + 1;
stations = reshape(oneWave' + waveLength*(1:numWaves), 1, []);
road = rolled;
road.ReferencePath = [0 0; stations(end) + waveLength, 0];
road.Stations = [0, stations, (numWaves + 1)*waveLength];
road.Heights = [0, repmat(waveHeights, 1, numWaves), waveStart].*ones(size(rolled.Heights,1), 1);
road.Friction = [];
end % Ends fcn_INTERNAL_washboard

%% fcn_INTERNAL_offMiddle
function off = fcn_INTERNAL_offMiddle(places, centerline)
% How far each place is from the road's middle, m, positive to its left. The nearest
% piece of the road is looked for near the last one, since the car moves on along it
off = zeros(size(places,1), 1);
pieces = diff(centerline);
pieceLengths = sqrt(sum(pieces.^2, 2));
nearest = 1;
for ith_time = 1:size(places,1)
	rows = (max(1, nearest - 10):min(size(pieces,1), nearest + 60))';
	toCar = places(ith_time,:) - centerline(rows,:);
	shares = min(max(sum(toCar.*pieces(rows,:), 2)./pieceLengths(rows).^2, 0), 1);
	gaps = toCar - shares.*pieces(rows,:);
	[~, best] = min(sum(gaps.^2, 2));
	nearest = rows(best);
	off(ith_time) = (pieces(nearest,1)*gaps(best,2) - pieces(nearest,2)*gaps(best,1))/pieceLengths(nearest);
end
end % Ends fcn_INTERNAL_offMiddle

%% fcn_INTERNAL_drawRide
function stepLines = fcn_INTERNAL_drawRide(demoAxes, vehicleParameters, run, waves, frames, stepIndex)
% Panel 1, one frame: the car stands in the picture, and the road passes under it
stepLines = {};
c = fcn_INTERNAL_colors;
now = frames(stepIndex);
drawGain = 3;                                                                             % heights are drawn this many times larger
along = linspace(-3.2, 3.2, 321)';                                                        % m from the center of mass
frontArm = vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle;
heightAt = @(places) waves(2)*sin(2*pi*places/waves(1));
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	carAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.31 0.89 0.42]);
	held.Road = patch(carAxes, 0, 0, c.Road, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
	held.RoadLine = plot(carAxes, 0, 0, '-', 'LineWidth', 3, 'Color', c.Road);
	held.Car = fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct('TireHeights', zeros(1,4)), ...
		PlotDetails=struct('AxesHandle', carAxes, 'BodyType', "doubleTrack", 'MotionDrawGain', drawGain, 'Color', c.Body));
	set(carAxes, 'DataAspectRatio', [1 1 1], 'XLim', [-3.2 3.2], 'YLim', [-0.35 1.8]);
	xlabel(carAxes, 'Distance from the center of mass [m]', 'FontWeight', 'bold');
	ylabel(carAxes, 'Height [m]', 'FontWeight', 'bold');
	title(carAxes, sprintf('heights of road, wheels and body drawn %g times larger', drawGain), 'FontSize', 11);
	waveAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.07 0.89 0.13]);
	places = linspace(0, 3*waves(1), 601);
	plot(waveAxes, places, 100*heightAt(places), '-', 'LineWidth', 3, 'Color', c.Road);
	set(waveAxes, 'XLim', places([1 end]), 'YLim', 150*waves(2)*[-1 1]);
	xlabel(waveAxes, 'Distance along the road [m]', 'FontWeight', 'bold');
	ylabel(waveAxes, 'Height [cm]', 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
up = drawGain*heightAt(run.FrontPlace(now) - frontArm + along);
set(held.Road, 'XData', [along; 3.2; -3.2], 'YData', [up; -0.5; -0.5]);
set(held.RoadLine, 'XData', along, 'YData', up);
fcn_VD_plotVehicleStickFigureSide(vehicleParameters, struct('BodyHeight', run.Body(now), 'BodyPitch', run.Pitch(now), 'TireHeights', run.Wheels(now,:)), ...
	PlotDetails=struct('Handles', held.Car, 'BodyType', "doubleTrack", 'MotionDrawGain', drawGain));
end % Ends fcn_INTERNAL_drawRide

%% fcn_INTERNAL_drawWaves
function stepLines = fcn_INTERNAL_drawWaves(demoAxes, runs, speeds, ride, waves, waveTimes, stepIndex)
% Panel 2, one frame: road, front wheel and body over three waves, at two speeds, with
% dots that move along them; and below, how far they move against speed. Heights in cm
stepLines = {};
waveHeight = 100*waves(2);                                                                % cm
c = fcn_INTERNAL_colors;
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	for ith_run = 2:-1:1
		run = runs(ith_run);
		driveSpeed = (run.FrontPlace(end) - run.FrontPlace(1))/run.Times(end);
		curveAxes = fcn_INTERNAL_tile(demoAxes, [0.08 + 0.475*(ith_run - 1), 0.47, 0.415, 0.24]);
		held.Speeds(ith_run) = driveSpeed;
		held.Curves{ith_run} = fcn_INTERNAL_threeWaves(run, waves);
		curves = held.Curves{ith_run};
		curveColors = [c.Road; c.Front; c.Body];
		for ith_curve = 1:3
			plot(curveAxes, curves(:,1), curves(:,1 + ith_curve), '-', 'LineWidth', 5.5 - ith_curve, 'Color', curveColors(ith_curve,:));
		end
		for ith_curve = 1:3
			held.Dots(ith_run,ith_curve) = plot(curveAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', curveColors(ith_curve,:), 'MarkerEdgeColor', 'k');
		end
		set(curveAxes, 'XLim', [0 curves(end,1)], 'YLim', 1.5*waveHeight*[-1 1]);
		title(curveAxes, sprintf('%.0f m/s', driveSpeed), 'FontSize', 13);
		xlabel(curveAxes, 'Distance along the road [m]', 'FontWeight', 'bold');
		ylabel(curveAxes, 'Height [cm]', 'FontWeight', 'bold');
	end
	speedAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.07 0.89 0.27]);
	plot(speedAxes, [0 speeds(end)], waveHeight*[1 1], '-', 'LineWidth', 5, 'Color', c.Road);
	plot(speedAxes, speeds, ride.WheelHalf(:,2), '-', 'LineWidth', 3, 'Color', c.Rear);
	plot(speedAxes, speeds, ride.WheelHalf(:,1), '-', 'LineWidth', 3, 'Color', c.Front);
	plot(speedAxes, speeds, ride.BodyHalf, '-', 'LineWidth', 3, 'Color', c.Body);
	set(speedAxes, 'XLim', [0 speeds(end)], 'YLim', [0 1.1*max(ride.WheelHalf(:))]);
	legend(speedAxes, {'road', 'rear wheels', 'front wheels', 'body'}, 'Location', 'east', 'FontSize', 11, 'AutoUpdate', 'off');
	xlabel(speedAxes, 'Speed [m/s]', 'FontWeight', 'bold');
	ylabel(speedAxes, 'Up and down by [cm]', 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_run = 1:2
	curves = held.Curves{ith_run};
	place = mod(held.Speeds(ith_run)*waveTimes(stepIndex), curves(end,1));                    % after three waves the dots begin again
	if stepIndex == numel(waveTimes)
		place = curves(end,1);
	end
	heights = interp1(curves(:,1), curves(:,2:4), place);
	for ith_curve = 1:3
		set(held.Dots(ith_run,ith_curve), 'XData', place, 'YData', heights(ith_curve));
	end
end
end % Ends fcn_INTERNAL_drawWaves

%% fcn_INTERNAL_drawTires
function stepLines = fcn_INTERNAL_drawTires(demoAxes, speeds, ride)
% Panel 3: the largest load on a tire, and how much of the time it is in the air
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
tireColors = [c.Front; c.Rear];
loadAxes = fcn_INTERNAL_plotTile(demoAxes, 1, 'Speed [m/s]', 'Load on one tire [kN]');
airAxes = fcn_INTERNAL_plotTile(demoAxes, 2, 'Speed [m/s]', 'Time in the air [% of all time]');
for ith_tire = 2:-1:1
	restLines(ith_tire) = plot(loadAxes, [0 speeds(end)], ride.RestLoads(ith_tire)*[1 1], '-', 'LineWidth', 1.5, 'Color', tireColors(ith_tire,:)); %#ok<AGROW>
	loadLines(ith_tire) = plot(loadAxes, speeds, ride.LargestLoads(:,ith_tire), '-', 'LineWidth', 4, 'Color', tireColors(ith_tire,:)); %#ok<AGROW>
	airLines(ith_tire) = plot(airAxes, speeds, ride.Airborne(:,ith_tire), '-', 'LineWidth', 4, 'Color', tireColors(ith_tire,:)); %#ok<AGROW>
end
set(loadAxes, 'XLim', [0 speeds(end)], 'YLim', [0 1.15*max(ride.LargestLoads(:))]);
set(airAxes, 'XLim', [0 speeds(end)], 'YLim', [0 1.25*max(ride.Airborne(:))]);
legend(loadAxes, [loadLines restLines], {'front, largest', 'rear, largest', 'front, at rest', 'rear, at rest'}, 'Location', 'southeast', 'FontSize', 11);
legend(airAxes, airLines, {'front tires', 'rear tires'}, 'Location', 'southeast', 'FontSize', 11);
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawTires

%% fcn_INTERNAL_drawCurve
function stepLines = fcn_INTERNAL_drawCurve(demoAxes, vehicleParameters, runs, road, curveTimes, stepIndex)
% Panel 4, one frame: both cars on their curved roads from above, each with the line
% it has driven and a close-up that moves with it, and below them the steering. road: [width, leaves at, wave length], m
stepLines = {};
c = fcn_INTERNAL_colors;
carColors = [c.Smooth; c.Washboard];
roadNames = {'smooth road', 'washboard'};
time = curveTimes(stepIndex);
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	steerAxes = fcn_INTERNAL_tile(demoAxes, [0.08 0.07 0.89 0.17]);
	for ith_road = 2:-1:1
		run = runs(ith_road);
		% The curve as a whole, and a close-up that moves along with the car
		mapAxes = fcn_INTERNAL_tile(demoAxes, [0.02 + 0.49*(ith_road - 1), 0.30, 0.47, 0.43]);
		held.Closeups(ith_road) = fcn_INTERNAL_tile(demoAxes, [0.045 + 0.49*(ith_road - 1), 0.425, 0.15, 0.17]);
		viewAxes = [mapAxes held.Closeups(ith_road)];
		for ith_view = 1:2
			fcn_INTERNAL_drawRoad(viewAxes(ith_view), run.Centerline, road(1), road(3)*(ith_road == 2));
			held.Trails(ith_road,ith_view) = plot(viewAxes(ith_view), 0, 0, '-', 'LineWidth', 2, 'Color', carColors(ith_road,:));
			held.Cars(ith_road,ith_view) = fcn_VD_plotVehicleStickFigure(vehicleParameters, struct('X', 0, 'Y', 0, 'Phi', 0), PlotDetails=struct('AxesHandle', viewAxes(ith_view), ...
				'BodyType', "doubleTrack", 'Color', carColors(ith_road,:)));
			set(viewAxes(ith_view), 'DataAspectRatio', [1 1 1], 'XTick', [], 'YTick', [], 'Color', 'w');
		end
		left = run.CurveStart + 2;                                                        % m, the map's left edge
		set(mapAxes, 'XLim', left + [0 99], 'YLim', [-6 62]);
		text(mapAxes, 0.03, 0.95, roadNames{ith_road}, 'Units', 'normalized', 'FontSize', 14, 'FontWeight', 'bold', 'Color', carColors(ith_road,:), 'VerticalAlignment', 'top');
		held.Words(ith_road) = text(mapAxes, 0.36, 0.95, '','Units', 'normalized', 'FontSize', 13, 'FontWeight', 'bold', 'Color', carColors(ith_road,:), 'VerticalAlignment', 'top');
		plot(mapAxes, left + [66 86], [0 0], '-', 'LineWidth', 3, 'Color', c.Dark);
		text(mapAxes, left + 88, 0, '20 m', 'FontSize', 11);
		plot(steerAxes, run.Times, run.Steering, '-', 'LineWidth', 3, 'Color', carColors(ith_road,:));
		held.Dots(ith_road) = plot(steerAxes, 0, 0, 'o', 'MarkerSize', 10, 'MarkerFaceColor', carColors(ith_road,:), 'MarkerEdgeColor', 'k');
	end
	set(steerAxes, 'XLim', [0 curveTimes(end)], 'YLim', [0 1.08*max(vertcat(runs.Steering))]);
	xlabel(steerAxes, 'Time in the curve [s]', 'FontWeight', 'bold');
	ylabel(steerAxes, 'Steering [deg]', 'FontWeight', 'bold');
	setappdata(demoAxes, 'demoPanels_held', held);
end
for ith_road = 1:2
	run = runs(ith_road);
	[~, now] = min(abs(run.Times - time));
	set(held.Trails(ith_road,:), 'XData', run.Places(1:now,1), 'YData', run.Places(1:now,2));
	for ith_view = 1:2
		fcn_VD_plotVehicleStickFigure(vehicleParameters, struct('X', run.Places(now,1), 'Y', run.Places(now,2), 'Phi', run.Heading(now), 'SteeringAngles', pi/180*run.Steering(now)*[1 0 0 1]), ...
			PlotDetails=struct('Handles', held.Cars(ith_road,ith_view), 'BodyType', "doubleTrack", 'Color', carColors(ith_road,:)));
	end
	set(held.Closeups(ith_road), 'XLim', run.Places(now,1) + 7*[-1 1], 'YLim', run.Places(now,2) + 6*[-1 1]);
	set(held.Dots(ith_road), 'XData', run.Times(now), 'YData', run.Steering(now));
	words = sprintf('steering %.0f deg', run.Steering(now));
	if any(abs(run.Off(1:now)) > road(2))
		words = {words, 'OFF THE ROAD'};
	end
	set(held.Words(ith_road), 'String', words);
end
end % Ends fcn_INTERNAL_drawCurve

%% fcn_INTERNAL_drawLimits
function stepLines = fcn_INTERNAL_drawLimits(demoAxes, roadSpeeds, curveRuns, numHeld, limitSpeeds, hardestTurns, curveRadius, shares, stepIndex)
% Panel 5, one frame: the steering that holds the curve, up to the last speed at which
% the car holds it, and the hardest turn at each speed. The lines grow with the speed
stepLines = {};
c = fcn_INTERNAL_colors;
carColors = [c.Smooth; c.Washboard];
held = getappdata(demoAxes, 'demoPanels_held');
if isempty(held)
	plotAxes = [fcn_INTERNAL_plotTile(demoAxes, 1, 'Speed [m/s]', sprintf('Steering in the %g m curve [deg]', curveRadius)), ...
		fcn_INTERNAL_plotTile(demoAxes, 2, 'Speed [m/s]', 'Hardest turn: sideways acceleration [m/s^2]')];
	held.Limits = {[roadSpeeds{1}(1), max([roadSpeeds{1}(end), roadSpeeds{2}(end)])], [0, limitSpeeds(end)]};
	for ith_road = 2:-1:1
		isHeld = 1:numHeld(ith_road);
		held.Points{ith_road,1} = [roadSpeeds{ith_road}(isHeld)', [curveRuns{ith_road}(isHeld).MeanSteering]'];
		held.Points{ith_road,2} = [limitSpeeds', hardestTurns(:,ith_road)];
		for ith_plot = 1:2
			held.Lines(ith_road,ith_plot) = plot(plotAxes(ith_plot), NaN, NaN, '-', 'LineWidth', 4, 'Color', carColors(ith_road,:));
			held.Dots(ith_road,ith_plot) = plot(plotAxes(ith_plot), NaN, NaN, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 9, 'MarkerFaceColor', carColors(ith_road,:), 'MarkerEdgeColor', 'k');
		end
		held.Words(ith_road) = text(plotAxes(1), held.Points{ith_road,1}(end,1) - 0.3, held.Points{ith_road,1}(end,2), sprintf('holds it to %g m/s  ', held.Points{ith_road,1}(end,1)), ...
			'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 12, 'FontWeight', 'bold', 'Color', carColors(ith_road,:), 'Visible', 'off');
	end
	set(held.Words(2), 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'Position', [held.Points{2,1}(end,1) + 0.3, held.Points{2,1}(end,2)], 'String', sprintf('holds it to %g m/s', held.Points{2,1}(end,1)));
	set(plotAxes(1), 'XLim', held.Limits{1} + [0 1], 'YLim', [0 1.2*max(held.Points{1,1}(:,2))]);
	set(plotAxes(2), 'XLim', held.Limits{2}, 'YLim', [0 1.2*max(hardestTurns(:))]);
	for ith_plot = 1:2
		legend(plotAxes(ith_plot), held.Lines(:,ith_plot), {'smooth road', 'washboard'}, 'Location', 'southeast', 'FontSize', 11, 'AutoUpdate', 'off');
	end
	setappdata(demoAxes, 'demoPanels_held', held);
end
onOff = {'off', 'on'};
for ith_plot = 1:2
	speedNow = held.Limits{ith_plot}(1) + shares(stepIndex)*diff(held.Limits{ith_plot});
	for ith_road = 1:2
		points = held.Points{ith_road,ith_plot};
		isDone = points(:,1) <= speedNow + 1E-9;
		grown = points(isDone,:);
		if any(isDone) && ~all(isDone)
			grown = [grown; speedNow, interp1(points(:,1), points(:,2), speedNow)]; %#ok<AGROW>
		end
		set(held.Lines(ith_road,ith_plot), 'XData', grown(:,1), 'YData', grown(:,2));
		set(held.Dots(ith_road,ith_plot), 'XData', points(isDone,1), 'YData', points(isDone,2));
		if ith_plot == 1
			set(held.Words(ith_road), 'Visible', onOff{1 + all(isDone)});
		end
	end
end
end % Ends fcn_INTERNAL_drawLimits

%% fcn_INTERNAL_drawSlips
function stepLines = fcn_INTERNAL_drawSlips(demoAxes, runs)
% Panel 6: the slip angles in front and at the rear against the sideways acceleration,
% and the front less the rear
stepLines = {};
if ~isempty(getappdata(demoAxes, 'demoPanels_held'))
	return
end
c = fcn_INTERNAL_colors;
carColors = [c.Smooth; c.Washboard];
slipAxes = fcn_INTERNAL_plotTile(demoAxes, 1, 'Sideways acceleration [m/s^2]', 'Slip angle [deg]');
gapAxes = fcn_INTERNAL_plotTile(demoAxes, 2, 'Sideways acceleration [m/s^2]', 'Front less rear slip angle [deg]');
plot(gapAxes, [0 5.5], [0 0], '-', 'LineWidth', 1.5, 'Color', c.Dark);
for ith_road = 2:-1:1
	run = runs(ith_road);
	[~, last] = max(run.Sideways);
	isShown = run.Sideways > 0.3 & (1:numel(run.Sideways))' <= last;
	frontLines(ith_road) = plot(slipAxes, run.Sideways(isShown), run.FrontSlip(isShown), '-', 'LineWidth', 5, 'Color', carColors(ith_road,:)); %#ok<AGROW>
	rearLines(ith_road) = plot(slipAxes, run.Sideways(isShown), run.RearSlip(isShown), '-', 'LineWidth', 1.5, 'Color', carColors(ith_road,:)); %#ok<AGROW>
	gapLines(ith_road) = plot(gapAxes, run.Sideways(isShown), run.FrontSlip(isShown) - run.RearSlip(isShown), '-', 'LineWidth', 4, 'Color', carColors(ith_road,:)); %#ok<AGROW>
end
set(slipAxes, 'XLim', [0 5.5], 'YLim', [0 28]);
set(gapAxes, 'XLim', [0 5.5], 'YLim', [-2 9]);
legend(slipAxes, [frontLines rearLines], {'smooth, front', 'washboard, front', 'smooth, rear', 'washboard, rear'}, 'Location', 'northwest', 'FontSize', 11);
legend(gapAxes, gapLines, {'smooth road', 'washboard'}, 'Location', 'northwest', 'FontSize', 11);
text(gapAxes, 5.35, 0.1, 'above: UNDERSTEER', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 11, 'FontWeight', 'bold');
text(gapAxes, 5.35, -0.15, 'below: oversteer', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 11, 'FontWeight', 'bold');
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSlips

%% fcn_INTERNAL_drawSummary
function stepLines = fcn_INTERNAL_drawSummary(demoAxes, points)
% Panel 7: the main points, each with the numbers that show it. Only what the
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
	text(textAxes, 0.10, rowMiddle + 0.17, points{ith_point,1}, 'FontSize', 13, 'FontWeight', 'bold');
	text(textAxes, 0.10, rowMiddle - 0.17, points{ith_point,2}, 'FontSize', 11, 'Color', [0.25 0.25 0.25]);
end
setappdata(demoAxes, 'demoPanels_held', true);
end % Ends fcn_INTERNAL_drawSummary

%% fcn_INTERNAL_threeWaves
function curves = fcn_INTERNAL_threeWaves(run, waves)
% [distance, road, front wheel, body] over three waves, m and cm, from the moment the
% front wheels are at the start of a wave. The body's height is from its own middle.
% waves: [length height], m
waveLength = waves(1);
curves = [run.FrontPlace, 100*waves(2)*sin(2*pi*run.FrontPlace/waveLength), 100*run.Wheels(:,1), 100*(run.Body - (max(run.Body) + min(run.Body))/2)];
start = waveLength*ceil(curves(1,1)/waveLength);
places = start + linspace(0, 3*waveLength, 241)';
curves = [places - start, interp1(curves(:,1), curves(:,2:4), places)];
end % Ends fcn_INTERNAL_threeWaves

%% fcn_INTERNAL_drawRoad
function fcn_INTERNAL_drawRoad(mapAxes, centerline, width, waveLength)
% A road from above, as a band along its middle. waveLength above 0: a line on each
% crest of the waves, straight across the road
c = fcn_INTERNAL_colors;
directions = atan2(gradient(centerline(:,2)), gradient(centerline(:,1)));
toLeft = width/2*[-sin(directions) cos(directions)];
edges = [centerline + toLeft; flipud(centerline - toLeft)];
patch(mapAxes, edges(:,1), edges(:,2), 0.45 + 0.55*c.Road, 'EdgeColor', c.Road, 'LineWidth', 1.5);
if waveLength > 0
	along = [0; cumsum(sqrt(sum(diff(centerline).^2, 2)))];
	crests = (waveLength*3/8:waveLength:along(end))';
	crestPlaces = interp1(along, [centerline toLeft], crests);
	acrossX = [crestPlaces(:,1) - crestPlaces(:,3), crestPlaces(:,1) + crestPlaces(:,3), nan(size(crests))]';
	acrossY = [crestPlaces(:,2) - crestPlaces(:,4), crestPlaces(:,2) + crestPlaces(:,4), nan(size(crests))]';
	plot(mapAxes, acrossX(:), acrossY(:), '-', 'LineWidth', 1, 'Color', 0.15 + 0.85*c.Road);
end
end % Ends fcn_INTERNAL_drawRoad

%% fcn_INTERNAL_colors
function c = fcn_INTERNAL_colors
% One thing keeps one color through all panels
c = struct('Smooth', [0.00 0.35 0.80], 'Washboard', [0.80 0.05 0.45], ...                    % the two roads, and the car on each
	'Body', [0.85 0.33 0.10], 'Front', [0.15 0.15 0.15], 'Rear', [0.60 0.60 0.60], ...      % the car's body; its front and rear wheels
	'Road', [0.55 0.45 0.35], 'Dark', [0.2 0.2 0.2], 'Middle', [0.48 0.48 0.48]);
end % Ends fcn_INTERNAL_colors

%% fcn_INTERNAL_plotTile
function thisAxes = fcn_INTERNAL_plotTile(demoAxes, side, acrossName, upName)
% One of two large plots side by side (side 1: left, 2: right)
thisAxes = fcn_INTERNAL_tile(demoAxes, [0.09 + 0.50*(side - 1), 0.08, 0.38, 0.60]);
xlabel(thisAxes, acrossName, 'FontWeight', 'bold');
ylabel(thisAxes, upName, 'FontWeight', 'bold');
end % Ends fcn_INTERNAL_plotTile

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
