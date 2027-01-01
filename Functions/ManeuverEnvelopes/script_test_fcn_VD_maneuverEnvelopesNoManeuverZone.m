% script_test_fcn_VD_maneuverEnvelopesNoManeuverZone.m
% tests fcn_VD_maneuverEnvelopesNoManeuverZone.m

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesNoManeuverZone
%   % * First write (W049)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesNoManeuverZone
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Prius at 55 mph, the 10 in cube at X = 80 m
figNum = 10001;
titleString = sprintf('DEMO case: 55 mph, the no-maneuver zone behind a cube');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speed55 = 55*0.44704;
mu = 0.75;
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed55, FrictionCoefficient=mu);
times = (0:0.01:3)';
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=41));
cubeCorners = 0.127*[-1 -1; 1 -1; 1 1; -1 1] + [80 0];
startX = 0:0.5:85;
startY = -5:0.25:5;
zone = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, startX, startY, FrictionCoefficient=mu, ...
	VehicleParameters=vehicleParameters, FigNum=figNum);

% Check variable types
assert(isstruct(zone));
assert(islogical(zone.FlagNoManeuver));

% Check variable sizes
assert(isequal(size(zone.FlagNoManeuver), [numel(startY) numel(startX)]));
assert(isequal(size(zone.ZoneStartX), [numel(startY) 1]));
assert(size(zone.BoundaryPath,2)==2 && isequal(zone.BoundaryPath(1,:), zone.BoundaryPath(end,:)));

% Check variable values
rowCenter = find(startY==0);
zoneRows = find(~isnan(zone.ZoneStartX));
fprintf(1,'   straight at the cube: the zone runs from X = %.1f to %.1f m (the cube is at 80 m); zone rows Y = %.2f to %.2f m\n', ...
	zone.ZoneStartX(rowCenter), zone.ZoneEndX(rowCenter), startY(zoneRows(1)), startY(zoneRows(end)));
assert(any(zone.FlagNoManeuver(:)));
assert(~any(zone.FlagNoManeuver(:,1)));     % 80 m back there is time to steer or brake

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: each row equals the point of no return along a straight path at that Y
figNum = 20001;
titleString = sprintf('TEST case: same as fcn_VD_maneuverEnvelopesPointOfNoReturn, row by row');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The point-of-no-return function moves and grows the obstacle at every
% pose (transform, grow, blocked); this function grows it once and shifts
% it. Both must give the same answer at every start.
for rowY = [0 0.75 -0.75 1 -2 3.5]   % three rows inside the zone (half-width of the grown cube 1.0 m), three outside
	ith_row = find(startY==rowY);
	pathPoses = [startX' rowY*ones(numel(startX),1) zeros(numel(startX),1)];
	noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners, FrictionCoefficient=mu, ...
		VehicleParameters=vehicleParameters);
	assert(isequal(noReturn.NumberClear, zone.NumberClear(ith_row,:)'));
	assert(isequal(noReturn.FlagSteeringSafe, ~zone.FlagSteeringBlocked(ith_row,:)'));
	assert(isequal(noReturn.FlagBrakingSafe, ~zone.FlagBrakingBlocked(ith_row,:)'));
	assert(isequal(noReturn.FlagEitherSafe, ~zone.FlagNoManeuver(ith_row,:)'));
	if isnan(noReturn.IndexEither)
		assert(isnan(zone.ZoneStartX(ith_row)));
		fprintf(1,'   Y = %+.2f m: no point of no return, no zone\n', rowY);
	else
		assert(zone.ZoneStartX(ith_row) == startX(noReturn.IndexEither));
		fprintf(1,'   Y = %+.2f m: the point of no return at X = %.1f m, the zone starts at X = %.1f m\n', ...
			rowY, startX(noReturn.IndexEither), zone.ZoneStartX(ith_row));
	end
end
assert(sum(~isnan(zone.ZoneStartX)) >= 3);   % the check above covered rows inside the zone

%% TEST case: a start with the CG already inside the grown obstacle is in the zone
figNum = 20002;
titleString = sprintf('TEST case: inside the grown obstacle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Every maneuver starts at the CG, so its first point is already inside.
[gridX, gridY] = meshgrid(startX, startY);
box = zone.GrownBox;
flagInsideGrown = gridX >= box(1) & gridX <= box(2) & gridY >= box(3) & gridY <= box(4);
assert(any(flagInsideGrown(:)));
assert(all(zone.FlagNoManeuver(flagInsideGrown)));
% Past the obstacle (the rear bumper clear of its far face) nothing is blocked
assert(~any(zone.FlagNoManeuver(gridX > box(2))));

%% TEST case: far to the side, nothing is blocked; the zone is no wider than the grown box
figNum = 20003;
titleString = sprintf('TEST case: the zone is only as wide as the grown obstacle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Off the grown box sideways, braking straight never meets it, so no start is in the zone.
assert(~any(zone.FlagNoManeuver(gridY < box(3) | gridY > box(4))));
% Straight at the cube, the zone is one piece: every start between its edges is in it
ith_row = find(startY==0);
zoneColumns = find(zone.FlagNoManeuver(ith_row,:));
assert(isequal(zoneColumns, zoneColumns(1):zoneColumns(end)));
% By hand: straight ahead, braking alone fails from 77.879 - 41.083 = 36.796 m on
% (cube face 79.873 m less the 1.994 m to the front bumper, less U^2/(2 mu g));
% steering fails later at 55 mph, so the zone starts after that.
assert(zone.ZoneStartX(ith_row) > (80 - 0.127) - 1.994 - speed55^2/(2*mu*9.81));

%% TEST case: slower, the zone is shorter
figNum = 20004;
titleString = sprintf('TEST case: 20 m/s against 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

capabilitySlow = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 20, FrictionCoefficient=mu);
envelopeSlow = fcn_VD_maneuverEnvelopesSimulate(capabilitySlow, times, fcn_VD_maneuverEnvelopesPrimitives(capabilitySlow, times, NumberOfPrimitives=41));
zoneSlow = fcn_VD_maneuverEnvelopesNoManeuverZone(envelopeSlow, cubeCorners, startX, startY, FrictionCoefficient=mu, ...
	VehicleParameters=vehicleParameters);
fprintf(1,'   straight at the cube: the zone starts at X = %.1f m at 55 mph, %.1f m at 20 m/s; %d and %d starts in the zone\n', ...
	zone.ZoneStartX(ith_row), zoneSlow.ZoneStartX(ith_row), sum(zone.FlagNoManeuver(:)), sum(zoneSlow.FlagNoManeuver(:)));
assert(zoneSlow.ZoneStartX(ith_row) > zone.ZoneStartX(ith_row));
assert(sum(zoneSlow.FlagNoManeuver(:)) < sum(zone.FlagNoManeuver(:)));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesNoManeuverZone(struct('a',1), cubeCorners, startX, startY); ...
	@() fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, [1 2 3], startX, startY); ...
	@() fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, [3 2 1], startY); ...
	@() fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, startX, [0 NaN]); ...
	@() fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, startX, startY, FrictionCoefficient=0)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

smallX = 60:1:82;
smallY = -2:0.5:2;

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

zoneSmall = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, smallX, smallY, FrictionCoefficient=mu, ...
	VehicleParameters=vehicleParameters, FigNum=[]);
assert(any(zoneSmall.FlagNoManeuver(:)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

zoneSmallFast = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, smallX, smallY, FrictionCoefficient=mu, ...
	VehicleParameters=vehicleParameters, FigNum=-1);
assert(isequal(zoneSmallFast.FlagNoManeuver, zoneSmall.FlagNoManeuver));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 10;
tic;
for ith_test = 1:Niterations
	zoneSmall = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, smallX, smallY, FrictionCoefficient=mu, ...
		VehicleParameters=vehicleParameters, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	zoneSmall = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, smallX, smallY, FrictionCoefficient=mu, ...
		VehicleParameters=vehicleParameters, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	% Start X not increasing
	fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, [3 2 1], startY);
	% Zero friction
	fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, startX, startY, FrictionCoefficient=0);
end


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
