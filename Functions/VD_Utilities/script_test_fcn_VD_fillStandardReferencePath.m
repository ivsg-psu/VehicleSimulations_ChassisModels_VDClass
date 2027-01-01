% script_test_fcn_VD_fillStandardReferencePath.m
% tests fcn_VD_fillStandardReferencePath.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_fillStandardReferencePath
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * First write (W019, D006, D007). Each section makes its own
%   %   inputs, so it passes when run alone.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * The eased corner (D037): DEMO 10004, TEST 20006 (shape, tightest
%   %   radius, curvature growing steadily), TEST 20007 (easement as long
%   %   as allowed: all spiral), fail condition for a too-long easement;
%   %   TEST 20001 now lists three paths.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * The work-zone shift (W061): DEMO 10005, TEST 20008 (MUTCD taper
%   %   length, corners, shape), TEST 20009 (cones: half a lane left of
%   %   the path, 20 ft apart), TEST 20010 (new fields empty for the other
%   %   paths); fail conditions for its options; TEST 20001 lists four.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * The winding road (W095, D160): DEMO 10006, TEST 20011 (heading
%   %   bound, spirals only, demand rising from about 2 to 7 m/s^2, the
%   %   same seed the same road, sideways copies 8 m apart never close);
%   %   TEST 20001 lists five; fail conditions for RoadLength, RoadSeed.
%   % * The ladder road (D163): TEST 20012 (four zones in order, the ice's
%   %   friction, each zone's peak demand); TEST 20001 lists six.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillStandardReferencePath
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: the standard lane change
figNum = 10001;
titleString = sprintf('DEMO case: the standard lane change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', FigNum=figNum);

% Check variable types
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));

% Check variable sizes
assert(size(referencePath,2)==2);
assert(size(referencePath,1)>=2);

% Check variable values: one 12 ft lane to the left, about 160 m long
assert(isequal(referencePath(1,:), [0 0]));
assert(abs(referencePath(end,2) - 3.6576) < 1E-9);
assert(abs(pathInfo.PathLength - 160) < 0.01);
assert(pathInfo.U==20);
assert(pathInfo.LaneChangeLength==60);
assert(pathInfo.SteeringAmplitudeDegrees > 0 && pathInfo.SteeringAmplitudeDegrees < 5);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the standard intersection corner
figNum = 10002;
titleString = sprintf('DEMO case: the standard intersection corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=figNum);

% Check variable types
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));

% Check variable sizes
assert(size(referencePath,2)==2);

% Check variable values: ends 50 m below the arc's end, R=7 to the right
assert(isequal(referencePath(1,:), [0 0]));
assert(max(abs(referencePath(end,:) - [57 -57])) < 1E-12);
assert(pathInfo.CornerRadius==7);
assert(pathInfo.U==6);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: lane changes of 30, 50 and 60 m on one plot
figNum = 10003;
titleString = sprintf('DEMO case: lane changes of 30, 50 and 60 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

for changeLength = [30 50 60]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=changeLength, FigNum=figNum);
	assert(abs(referencePath(end,2) - 3.6576) < 1E-9);
	assert(abs(pathInfo.PathLength - (100 + changeLength)) < 0.01);
end

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the eased corner, next to the plain one
figNum = 10004;
titleString = sprintf('DEMO case: the eased intersection corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=figNum);
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));
assert(size(referencePath,2)==2);

% Check variable values
assert(isequal(referencePath(1,:), [0 0]));
assert(pathInfo.CornerRadius==7);
assert(pathInfo.EasementLength==7);
assert(pathInfo.U==6);
assert(isnan(pathInfo.LaneChangeLength));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the work-zone shift, MUTCD taper and a short one
figNum = 10005;
titleString = sprintf('DEMO case: the work-zone shift and its cones');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=20.6, FigNum=figNum);
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));
assert(size(referencePath,2)==2);
assert(isequal(size(pathInfo.Corners), [4 2]));
assert(size(pathInfo.Cones,2)==2);

% Check variable values: starts at [0 0], ends back at Y = 0, 45 mph
assert(isequal(referencePath(1,:), [0 0]));
assert(referencePath(end,2)==0);
assert(abs(pathInfo.U - 45*0.44704) < 1E-12);
assert(abs(pathInfo.TaperLength - 82.296) < 1E-9);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the winding road of the animated model ladder
figNum = 10006;
titleString = sprintf('DEMO case: the winding road (bends tighten along it)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% 'windingRoad': its length and the seed of its random choices are options
[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('windingRoad', FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(referencePath));
assert(isstruct(pathInfo));
assert(size(referencePath,2)==2);

% Check variable values: starts at [0 0] heading +X, at least 800 m, 20 m/s
assert(isequal(referencePath(1,:), [0 0]));
assert(pathInfo.PathLength >= 800 - 0.01);
assert(pathInfo.U==20);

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

%% TEST case: the list of path names
figNum = 20001;
titleString = sprintf('TEST case: the list of path names');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange');
assert(isequal(allPathNames, {'laneChange','intersectionCorner','intersectionCornerEased','workZoneShift','windingRoad','ladderRoad'}));

%% TEST case: every path has no gap over the spacing and no repeated point
figNum = 20002;
titleString = sprintf('TEST case: point spacing, no repeats');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, allPathNames] = fcn_VD_fillStandardReferencePath('laneChange');
for ith_path = 1:numel(allPathNames)
	for pointSpacing = [0.25 1]
		referencePath = fcn_VD_fillStandardReferencePath(allPathNames{ith_path}, PointSpacing=pointSpacing);
		gaps = sqrt(sum(diff(referencePath).^2, 2));
		assert(all(gaps > 1E-9));
		assert(all(gaps <= pointSpacing + 1E-9));
	end
end

%% TEST case: lane change shape (one 12 ft lane, flat before and after, smooth)
figNum = 20003;
titleString = sprintf('TEST case: lane change shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for changeLength = [30 50 60]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('laneChange', LaneChangeLength=changeLength);
	X = referencePath(:,1);
	Y = referencePath(:,2);
	assert(abs(pathInfo.LaneWidth - 3.6576) < 1E-12);

	% Straight and flat before the change
	assert(all(Y(X<=50)==0));
	% Straight in the new lane after it: the heading comes back to zero by
	% itself, so the exit stays within 1 mm of one lane over its 50 m
	exitPart = X >= 50 + changeLength + 1;
	assert(max(abs(Y(exitPart) - 3.6576)) < 1E-3);
	% Always moving forward, never shifting back to the right
	assert(all(diff(X) > 0));
	assert(all(diff(Y) >= -1E-12));
	% Half a lane is reached at the middle of the change, plus half a
	% step (0.25/2 m): the solver holds each steering value over its step,
	% which delays the whole change by half a step (measured 2026-12-03)
	distanceDriven = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
	inChange = find(diff(Y) > 1E-12) + 1;
	halfLaneDistance = interp1(Y(inChange), distanceDriven(inChange), 3.6576/2);
	assert(abs(halfLaneDistance - (50 + changeLength/2 + 0.25/2)) < 1E-3);
	% Smooth: the heading changes by only a little from one gap to the next
	headings = atan2(diff(Y), diff(X));
	assert(max(abs(diff(headings))) < 0.01);
	% Curvature starts at zero: the FIRST heading change of the lane
	% change is much smaller than the largest one (no sudden jump; a
	% cosine-shaped Y would start at its largest curvature)
	headingChanges = abs(diff(headings));
	iFirstChange = find(headingChanges > 0, 1, 'first');
	assert(headingChanges(iFirstChange) < 0.05*max(headingChanges));
end

%% TEST case: corner shape (on the circle, right turn, correct length)
figNum = 20004;
titleString = sprintf('TEST case: corner shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for cornerRadius = [7 10]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCorner', CornerRadius=cornerRadius);
	X = referencePath(:,1);
	Y = referencePath(:,2);

	% Points of the arc are exactly one radius from the center
	arcCenter = [50, -cornerRadius];
	onArc = X>=50 & Y<=0 & Y>=-cornerRadius;
	distances = sqrt(sum((referencePath(onArc,:) - arcCenter).^2, 2));
	assert(max(abs(distances - cornerRadius)) < 1E-9);

	% Ends after a 50 m exit straight, heading -Y (a right turn)
	assert(max(abs(referencePath(end,:) - [50+cornerRadius, -cornerRadius-50])) < 1E-12);
	assert(all(abs(X(Y < -cornerRadius) - (50+cornerRadius)) < 1E-12));

	% Length: two straights plus a quarter circle (chords are a bit shorter)
	trueLength = 100 + pi/2*cornerRadius;
	assert(pathInfo.PathLength <= trueLength + 1E-9);
	assert(pathInfo.PathLength >  trueLength - 0.01);
	assert(pathInfo.CornerRadius==cornerRadius);
	assert(isnan(pathInfo.LaneChangeLength));
end

%% TEST case: options that do not apply are ignored
figNum = 20005;
titleString = sprintf('TEST case: options that do not apply are ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

pathDefault = fcn_VD_fillStandardReferencePath('laneChange');
pathWithRadius = fcn_VD_fillStandardReferencePath('laneChange', CornerRadius=20);
assert(isequal(pathDefault, pathWithRadius));

pathDefault = fcn_VD_fillStandardReferencePath('intersectionCorner');
pathWithLength = fcn_VD_fillStandardReferencePath('intersectionCorner', LaneChangeLength=30);
assert(isequal(pathDefault, pathWithLength));
pathWithEasement = fcn_VD_fillStandardReferencePath('intersectionCorner', EasementLength=3);
assert(isequal(pathDefault, pathWithEasement));

%% TEST case: eased corner shape (right turn, tightest radius, steady curvature)
figNum = 20006;
titleString = sprintf('TEST case: eased corner shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for cornerRadius = [7 10]
	for easementLength = [3 7]
		[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', ...
			CornerRadius=cornerRadius, EasementLength=easementLength);
		X = referencePath(:,1);
		Y = referencePath(:,2);
		gaps = sqrt(sum(diff(referencePath).^2, 2));

		% Straight and flat approach
		assert(all(Y(X<=50)==0));
		% Heading +X at the start, -Y at the end: a 90-degree right turn
		headings = unwrap(atan2(diff(Y), diff(X)));
		assert(abs(headings(1)) < 1E-12);
		assert(abs(headings(end) + pi/2) < 1E-9);
		% Exit straight: 50 m along -Y at one X
		exitPart = Y <= Y(end) + 50 + 1E-9;
		assert(max(abs(X(exitPart) - X(end))) < 1E-9);

		% Curvature from one gap to the next (heading change / distance)
		curvatures = -diff(headings) ./ ((gaps(1:end-1) + gaps(2:end))/2);
		% Never tighter than CornerRadius (within 1%), and reaching it
		assert(max(curvatures) <= 1.01/cornerRadius);
		assert(max(curvatures) >= 0.99/cornerRadius);
		assert(all(curvatures >= -1E-9));
		% Grows steadily: no jump bigger than the spiral's own slope allows
		curvatureSlope = (1/cornerRadius)/easementLength;   % 1/m per m
		assert(max(abs(diff(curvatures))) <= 2*curvatureSlope*max(gaps) + 1E-9);

		% Length: two straights, two spirals and the arc (chords a bit shorter)
		trueLength = 100 + pi/2*cornerRadius + easementLength;
		assert(pathInfo.PathLength <= trueLength + 1E-9);
		assert(pathInfo.PathLength >  trueLength - 0.01);
		assert(pathInfo.EasementLength==easementLength);
	end
end

% The plain corner, by contrast, jumps to full curvature in one gap
referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner');
headings = unwrap(atan2(diff(referencePath(:,2)), diff(referencePath(:,1))));
headingChanges = abs(diff(headings));
iFirstChange = find(headingChanges > 1E-12, 1, 'first');
assert(headingChanges(iFirstChange) > 0.3*max(headingChanges));

%% TEST case: an easement as long as allowed makes an all-spiral bend
figNum = 20007;
titleString = sprintf('TEST case: all-spiral eased corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('intersectionCornerEased', EasementLength=pi/2*7);
headings = unwrap(atan2(diff(referencePath(:,2)), diff(referencePath(:,1))));
assert(abs(headings(end) + pi/2) < 1E-9);
assert(abs(pathInfo.PathLength - (100 + pi*7)) < 0.01);

%% TEST case: work-zone shift, MUTCD taper length, corners and shape
figNum = 20008;
titleString = sprintf('TEST case: work-zone shift taper and shape');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

laneWidth = 12*0.3048;
% MUTCD: 45 mph and up, L = W*S (ft); a shifting taper is L/2.
% 12 ft at 45 mph: 540 ft, so 270 ft = 82.296 m
[~, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift');
assert(abs(pathInfo.TaperLength - 270*0.3048) < 1E-9);
% 55 mph: 12*55/2 = 330 ft
[~, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', WorkZoneSpeed=55*0.44704);
assert(abs(pathInfo.TaperLength - 330*0.3048) < 1E-9);
% Below 45 mph, L = W*S^2/60: 35 mph gives 12*35^2/60/2 = 122.5 ft
[~, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', WorkZoneSpeed=35*0.44704);
assert(abs(pathInfo.TaperLength - 122.5*0.3048) < 1E-9);

% A taper given by length overrides the MUTCD one; corners in driving order
for taperLength = [82.296 20.6]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=taperLength, WorkLength=150);
	expectedCorners = [100 0; 100+taperLength -laneWidth; 250+taperLength -laneWidth; 250+2*taperLength 0];
	assert(max(abs(pathInfo.Corners - expectedCorners), [], 'all') < 1E-9);
	assert(pathInfo.TaperLength==taperLength);
	assert(pathInfo.WorkLength==150);
	% Every corner is a point of the path (the corners are sharp)
	for ith_corner = 1:4
		assert(min(sqrt(sum((referencePath - pathInfo.Corners(ith_corner,:)).^2, 2))) < 1E-9);
	end
	% Flat before the first taper and after the second; on the shoulder between
	X = referencePath(:,1); Y = referencePath(:,2);
	assert(all(Y(X <= 100)==0));
	assert(all(abs(Y(X >= expectedCorners(4,1))) < 1E-12));
	assert(all(abs(Y(X >= expectedCorners(2,1) & X <= expectedCorners(3,1)) + laneWidth) < 1E-12));
	% Never outside the two lanes; always moving forward
	assert(all(Y <= 1E-12 & Y >= -laneWidth - 1E-12));
	assert(all(diff(X) > 0));
	% Length: the straights plus the two slanted tapers
	trueLength = 100 + 150 + 200 + 2*sqrt(taperLength^2 + laneWidth^2);
	assert(abs(pathInfo.PathLength - trueLength) < 1E-9);
end

%% TEST case: work-zone cones, half a lane left of the path, 20 ft apart
figNum = 20009;
titleString = sprintf('TEST case: work-zone cones');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

laneWidth = 12*0.3048;
for taperLength = [82.296 20.6]
	[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=taperLength);
	cones = pathInfo.Cones;
	assert(pathInfo.ConeSpacing==20*0.3048);
	% The first cone at the start of the first taper, half a lane left (at
	% a corner the path's direction is averaged over 0.5 m, so it is
	% turned by half the taper's angle: up to 0.2 m off for a 20.6 m taper)
	assert(max(abs(cones(1,:) - (pathInfo.Corners(1,:) + [0 laneWidth/2]))) < 0.2);
	% On the work area the cones stand on the old lane line, Y = -laneWidth/2
	onShoulder = cones(:,1) > pathInfo.Corners(2,1) + 1 & cones(:,1) < pathInfo.Corners(3,1) - 1;
	assert(any(onShoulder));
	assert(max(abs(cones(onShoulder,2) + laneWidth/2)) < 1E-9);
	% Every cone is half a lane from the path (a cone right at a corner may be a little closer)
	distances = zeros(size(cones,1),1);
	for ith_cone = 1:size(cones,1)
		distances(ith_cone) = min(sqrt(sum((referencePath - cones(ith_cone,:)).^2, 2)));
	end
	assert(max(abs(distances - laneWidth/2)) < 0.15);
	assert(median(abs(distances - laneWidth/2)) < 0.15);
	% All cones lie to the LEFT of the path (+Y side of the driving direction):
	% never below the old lane line (a corner cone may sit a few cm lower)
	assert(all(cones(:,2) > -laneWidth/2 - 0.05));
	% Spaced 20 ft along the path: neighbors are about 6.1 m apart (wider
	% around the outside of a corner)
	coneGaps = sqrt(sum(diff(cones).^2, 2));
	assert(all(coneGaps < 6.5) && abs(median(coneGaps) - 20*0.3048) < 1E-6);
	% None past the end of the second taper
	assert(all(cones(:,1) <= pathInfo.Corners(4,1) + 0.2));
end

%% TEST case: the new fields are empty or NaN for the other paths
figNum = 20010;
titleString = sprintf('TEST case: work-zone fields on other paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for pathName = {'laneChange','intersectionCorner','intersectionCornerEased'}
	[~, pathInfo] = fcn_VD_fillStandardReferencePath(pathName{1});
	assert(isnan(pathInfo.TaperLength));
	assert(isnan(pathInfo.WorkLength));
	assert(isempty(pathInfo.Corners));
	assert(isempty(pathInfo.Cones));
	assert(isnan(pathInfo.ConeSpacing));
end
% And the work-zone options leave the other paths unchanged
pathDefault = fcn_VD_fillStandardReferencePath('laneChange');
pathWithTaper = fcn_VD_fillStandardReferencePath('laneChange', TaperLength=10, WorkLength=20, WorkZoneSpeed=5);
assert(isequal(pathDefault, pathWithTaper));

%% TEST case: the winding road's shape
figNum = 20011;
titleString = sprintf('TEST case: winding road: heading, spirals, rising demand, seed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[referencePath, pathInfo] = fcn_VD_fillStandardReferencePath('windingRoad');
gaps = sqrt(sum(diff(referencePath).^2, 2));
headings = unwrap(atan2(diff(referencePath(:,2)), diff(referencePath(:,1))));
% Its heading stays within 35 degrees of +X (a little more between points)
fprintf(1,'   heading from %.1f to %.1f deg\n', min(headings)*180/pi, max(headings)*180/pi);
assert(max(abs(headings)) < 36*pi/180);
% It weaves: both ways, many bends
assert(min(headings) < -15*pi/180 && max(headings) > 15*pi/180);
% Curvature from the heading change between points: it changes only
% gradually (spirals, no jumps), and the bends tighten along the road:
% speed^2 x curvature, the sideways demand at 20 m/s, peaks near 2 m/s^2
% early on and near 7 m/s^2 late
curvatures = diff(headings)./gaps(2:end);
stations = cumsum(gaps(2:end));
demand = pathInfo.U^2*abs(curvatures);
firstFifth = stations < pathInfo.PathLength/5;
lastFifth = stations > 4*pathInfo.PathLength/5;
fprintf(1,'   peak demand %.2f m/s^2 in the first fifth, %.2f in the last\n', max(demand(firstFifth)), max(demand(lastFifth)));
assert(max(demand(firstFifth)) > 1.5 && max(demand(firstFifth)) < 3.5);
assert(max(demand(lastFifth)) > 5.5 && max(demand(lastFifth)) < 7.2);
assert(max(abs(diff(curvatures))) < 0.002);          % no step in curvature (spirals)
assert(pathInfo.U^2/pathInfo.CornerRadius < 7.2);   % the tightest bend, as demand
% The same seed gives the same road; another seed another road
assert(isequal(referencePath, fcn_VD_fillStandardReferencePath('windingRoad')));
otherRoad = fcn_VD_fillStandardReferencePath('windingRoad', RoadSeed=2);
assert(~isequal(size(otherRoad), size(referencePath)) || max(abs(otherRoad - referencePath), [], 'all') > 1);
% RoadLength sets the length
[~, shortInfo] = fcn_VD_fillStandardReferencePath('windingRoad', RoadLength=300);
assert(shortInfo.PathLength >= 300 - 0.01 && shortInfo.PathLength < 450);
% A copy moved 8 m sideways (the ladder's next road) never comes closer
% than 8 cos(35 deg) = 6.55 m
copyPath = referencePath + [0 8];
closest = inf;
for ith_point = 1:20:size(copyPath,1)
	closest = min(closest, min(sqrt(sum((referencePath - copyPath(ith_point,:)).^2, 2))));
end
fprintf(1,'   closest approach of a copy 8 m to the side: %.2f m\n', closest);
assert(closest > 6.4);
% The other paths are unchanged by the road's options
assert(isequal(pathDefault, fcn_VD_fillStandardReferencePath('laneChange', RoadLength=200, RoadSeed=5)));

%% TEST case: the ladder road's four zones
figNum = 20012;
titleString = sprintf('TEST case: ladder road: agree, differ, danger, ice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[ladderPath, ladderInfo] = fcn_VD_fillStandardReferencePath('ladderRoad');
assert(isequal({ladderInfo.Zones.Name}, {'agree','differ','danger','ice'}));
assert(all(diff([ladderInfo.Zones.StationStart]) > 0));
assert(all([ladderInfo.Zones.StationEnd] > [ladderInfo.Zones.StationStart]));
assert(isnan(ladderInfo.Zones(1).Friction) && ladderInfo.Zones(4).Friction == 0.15);
% The sideways demand at 20 m/s, zone by zone
gaps = sqrt(sum(diff(ladderPath).^2, 2));
headings = unwrap(atan2(diff(ladderPath(:,2)), diff(ladderPath(:,1))));
stations = cumsum(gaps(2:end));
demand = ladderInfo.U^2*abs(diff(headings)./gaps(2:end));
zoneDemand = zeros(1, 4);
for ith_zone = 1:4
	inZone = stations >= ladderInfo.Zones(ith_zone).StationStart & stations <= ladderInfo.Zones(ith_zone).StationEnd;
	zoneDemand(ith_zone) = max(demand(inZone));
end
fprintf(1,'   peak demand by zone: agree %.1f, differ %.1f, danger %.1f, ice %.1f m/s^2\n', zoneDemand);
assert(zoneDemand(1) < 2.7 && zoneDemand(2) > 2.9 && zoneDemand(2) < 6.2);
assert(zoneDemand(3) > 0.75*9.81 && zoneDemand(3) < 12);    % past dry grip at cruise speed
assert(zoneDemand(4) > 15);                                % the dead man's curve: radius 20 m
assert(max(abs(headings)) < 36*pi/180);                    % its copies 8 m apart never cross
% The icy downgrade (D167): 12 degrees, 60 m, from the ice zone's start;
% even fully braked from rest, a car reaches the curve too fast for the ice
assert(isequal(size(ladderInfo.GradeProfile), [1 3]));
assert(abs(ladderInfo.GradeProfile(3) + 12*pi/180) < 1E-12);
assert(abs(ladderInfo.GradeProfile(1) - ladderInfo.Zones(4).StationStart) < 1E-9);
assert(abs(diff(ladderInfo.GradeProfile(1:2)) - 60) < 1E-9);
iceFriction = ladderInfo.Zones(4).Friction;
slopeGain = 9.81*(sind(12) - iceFriction*cosd(12));
leastSpeed = sqrt(2*slopeGain*60);
fprintf(1,'   downgrade: fully braked a car gains %.2f m/s^2; at the curve at least %.1f m/s, asking %.1f m/s^2 (grip %.2f)\n', ...
	slopeGain, leastSpeed, leastSpeed^2/20, iceFriction*9.81);
assert(slopeGain > 0 && leastSpeed^2/20 > 2*iceFriction*9.81);
% The other paths have no zones and are level
[~, windingInfo] = fcn_VD_fillStandardReferencePath('windingRoad');
assert(isempty(windingInfo.Zones));
assert(isempty(windingInfo.GradeProfile));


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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('laneChange', FigNum=[]);
assert(isnumeric(referencePath));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
assert(isnumeric(referencePath));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=[]);
end
slowMethod = toc;

% Do calculation with fast mode
tic;
for ith_test = 1:Niterations
	referencePath = fcn_VD_fillStandardReferencePath('intersectionCorner', FigNum=-1);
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
	% An unknown path name errors
	fcn_VD_fillStandardReferencePath('notAPath');

	% A winding road shorter than 100 m errors
	fcn_VD_fillStandardReferencePath('windingRoad', RoadLength=50);

	% A seed that is not a whole number errors
	fcn_VD_fillStandardReferencePath('windingRoad', RoadSeed=1.5);

	% A radius that is not positive errors
	fcn_VD_fillStandardReferencePath('intersectionCorner', CornerRadius=0);

	% An easement longer than pi/2*CornerRadius errors (no room for it)
	fcn_VD_fillStandardReferencePath('intersectionCornerEased', EasementLength=20);

	% Work zone: a speed, taper, work length or cone spacing that is not positive errors
	fcn_VD_fillStandardReferencePath('workZoneShift', WorkZoneSpeed=0);
	fcn_VD_fillStandardReferencePath('workZoneShift', TaperLength=-5);
	fcn_VD_fillStandardReferencePath('workZoneShift', WorkLength=0);
	fcn_VD_fillStandardReferencePath('workZoneShift', ConeSpacing=0);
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
