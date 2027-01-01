% script_test_fcn_VD_roadSurface.m
% tests fcn_VD_roadSurface: flat ground, constant friction, and friction
% boxes in station-transverse coordinates (design note
% Documents/Documentation_VDClass_RoadSurface.md, section 6; W048).

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurface
%   % * First write (W048; D069, D070)
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurface
%   % * Cases 20009 to 20012 for the stGrid friction type (W030, Q247 A)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurface
%   % * Cases 20013 to 20019 for the stGrid ground type (W190, Q419 A)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurface
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

%% Set up the workspace
close all
muDry = fcn_VD_roadFrictionCoefficient('dry');   % the default friction (0.75, D052)

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1 (1XXXXXX: DEMO cases)
%% DEMO case: a gravel shoulder that follows an S-shaped road
figNum = 10001;
titleString = sprintf('DEMO case: a gravel shoulder that follows an S-shaped road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Sean's example (D069): two 12 ft lanes right of the centerline, then a
% gravel shoulder from -24 to -36 ft, mu 0.5, for stations 0 to 100 m
feet = 0.3048;
stations = (0:1:150)';
referencePath = [stations, 8*sin(2*pi*stations/150)];
roadSurface = struct('Type','flat', 'ReferencePath', referencePath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 100 -36*feet -24*feet 0.5], 'DefaultValue', 0.9));
% Query points mid-shoulder, at stations 2.5, 7.5, ... 147.5 m (kept off the
% box's edge at 100 m: a round trip st -> XY -> st on a bent path moves a
% point by up to about 0.1 m)
queryPoints = fcn_Path_convertSt2XY(referencePath, [(2.5:5:147.5)' -30*feet*ones(30,1)]);
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, real(queryPoints), FigNum=figNum);
sgtitle(titleString, 'Interpreter','none');

% On the shoulder for stations up to 100 m; past 100 m back to pavement
assert(all(frictionCoefficients(1:20) == 0.5));
assert(all(frictionCoefficients(21:end) == 0.9));

%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____          _        _______        _
%  / ____|        | |      |__   __|      | |
% | |     ___   __| | ___     | | ___  ___| |_ ___
% | |    / _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | |___| (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  \_____\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2 (2XXXXXX: TEST cases)
%% TEST case: flat ground and constant friction
figNum = 20001;
titleString = sprintf('TEST case: flat ground and constant friction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

points = [0 0; 10 -3; -5 7; 1e4 1e4];
[surfaceHeights, surfaceNormals, frictionCoefficients] = fcn_VD_roadSurface(struct('Type','flat'), points);
assert(isequal(surfaceHeights, zeros(4,1)));
assert(isequal(surfaceNormals, repmat([0 0 1],4,1)));
assert(isequal(frictionCoefficients, muDry*ones(4,1)));   % the default

roadSurface = struct('Type','flat', 'Height', 2.5, 'Friction', struct('Type','constant','Value',0.3));
[surfaceHeights, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, points);
assert(isequal(surfaceHeights, 2.5*ones(4,1)));
assert(isequal(frictionCoefficients, 0.3*ones(4,1)));

%% TEST case: inside a box, outside it, and the default
figNum = 20002;
titleString = sprintf('TEST case: inside a box, outside it, and the default');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

straightPath = [0 0; 200 0];
roadSurface = struct('Type','flat', 'ReferencePath', straightPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [40 60 -Inf Inf 0.1], 'DefaultValue', 0.8));
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [30 0; 45 -2; 55 3; 70 0; 40 0; 60 0]);
assert(isequal(frictionCoefficients, [0.8; 0.1; 0.1; 0.8; 0.1; 0.1]));   % edges count as inside

%% TEST case: t is positive to the LEFT of the path (README C9)
figNum = 20003;
titleString = sprintf('TEST case: t is positive to the left of the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Path going +X: left is +Y. A box on t >= 0 must catch the left point only.
roadSurface = struct('Type','flat', 'ReferencePath', straightPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 200 0 Inf 0.1]));
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [50 2; 50 -2]);
assert(isequal(frictionCoefficients, [0.1; muDry]));

% Path going -X: left is now -Y
roadSurface.ReferencePath = flipud(straightPath);
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [50 2; 50 -2]);
assert(isequal(frictionCoefficients, [muDry; 0.1]));

%% TEST case: where boxes overlap, the lowest mu wins in either row order (D070)
figNum = 20004;
titleString = sprintf('TEST case: overlap, lowest mu wins in either row order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

boxes = [0 100 -Inf Inf 0.5; 40 60 -Inf Inf 0.1; 50 150 -Inf Inf 0.7];
points = [20 0; 45 0; 55 0; 80 0; 120 0; 180 0];
expected = [0.5; 0.1; 0.1; 0.5; 0.7; muDry];
for ith_order = 1:6
	orders = perms(1:3);
	roadSurface = struct('Type','flat', 'ReferencePath', straightPath, ...
		'Friction', struct('Type','stRegions', 'Regions', boxes(orders(ith_order,:),:)));
	[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, points);
	assert(isequal(frictionCoefficients, expected));
end

% A box with mu above the default still wins inside it (a grippy patch)
roadSurface = struct('Type','flat', 'ReferencePath', straightPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 10 -Inf Inf 1.1], 'DefaultValue', 0.9));
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [5 0]);
assert(frictionCoefficients == 1.1);   % the default is only for points in no box

%% TEST case: a box follows the bends of an S-shaped path
figNum = 20005;
titleString = sprintf('TEST case: a box follows the bends of an S-shaped path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stations = (0:2:300)';
sPath = [stations, 20*sin(2*pi*stations/300)];
roadSurface = struct('Type','flat', 'ReferencePath', sPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 Inf -6 -3 0.2]));
queryStations = (10:10:250)';
rightOfPath = real(fcn_Path_convertSt2XY(sPath, [queryStations -4.5*ones(size(queryStations))]));
leftOfPath  = real(fcn_Path_convertSt2XY(sPath, [queryStations  4.5*ones(size(queryStations))]));
[~, ~, frictionRight] = fcn_VD_roadSurface(roadSurface, rightOfPath);
[~, ~, frictionLeft]  = fcn_VD_roadSurface(roadSurface, leftOfPath);
assert(all(frictionRight == 0.2));
assert(all(frictionLeft == muDry));

%% TEST case: points just outside a corner of the path give a real, finite mu
figNum = 20006;
titleString = sprintf('TEST case: points just outside a corner give a real, finite mu');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

cornerPath = [0 0; 50 0; 50 50];    % a sharp left turn at (50, 0)
roadSurface = struct('Type','flat', 'ReferencePath', cornerPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 Inf -Inf 0 0.3]));
% Outside the corner: right of both segments, in the wedge past the corner
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [52 -2; 51 -1; 53 -0.5]);
assert(isreal(frictionCoefficients) && all(isfinite(frictionCoefficients)));
assert(all(frictionCoefficients == 0.3));   % right of the path: inside the box

%% TEST case: points before the path's start and past its end
figNum = 20007;
titleString = sprintf('TEST case: points before the start and past the end of the path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = struct('Type','flat', 'ReferencePath', straightPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 200 -Inf Inf 0.4]));
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [-10 0; 210 0; 100 0]);
assert(isequal(frictionCoefficients, [muDry; muDry; 0.4]));    % stations -10 and 210 fall outside
roadSurface.Friction.Regions = [-Inf Inf -Inf Inf 0.4];
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [-10 0; 210 0]);
assert(isequal(frictionCoefficients, [0.4; 0.4]));

%% TEST case: many points at once, and the list of types
figNum = 20008;
titleString = sprintf('TEST case: many points at once, and the list of types');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = struct('Type','flat', 'ReferencePath', sPath, ...
	'Friction', struct('Type','stRegions', 'Regions', [0 100 -Inf 0 0.1; 50 200 -2 2 0.5]));
manyPoints = [300*rand(1000,1), 40*rand(1000,1) - 20];
[surfaceHeights, surfaceNormals, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, manyPoints);
assert(isequal(size(surfaceHeights),[1000 1]) && isequal(size(surfaceNormals),[1000 3]) && isequal(size(frictionCoefficients),[1000 1]));
assert(all(ismember(frictionCoefficients, [0.1 0.5 muDry])));
for ith_point = 1:20:1000   % one at a time gives the same answers
	[~, ~, oneFriction] = fcn_VD_roadSurface(roadSurface, manyPoints(ith_point,:));
	assert(oneFriction == frictionCoefficients(ith_point));
end

allTypes = fcn_VD_roadSurface('list');
assert(isequal({allTypes.Name}, {'flat','stGrid','constant','stRegions','stGrid'}));

%% TEST case: a friction grid along a straight road: grid points, between them, and t to the left
figNum = 20009;
titleString = sprintf('TEST case: stGrid values at and between grid points');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Path going +X, so s = X and t = Y. Rows of Mu are t = -2, 0, 2; columns
% are s = 0, 10, 20
gridFriction = struct('Type','stGrid', 'Stations', [0 10 20], 'Transverse', [-2 0 2], ...
	'Mu', [0.2 0.4 0.6; 0.3 0.5 0.7; 0.4 0.6 0.8]);
roadSurface = struct('Type','flat', 'ReferencePath', straightPath, 'Friction', gridFriction);
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [0 -2; 10 0; 20 2; 5 0; 10 1; 15 -1]);
assert(max(abs(frictionCoefficients - [0.2; 0.5; 0.8; 0.4; 0.55; 0.55])) < 1e-12);

% 'nearest' keeps patch edges sharp: no blended values
roadSurface.Friction.Method = 'nearest';
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [6 0.9; 6 1.1]);
assert(isequal(frictionCoefficients, [0.5; 0.6]));

%% TEST case: a friction grid bends with an S-shaped road
figNum = 20010;
titleString = sprintf('TEST case: stGrid follows the bends of an S-shaped path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A wet strip left of the centerline (t from 1 to 4 m) for the whole road,
% dry elsewhere; nearest, so the strip has sharp edges
gridFriction = struct('Type','stGrid', 'Stations', 0:10:300, 'Transverse', [-6 -3 0 1 4 7], ...
	'Mu', repmat([0.9; 0.9; 0.9; 0.5; 0.5; 0.9], 1, 31), 'Method', 'nearest');
roadSurface = struct('Type','flat', 'ReferencePath', sPath, 'Friction', gridFriction);
queryPoints = real(fcn_Path_convertSt2XY(sPath, [(15:20:275)' 2.5*ones(14,1); (15:20:275)' -4.5*ones(14,1)]));
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, queryPoints, FigNum=figNum);
sgtitle(titleString, 'Interpreter','none');
assert(all(frictionCoefficients(1:14) == 0.5));    % in the wet strip all along the bends
assert(all(frictionCoefficients(15:28) == 0.9));   % on the right, dry

%% TEST case: points off the grid get the nearest edge value, with one warning
figNum = 20011;
titleString = sprintf('TEST case: off the grid, the nearest edge value and a warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

gridFriction = struct('Type','stGrid', 'Stations', [0 10 20], 'Transverse', [-2 0 2], ...
	'Mu', [0.2 0.4 0.6; 0.3 0.5 0.7; 0.4 0.6 0.8]);
roadSurface = struct('Type','flat', 'ReferencePath', straightPath, 'Friction', gridFriction);
lastwarn('');
[~, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [10 9; 10 -9; 50 0; 10 0]);
assert(isequal(frictionCoefficients, [0.6; 0.4; 0.7; 0.5]));
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'fcn_VD_roadSurface:offGrid'));
assert(all(isfinite(frictionCoefficients)));

%% TEST case: a long road's grid stays small
figNum = 20012;
titleString = sprintf('TEST case: memory of a long road''s grid');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 5 km of winding road, 20 m wide, every 1 m along and 0.5 m across: the
% grid holds only the road's strip (Q247 A)
longStations = 0:1:5000;
longTransverse = -10:0.5:10;
gridFriction = struct('Type','stGrid', 'Stations', longStations, 'Transverse', longTransverse, ...
	'Mu', 0.9*ones(numel(longTransverse), numel(longStations)));
gridBytes = numel(gridFriction.Mu)*8;
fprintf(1,'   grid of %d x %d values: %.1f MB\n', size(gridFriction.Mu,1), size(gridFriction.Mu,2), gridBytes/1e6);
assert(gridBytes < 2e6);

%% TEST case: a grade and a bank from the grid's four corners (Sean's question, 2026-12-28)
figNum = 20013;
titleString = sprintf('TEST case: a grade and a bank from the grid''s four corners');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stream = RandStream('mt19937ar','Seed',1);
points = [1000*rand(stream,1000,1), 7*rand(stream,1000,1) - 3.5];
for angles = [1 2; 0.05 0.1; 4 6]'       % degrees, [grade; bank]
	slopes = tand(angles)';
	roadSurface = struct('Type','stGrid', 'ReferencePath', [0 0; 1000 0], 'Stations', [0 1000], 'Transverse', [-3.6 3.6], ...
		'Heights', slopes(1)*[0 1000] + slopes(2)*[-3.6; 3.6]);
	[surfaceHeights, surfaceNormals, ~, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, points);
	assert(max(abs(surfaceHeights - points*slopes')) < 1E-10);
	assert(max(abs(surfaceSlopes - slopes), [], 'all') < 1E-12);
	assert(max(abs(surfaceNormals - [-slopes 1]/norm([slopes 1])), [], 'all') < 1E-12);
end

%% TEST case: a sharp edge from two close lines, and a crown from a line on its ridge
figNum = 20014;
titleString = sprintf('TEST case: uneven lines: a sharp edge and a crown');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The square pothole and the bump of the quarter-car demo: the same heights
% as straight lines between the corners
corners = [0 0; 1.5 0; 1.51 -0.05; 2.0 -0.05; 2.01 0; 4 0; 4.01 0.05; 4.3 0.05; 4.31 0; 9 0];
roadSurface = struct('Type','stGrid', 'ReferencePath', [0 0; 9 0], 'Stations', corners(:,1)', 'Transverse', [-2 2], 'Heights', [1; 1]*corners(:,2)');
stations = linspace(0, 9, 5001)';
[surfaceHeights, ~, ~, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, [stations 0.3*ones(5001,1)]);
assert(max(abs(surfaceHeights - interp1(corners(:,1), corners(:,2), stations))) < 1E-12);
assert(all(abs(surfaceSlopes(stations > 1.5 & stations < 1.51, 1) + 5) < 1E-9));    % 5 cm down in 1 cm
assert(isequal(surfaceSlopes(:,2), zeros(5001,1)));

% A crown, 2% down to both sides
roadSurface = struct('Type','stGrid', 'ReferencePath', [0 0; 9 0], 'Stations', [0 9], 'Transverse', [-3 0 4], 'Heights', -0.02*[3; 0; 4]*[1 1]);
[surfaceHeights, ~, ~, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, [5 -1.5; 5 0; 5 2]);
assert(max(abs(surfaceHeights + 0.02*[1.5; 0; 2])) < 1E-14);
assert(max(abs(surfaceSlopes([1 3],2) - [0.02; -0.02])) < 1E-14);

%% TEST case: normals agree with the heights around a point, on a bent road
figNum = 20015;
titleString = sprintf('TEST case: normals agree with the heights around a point, on a bent road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A road with four headings; the points stay clear of its corners and of
% the grid's own lines, where the slope changes
bentPath = [0 0; 40 0; 70 30; 70 70; 40 100];
gridStations = 0:1.3:180;
gridTransverse = -4:0.7:4;
roadSurface = struct('Type','stGrid', 'ReferencePath', bentPath, 'Stations', gridStations, 'Transverse', gridTransverse, ...
	'Heights', 0.1*sin(gridStations/3).*cos(gridTransverse'/2));
stPoints = [10.2 1.0; 20.9 -2.3; 55.5 1.7; 65.1 -1.0; 100.7 2.4; 105.8 -3.1; 135.8 0.4; 145.4 -0.8];
points = real(fcn_Path_convertSt2XY(bentPath, stPoints));
[~, surfaceNormals, ~, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, points);
smallStep = 1E-5;
heightAt = @(shift) fcn_VD_roadSurface(roadSurface, points + shift);
gradient = [heightAt([smallStep 0]) - heightAt([-smallStep 0]), heightAt([0 smallStep]) - heightAt([0 -smallStep])]/(2*smallStep);
expectedNormals = [-gradient ones(8,1)]./sqrt(1 + sum(gradient.^2,2));
assert(max(abs(surfaceNormals - expectedNormals), [], 'all') < 1E-6);
assert(max(abs(sqrt(sum(surfaceNormals.^2,2)) - 1)) < 1E-14);
assert(max(abs(sum(gradient.^2,2) - sum(surfaceSlopes.^2,2))) < 1E-6);

%% TEST case: InputCoordinates ST gives the same road
figNum = 20016;
titleString = sprintf('TEST case: InputCoordinates ST gives the same road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface.Friction = struct('Type','stRegions', 'Regions', [90 110 -Inf Inf 0.2]);
[heightsXY, normalsXY, frictionXY, slopesXY] = fcn_VD_roadSurface(roadSurface, points);
[heightsST, normalsST, frictionST, slopesST] = fcn_VD_roadSurface(roadSurface, stPoints, InputCoordinates="ST");
assert(max(abs(heightsXY - heightsST)) < 1E-10 && max(abs(slopesXY - slopesST), [], 'all') < 1E-9);
assert(isequal(frictionXY, frictionST) && any(frictionST == 0.2) && any(frictionST == muDry));
assert(max(abs(normalsXY(:,3) - normalsST(:,3))) < 1E-10);     % turned about the vertical, so the same tilt
[~, ~, frictionPlotted] = fcn_VD_roadSurface(roadSurface, stPoints, InputCoordinates="ST", FigNum=figNum);
sgtitle(titleString, 'Interpreter','none');
assert(isequal(frictionPlotted, frictionST));

%% TEST case: off the height grid, the nearest edge height, level, and a warning
figNum = 20017;
titleString = sprintf('TEST case: off the height grid, the nearest edge height and a warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = struct('Type','stGrid', 'ReferencePath', [0 0; 100 0], 'Stations', [10 20], 'Transverse', [-2 2], 'Heights', [0 1; 0.4 1.4]);
lastwarn('');
[surfaceHeights, ~, ~, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, [5 -2; 30 -2; 15 5; 20 2]);
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'fcn_VD_roadSurface:offHeightGrid'));
assert(max(abs(surfaceHeights - [0; 1; 0.9; 1.4])) < 1E-14);
assert(max(abs(surfaceSlopes - [0 0.1; 0 0.1; 0.1 0; 0.1 0.1]), [], 'all') < 1E-14);

%% TEST case: height and friction each on their own grid
figNum = 20018;
titleString = sprintf('TEST case: height and friction each on their own grid');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = struct('Type','stGrid', 'ReferencePath', [0 0; 100 0], 'Stations', [0 50 100], 'Transverse', [-5 5], 'Heights', [0 1 0; 0 1 0], ...
	'Friction', struct('Type','stGrid', 'Stations', [0 100], 'Transverse', [-5 0 5], 'Mu', [0.2 0.2; 0.5 0.5; 0.8 0.8]));
[surfaceHeights, ~, frictionCoefficients] = fcn_VD_roadSurface(roadSurface, [25 -5; 75 2.5]);
assert(max(abs(surfaceHeights - [0.5; 0.5])) < 1E-14);
assert(max(abs(frictionCoefficients - [0.2; 0.65])) < 1E-14);
% Without friction, the ground is the same and the friction is empty
[heightsOnly, ~, noFriction] = fcn_VD_roadSurface(roadSurface, [25 -5; 75 2.5], FindFriction=false);
assert(isequal(heightsOnly, surfaceHeights) && isempty(noFriction));

%% TEST case: one point, four, many and none
figNum = 20019;
titleString = sprintf('TEST case: one point, four, many and none');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

roadSurface = fcn_VD_fillStandardRoadSurface('offRoad', ReferencePath=bentPath);
manyPoints = [130*rand(stream,1000,1), 10*rand(stream,1000,1) - 9];
[manyHeights, manyNormals, ~, manySlopes] = fcn_VD_roadSurface(roadSurface, manyPoints, InputCoordinates="ST");
[fourHeights, fourNormals, ~, fourSlopes] = fcn_VD_roadSurface(roadSurface, manyPoints(1:4,:), InputCoordinates="ST");
assert(isequal(fourHeights, manyHeights(1:4)) && isequal(fourNormals, manyNormals(1:4,:)) && isequal(fourSlopes, manySlopes(1:4,:)));
for ith_point = 1:4
	assert(fcn_VD_roadSurface(roadSurface, manyPoints(ith_point,:), InputCoordinates="ST") == manyHeights(ith_point));
end
assert(isempty(fcn_VD_roadSurface(roadSurface, zeros(0,2))));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8 (8XXXXXX: FAST cases)
%% FAST mode: same answers, and the speed of four tires (one simulation step)
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

roadSurface = struct('Type','flat', 'ReferencePath', straightPath, 'Friction', struct('Type','stGrid', ...
	'Stations', [0 100 200], 'Transverse', [-2 0 2], 'Mu', [0.2 0.4 0.6; 0.3 0.5 0.7; 0.4 0.6 0.8]));
fourTires = [100 1; 100 -1; 98 -1; 98 1];
[~, ~, frictionNormal] = fcn_VD_roadSurface(roadSurface, fourTires, FigNum=[]);
[~, ~, frictionFast] = fcn_VD_roadSurface(roadSurface, fourTires, FigNum=-1);
assert(isequal(frictionNormal, frictionFast));

Niterations = 200;
tic;
for ith_iteration = 1:Niterations
	fcn_VD_roadSurface(roadSurface, fourTires, FigNum=[]);
end
slowTime = toc;
tic;
for ith_iteration = 1:Niterations
	fcn_VD_roadSurface(roadSurface, fourTires, FigNum=-1);
end
fastTime = toc;
fprintf(1,'Four tires, %d calls: normal %.3f s, fast %.3f s (%.2f ms per fast call)\n', Niterations, slowTime, fastTime, 1000*fastTime/Niterations);

%% FAST mode: the height grid
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode of the height grid\n',figNum);

roadSurface = fcn_VD_fillStandardRoadSurface('offRoad');
fourTires = [100.1 -4.7; 97.4 -4.7; 97.4 -6.3; 100.1 -6.3];
[heightNormal, normalNormal] = fcn_VD_roadSurface(roadSurface, fourTires, InputCoordinates="ST");
[heightFast, normalFast] = fcn_VD_roadSurface(roadSurface, fourTires, InputCoordinates="ST", FigNum=-1);
assert(isequal(heightNormal, heightFast) && isequal(normalNormal, normalFast));
Niterations = 5000;
tic;
for ith_iteration = 1:Niterations
	fcn_VD_roadSurface(roadSurface, fourTires, InputCoordinates="ST", FigNum=-1);
end
fprintf(1,'   four tires on a grid of %d x %d: %.0f microseconds per call\n', size(roadSurface.Heights,1), size(roadSurface.Heights,2), 1E6*toc/Niterations);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)

%% Fail conditions
if 1==0
	%% Not a structure
	fcn_VD_roadSurface(5, [0 0]);
	%% Unknown ground type
	fcn_VD_roadSurface(struct('Type','bumpy'), [0 0]);
	%% Points with three columns
	fcn_VD_roadSurface(struct('Type','flat'), [0 0 0]);
	%% Unknown friction type
	fcn_VD_roadSurface(struct('Type','flat','Friction',struct('Type','wet')), [0 0]);
	%% A box with sEnd before sStart
	fcn_VD_roadSurface(struct('Type','flat','ReferencePath',[0 0; 1 0],'Friction',struct('Type','stRegions','Regions',[10 5 -1 1 0.5])), [0 0]);
	%% stRegions with no reference path
	fcn_VD_roadSurface(struct('Type','flat','Friction',struct('Type','stRegions','Regions',[0 5 -1 1 0.5])), [0 0]);
	%% stGrid with Mu the wrong size (S x T instead of T x S)
	fcn_VD_roadSurface(struct('Type','flat','ReferencePath',[0 0; 1 0],'Friction',struct('Type','stGrid','Stations',[0 1 2],'Transverse',[-1 1],'Mu',ones(3,2))), [0 0]);
	%% A height grid turned the wrong way (S x T instead of T x S)
	fcn_VD_roadSurface(struct('Type','stGrid','ReferencePath',[0 0; 1 0],'Stations',[0 1 2],'Transverse',[-1 1],'Heights',ones(3,2)), [0 0]);
	%% A height grid with no reference path, asked with X and Y
	fcn_VD_roadSurface(struct('Type','stGrid','Stations',[0 1],'Transverse',[-1 1],'Heights',ones(2)), [0 0]);
	%% stGrid with stations not increasing
	fcn_VD_roadSurface(struct('Type','flat','ReferencePath',[0 0; 1 0],'Friction',struct('Type','stGrid','Stations',[0 2 1],'Transverse',[-1 1],'Mu',ones(2,3))), [0 0]);
end

%% Functions follow
