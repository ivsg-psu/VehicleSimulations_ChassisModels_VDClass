% script_test_fcn_VD_roadSurface.m
% tests fcn_VD_roadSurface: flat ground, constant friction, and friction
% boxes in station-transverse coordinates (design note
% Documents/Documentation_VDClass_RoadSurface.md, section 6; W048).

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurface
%   % * First write (W048; D069, D070)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - Cases for the other ground types when they are added (W030).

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

%% Code tests start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____          _        _______        _
%  / ____|        | |      |__   __|      | |
% | |     ___   __| | ___     | | ___  ___| |_ ___
% | |    / _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | |___| (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  \_____\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
assert(isequal({allTypes.Name}, {'flat','constant','stRegions'}));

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
%% FAST mode: same answers, and the speed of four tires (one simulation step)
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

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
end

%% Functions follow
