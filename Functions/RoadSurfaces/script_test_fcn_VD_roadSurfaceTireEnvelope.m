% script_test_fcn_VD_roadSurfaceTireEnvelope.m
% tests fcn_VD_roadSurfaceTireEnvelope.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurfaceTireEnvelope
%   % * First write (W190)

% TO-DO:
%
% (none)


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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a pothole, as a tire of 0.3 m radius feels it
figNum = 10001;
titleString = sprintf('DEMO case: a pothole, as a tire of 0.3 m radius feels it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road, with a grid of heights
roadSurface = fcn_VD_fillStandardRoadSurface('pothole');

% The call, exactly as you would type it (0.3 is the tire's radius, in m):
rolledRoad = fcn_VD_roadSurfaceTireEnvelope(roadSurface, 0.3, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(rolledRoad.EnvelopeRadius == 0.3);
assert(isequal(rolledRoad.Transverse, roadSurface.Transverse));
assert(size(rolledRoad.Heights,2) == numel(rolledRoad.Stations));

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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: over a square edge it follows the circle that geometry gives
figNum = 20001;
titleString = sprintf('TEST case: over a square edge it follows the circle that geometry gives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

R = 0.3; h = 0.05;
makeRoad = @(stations, heights) struct('Type','stGrid', 'Stations', stations, 'Transverse', [-1 1], 'Heights', [heights; heights]);
readRoad = @(road, stations) fcn_VD_roadSurface(road, [stations(:), zeros(numel(stations),1)], InputCoordinates="ST", FigNum=-1);
stepRoad = makeRoad([0 2 2.0001 5], [0 0 h h]);
stepRolled = fcn_VD_roadSurfaceTireEnvelope(stepRoad, R);
stations = linspace(1, 3, 777)';
% The circle rests on the level road until the corner at 2.0001 lifts it
distances = max(0, 2.0001 - stations);
expected = max(0, h - R + sqrt(max(0, R^2 - distances.^2)));
assert(max(abs(readRoad(stepRolled, stations) - expected)) < 3E-4);
% It is first felt sqrt(2*R*h - h^2) ahead
firstFelt = 2.0001 - sqrt(2*R*h - h^2);
assert(readRoad(stepRolled, firstFelt - 0.002) < 1E-4 && readRoad(stepRolled, firstFelt + 0.004) > 1E-3);

%% TEST case: it equals a brute-force search on rough ground, on every transverse line
figNum = 20002;
titleString = sprintf('TEST case: it equals a brute-force search on rough ground, on every transverse line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stationLines = 0:0.05:6;
heights = 0.03*[sin(7*stationLines) + 0.5*sin(31*stationLines); cos(9*stationLines) - 0.4*sin(40*stationLines); zeros(size(stationLines))];
roughRoad = struct('Type','stGrid', 'Stations', stationLines, 'Transverse', [-1 0 1], 'Heights', heights);
roughRolled = fcn_VD_roadSurfaceTireEnvelope(roughRoad, R);
reach = linspace(-R, R, 6001);
lifts = sqrt(R^2 - reach.^2) - R;
for ith_line = 1:3
	for station = 0.5:0.171:5.5
		roadThere = interp1(stationLines, heights(ith_line,:), station + reach);
		bruteForce = max(roadThere + lifts);
		found = fcn_VD_roadSurface(roughRolled, [station roughRoad.Transverse(ith_line)], InputCoordinates="ST", FigNum=-1);
		assert(abs(found - bruteForce) < 1.5E-4);
	end
end
assert(all(abs(roughRolled.Heights(3,:)) < 1E-12));           % the level line stays level

%% TEST case: level roads and steady slopes keep their shape, with no lines added
figNum = 20003;
titleString = sprintf('TEST case: level roads and steady slopes keep their shape, with no lines added');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

levelRolled = fcn_VD_roadSurfaceTireEnvelope(makeRoad([0 1000], [0 0]), R);
assert(isequal(levelRolled.Stations, [0 1000]) && all(abs(levelRolled.Heights) < 1E-12, 'all'));
gradeRolled = fcn_VD_roadSurfaceTireEnvelope(makeRoad([0 1000], [0 20]), R);
[height, ~, ~, slope] = fcn_VD_roadSurface(gradeRolled, [500 0], InputCoordinates="ST");
gradeAngle = atan(0.02);
assert(abs(height - (10 + R/cos(gradeAngle) - R)) < 1.1E-4 && abs(slope(1) - 0.02) < 1E-6);
assert(numel(gradeRolled.Stations) < 20);
% Flat ground has nothing to roll over
flatRolled = fcn_VD_roadSurfaceTireEnvelope(struct('Type','flat','Height',0.2), R);
assert(flatRolled.Height == 0.2);

%% TEST case: friction and everything else in the road stay as they were
figNum = 20004;
titleString = sprintf('TEST case: friction and everything else in the road stay as they were');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

icyRoad = stepRoad;
icyRoad.ReferencePath = [0 0; 5 0];
icyRoad.Friction = struct('Type','stRegions', 'Regions', [0 5 -1 0 0.1]);
icyRolled = fcn_VD_roadSurfaceTireEnvelope(icyRoad, R);
assert(isequal(icyRolled.Friction, icyRoad.Friction) && isequal(icyRolled.ReferencePath, icyRoad.ReferencePath));

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20005;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{stepRoad, 0}, 'tireRadius'; ...
	{stepRoad, 0.3, 'LineSpacing', 0.1}, 'lineSpacing'; ...
	{stepRoad, 0.3, 'HeightTolerance', 0}, 'heightTolerance'; ...
	{5, 0.3}, 'roadSurface'; ...
	{stepRolled, 0.3}, 'alreadyRolled'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_roadSurfaceTireEnvelope(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_roadSurfaceTireEnvelope:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

fastRolled = fcn_VD_roadSurfaceTireEnvelope(stepRoad, 0.3, FigNum=-1);
assert(isequal(fastRolled, stepRolled));

% Make sure plot did NOT open up
assert(isempty(findall(groot, 'Type', 'figure')));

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

%% BUG
% (none yet)

%% Fail conditions
if 1==0

	%% Fails because a rolled road is not rolled again
	fcn_VD_roadSurfaceTireEnvelope(stepRolled, 0.35);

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
