% script_test_fcn_VD_roadSurfaceGridHeights.m
% tests fcn_VD_roadSurfaceGridHeights.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadSurfaceGridHeights
%   % * First write (W190, Q422)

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

%% DEMO case: heights and slopes on a road that climbs and leans
figNum = 10001;
titleString = sprintf('DEMO case: heights and slopes on a road that climbs and leans');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. The road: 100 m long and 8 m wide, 2 m higher at its end and 0.24 m
%    higher on its left side. Its four corners are enough
roadSurface = struct('Type','stGrid', 'Stations', [0 100], 'Transverse', [-4 4], 'Heights', [0 2; 0.24 2.24]);

% 2. The points, [station transverse] in m
stPoints = [50 0; 100 4; 25 -4];

% The call, exactly as you would type it:
[heights, slopes] = fcn_VD_roadSurfaceGridHeights(roadSurface, stPoints);

fprintf(1,'Heights: %s m\n', mat2str(heights',4));

% For automatic testing only: check the results
assert(max(abs(heights - [1.12; 2.24; 0.5])) < 1E-12);
assert(max(abs(slopes - [0.02 0.03]), [], 'all') < 1E-12);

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

%% TEST case: on an uneven random grid the heights are MATLAB's own bilinear interpolation
figNum = 20001;
titleString = sprintf('TEST case: on an uneven random grid the heights are MATLAB''s own bilinear interpolation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

randomStream = RandStream('twister', 'Seed', 3);
unevenRoad = struct('Type','stGrid', 'Stations', cumsum(0.01 + rand(randomStream,1,500)), ...
	'Transverse', -5 + cumsum(0.1 + rand(randomStream,1,12)), 'Heights', rand(randomStream,12,500));
manyPoints = [unevenRoad.Stations(1) + (unevenRoad.Stations(end) - unevenRoad.Stations(1))*rand(randomStream,1000,1), ...
	unevenRoad.Transverse(1) + (unevenRoad.Transverse(end) - unevenRoad.Transverse(1))*rand(randomStream,1000,1)];
[heights, slopes, isOffGrid] = fcn_VD_roadSurfaceGridHeights(unevenRoad, manyPoints);
expectedHeights = interp2(unevenRoad.Stations, unevenRoad.Transverse, unevenRoad.Heights, manyPoints(:,1), manyPoints(:,2));
assert(max(abs(heights - expectedHeights)) < 1E-12 && ~any(isOffGrid));

%% TEST case: a few points and many points, which are searched in different ways, give exactly the same
figNum = 20002;
titleString = sprintf('TEST case: a few points and many points, which are searched in different ways, give exactly the same');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Every kind of place: inside, exactly on every grid line, and off each side
[stationMesh, transverseMesh] = meshgrid(unevenRoad.Stations(1:7:end), unevenRoad.Transverse);
lastStation = unevenRoad.Stations(end); lastTransverse = unevenRoad.Transverse(end);
allPoints = [manyPoints; stationMesh(:) transverseMesh(:); lastStation lastTransverse; -3 0; lastStation+3 0; 50 -20; 50 20];
[heights, slopes, isOffGrid] = fcn_VD_roadSurfaceGridHeights(unevenRoad, allPoints);
for ith_point = 1:size(allPoints,1)
	[oneHeight, oneSlope, oneIsOff] = fcn_VD_roadSurfaceGridHeights(unevenRoad, allPoints(ith_point,:), FigNum=-1);
	assert(isequal(oneHeight, heights(ith_point)) && isequal(oneSlope, slopes(ith_point,:)) && isequal(oneIsOff, isOffGrid(ith_point)));
end
fourHeights = fcn_VD_roadSurfaceGridHeights(unevenRoad, allPoints(1:4,:), FigNum=-1);
assert(isequal(fourHeights, heights(1:4)));
% Off the grid: the nearest edge, and level from there
assert(isequal(isOffGrid(end-3:end), true(4,1)) && ~any(isOffGrid(1:end-4)));
assert(slopes(end-3,1) == 0 && slopes(end-2,1) == 0 && slopes(end-1,2) == 0 && slopes(end,2) == 0);

%% TEST case: a lookup on a long road takes hardly longer than on a short one
figNum = 20003;
titleString = sprintf('TEST case: a lookup on a long road takes hardly longer than on a short one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

shortRoad = struct('Type','stGrid', 'Stations', 0:9, 'Transverse', [-1 1], 'Heights', zeros(2,10));
longRoad = struct('Type','stGrid', 'Stations', (0:1E5)/1E4, 'Transverse', [-1 1], 'Heights', zeros(2,1E5+1));
shortTime = timeit(@() fcn_VD_roadSurfaceGridHeights(shortRoad, [5.5 0], FigNum=-1));
longTime = timeit(@() fcn_VD_roadSurfaceGridHeights(longRoad, [5.5 0], FigNum=-1));
fprintf(1,'   10 lines: %.1f microseconds; 100001 lines: %.1f\n', 1E6*shortTime, 1E6*longTime);
assert(longTime < 1E-3);                                      % only far slower fails: computers differ

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20004;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{struct('Type','flat'), [5 0]}, 'roadSurface'; ...
	{setfield(shortRoad, 'Stations', 9:-1:0), [5 0]}, 'grid'; ...
	{shortRoad, 5}, 'stPoints'}; %#ok<SFLD>
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_roadSurfaceGridHeights(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_roadSurfaceGridHeights:' badCalls{ith_call,2}]), ...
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

fastHeights = fcn_VD_roadSurfaceGridHeights(unevenRoad, manyPoints, FigNum=-1);
assert(isequal(fastHeights, fcn_VD_roadSurfaceGridHeights(unevenRoad, manyPoints)));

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

	%% Fails because a position needs its transverse part too
	fcn_VD_roadSurfaceGridHeights(shortRoad, 5);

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
