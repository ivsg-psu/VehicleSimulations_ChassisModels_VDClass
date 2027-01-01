% script_test_fcn_VD_maneuverEnvelopesGrowObstacle.m
% tests fcn_VD_maneuverEnvelopesGrowObstacle.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverGrowObstacle
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverGrowObstacle
%   % * First write (W040 step 7; design note section 7.5 tests 1 and 2)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesGrowObstacle
%   % * Renamed from script_test_fcn_VD_maneuverGrowObstacle (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesGrowObstacle
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: the 10 in cube, grown by the 2013 Prius (D043)
figNum = 10001;
titleString = sprintf('DEMO case: cube grown by the Prius');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
halfCube = 0.254/2;
cubeCorners = halfCube*[-1 -1; 1 -1; 1 1; -1 1] + [30 0];
[grownBox, growth] = fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, VehicleParameters=vehicleParameters, FigNum=figNum);

% Check variable types
assert(isnumeric(grownBox));
assert(isstruct(growth));

% Check variable sizes
assert(isequal(size(grownBox), [1 4]));

% Check variable values
fprintf(1,'   grown: %.3f m along (x %.1f), %.3f m across (x %.1f)\n', ...
	grownBox(2)-grownBox(1), (grownBox(2)-grownBox(1))/0.254, grownBox(4)-grownBox(3), (grownBox(4)-grownBox(3))/0.254);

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

%% TEST case: hand calculation (design note 7.3 and 7.5 test 2)
figNum = 20001;
titleString = sprintf('TEST case: hand calculation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Prius: width 1.745; a = 2.700 - 1.630 = 1.070; CG to front bumper
% 1.070 + 0.924 = 1.994; CG to rear bumper 1.630 + 0.856 = 2.486.
% Cube 30 m ahead, 0.254 m: x from 29.873 to 30.127, y from -0.127 to 0.127.
%   grown x: 29.873 - 1.994 = 27.879 to 30.127 + 2.486 = 32.613 (4.734 m)
%   grown y: -0.127 - 0.8725 = -0.9995 to 0.9995 (1.999 m)
assert(abs(growth.Width - 1.745) < 1E-12);
assert(abs(growth.CGToFrontBumper - 1.994) < 1E-12);
assert(abs(growth.CGToRearBumper - 2.486) < 1E-12);
assert(max(abs(grownBox - [27.879 32.613 -0.9995 0.9995])) < 1E-12);
% Off center by (b + rear overhang) - (a + front overhang) = 0.492 m in all, 0.246 m for the middle
assert(abs((grownBox(1)+grownBox(2))/2 - 30 - 0.246) < 1E-12);
% The defaults are the same Prius
assert(max(abs(fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners) - grownBox)) < 1E-12);

%% TEST case: the grown box against an exact check of the vehicle's box (7.5 test 1)
figNum = 20002;
titleString = sprintf('TEST case: grown box vs exact box check');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% For each maneuver: the exact answer turns the vehicle's box with its
% heading at every time and checks it against the cube (separating axes).
% The grown box keeps the starting heading (D042). Count disagreements.
for speed = [55*0.44704 6]
	capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed);
	times = (0:0.01:min(3, 40/speed))';
	envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=41));
	for lateralOffset = [0 1.5 3]
		cubeHere = halfCube*[-1 -1; 1 -1; 1 1; -1 1] + [0.6*speed*times(end) lateralOffset];
		grownHere = fcn_VD_maneuverEnvelopesGrowObstacle(cubeHere, VehicleParameters=vehicleParameters);
		flagBlockedGrown = fcn_VD_maneuverEnvelopesBlocked(envelope, grownHere);
		flagBlockedExact = fcn_INTERNAL_exactBlocked(envelope, cubeHere, growth);
		% Two kinds of disagreement: "too careful" (grown blocks, exact is
		% clear) costs options; "too bold" (grown clear, exact blocks) would
		% miss a collision, so it is the one to watch.
		numberTooCareful = sum(flagBlockedGrown & ~flagBlockedExact);
		numberTooBold = sum(~flagBlockedGrown & flagBlockedExact);
		fprintf(1,'   %5.2f m/s, cube %.1f m to the side: blocked %2d (grown) vs %2d (exact) of 41; too careful %d, too bold %d\n', ...
			speed, lateralOffset, sum(flagBlockedGrown), sum(flagBlockedExact), numberTooCareful, numberTooBold);
		% The straight maneuver always agrees
		assert(flagBlockedGrown(21)==flagBlockedExact(21));
	end
end

%% TEST case: a box turned in the vehicle frame is replaced by its bounding box
figNum = 20003;
titleString = sprintf('TEST case: turned box');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

turnedCube = fcn_VD_maneuverEnvelopesTransform(halfCube*[-1 -1; 1 -1; 1 1; -1 1], [30 0 pi/4]);
grownTurned = fcn_VD_maneuverEnvelopesGrowObstacle(turnedCube, Width=2, CGToFrontBumper=1, CGToRearBumper=3);
halfDiagonal = halfCube*sqrt(2);
assert(max(abs(grownTurned - [30-halfDiagonal-1, 30+halfDiagonal+3, -halfDiagonal-1, halfDiagonal+1])) < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesGrowObstacle([1 2 3]); ...
	@() fcn_VD_maneuverEnvelopesGrowObstacle([1 nan]); ...
	@() fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, VehicleParameters=struct('a',1)); ...
	@() fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, Width=-1)};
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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

assert(max(abs(fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, FigNum=[]) - grownBox)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

assert(max(abs(fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, FigNum=-1) - grownBox)) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, FigNum=-1);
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
	% A negative width
	fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, Width=-1);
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

%% fcn_INTERNAL_exactBlocked
function flagBlocked = fcn_INTERNAL_exactBlocked(envelope, obstacleCorners, growth)
% The exact check: the vehicle's box, turned with its heading at every
% time, against the obstacle (a convex polygon), by the separating-axis
% test: two convex shapes miss each other if and only if, along one of
% their edge normals, their shadows do not overlap.
[Ntimes, ~, Nmaneuvers] = size(envelope.Poses);
flagBlocked = false(1, Nmaneuvers);
obstacleNormals = fcn_INTERNAL_edgeNormals(obstacleCorners);
for ith_maneuver = 1:Nmaneuvers
	for ith_time = 1:Ntimes
		pose = envelope.Poses(ith_time,:,ith_maneuver);
		vehicleCorners = fcn_VD_maneuverEnvelopesTransform([growth.CGToFrontBumper -growth.Width/2; growth.CGToFrontBumper growth.Width/2; ...
			-growth.CGToRearBumper growth.Width/2; -growth.CGToRearBumper -growth.Width/2], pose, FigNum=-1);
		allNormals = [obstacleNormals; fcn_INTERNAL_edgeNormals(vehicleCorners)];
		shadowA = obstacleCorners*allNormals';
		shadowB = vehicleCorners*allNormals';
		flagSeparated = any(max(shadowA,[],1) < min(shadowB,[],1) | max(shadowB,[],1) < min(shadowA,[],1));
		if ~flagSeparated
			flagBlocked(ith_maneuver) = true;
			break;
		end
	end
end
end % Ends fcn_INTERNAL_exactBlocked

%% fcn_INTERNAL_edgeNormals
function normals = fcn_INTERNAL_edgeNormals(corners)
% One normal per edge of a closed polygon (corners in order, not repeated)
edges = circshift(corners, -1, 1) - corners;
normals = [-edges(:,2) edges(:,1)];
end % Ends fcn_INTERNAL_edgeNormals
