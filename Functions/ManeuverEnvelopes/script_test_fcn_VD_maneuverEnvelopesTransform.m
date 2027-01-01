% script_test_fcn_VD_maneuverEnvelopesTransform.m
% tests fcn_VD_maneuverEnvelopesTransform.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverTransform
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverTransform
%   % * First write (W040 step 6)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesTransform
%   % * Renamed from script_test_fcn_VD_maneuverTransform (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesTransform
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

%% DEMO case: a box in the world, seen from a vehicle heading north
figNum = 10001;
titleString = sprintf('DEMO case: world to vehicle');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

corners = [10 -1; 12 -1; 12 1; 10 1; 10 -1];
inVehicleFrame = fcn_VD_maneuverEnvelopesTransform(corners, [5 0 pi/2], Direction="worldToVehicle", FigNum=figNum);

% Check variable types
assert(isnumeric(inVehicleFrame));

% Check variable sizes
assert(isequal(size(inVehicleFrame), size(corners)));

% Check variable values: the vehicle at (5,0) facing +Y sees the corner
% (10,-1) 1 m behind it and 5 m to its right: x = -1, y = -5
assert(max(abs(inVehicleFrame(1,:) - [-1 -5])) < 1E-12);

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

%% TEST case: world -> vehicle -> world comes back (design note 5.3)
figNum = 20001;
titleString = sprintf('TEST case: round trip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

randomStream = RandStream('mt19937ar', 'Seed', 20001);
worldPoses = [200*rand(randomStream, 1000, 2) - 100, 2*pi*rand(randomStream, 1000, 1)];
for vehiclePose = [0 0 0; 12 -7 1.3; -50 40 -2.9]'
	inVehicle = fcn_VD_maneuverEnvelopesTransform(worldPoses, vehiclePose', Direction="worldToVehicle");
	backAgain = fcn_VD_maneuverEnvelopesTransform(inVehicle, vehiclePose');
	assert(max(abs(backAgain - worldPoses), [], 'all') < 1E-12);
end

%% TEST case: same as fcn_VD_createTransformMatrix (4 x 4 homogeneous)
figNum = 20002;
titleString = sprintf('TEST case: same as the homogeneous transform');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehiclePose = [12 -7 1.3];
transformMatrix = fcn_VD_createTransformMatrix([0 0 vehiclePose(3)], [vehiclePose(1:2) 0], -1);
vehiclePoints = worldPoses(1:20,1:2);
homogeneous = transformMatrix*[vehiclePoints'; zeros(1,20); ones(1,20)];
inWorld = fcn_VD_maneuverEnvelopesTransform(vehiclePoints, vehiclePose);
assert(max(abs(homogeneous(1:2,:)' - inWorld), [], 'all') < 1E-12);

%% TEST case: by hand, and NaN rows stay NaN
figNum = 20003;
titleString = sprintf('TEST case: by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Vehicle at (5, 0) facing +Y: 1 m ahead is (5, 1); its heading 0 is pi/2 in the world
inWorld = fcn_VD_maneuverEnvelopesTransform([1 0 0; nan nan nan], [5 0 pi/2]);
assert(max(abs(inWorld(1,:) - [5 1 pi/2])) < 1E-12);
assert(all(isnan(inWorld(2,:))));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesTransform([1 2 3 4], [0 0 0]); ...
	@() fcn_VD_maneuverEnvelopesTransform([1 2], [0 0]); ...
	@() fcn_VD_maneuverEnvelopesTransform([1 2], [0 0 0], Direction="sideways")};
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

inWorld = fcn_VD_maneuverEnvelopesTransform([1 0], [5 0 pi/2], FigNum=[]);
assert(max(abs(inWorld - [5 1])) < 1E-12);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

inWorld = fcn_VD_maneuverEnvelopesTransform([1 0], [5 0 pi/2], FigNum=-1);
assert(max(abs(inWorld - [5 1])) < 1E-12);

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
	inWorld = fcn_VD_maneuverEnvelopesTransform(worldPoses, [5 0 pi/2], FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	inWorld = fcn_VD_maneuverEnvelopesTransform(worldPoses, [5 0 pi/2], FigNum=-1);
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
	% Points with 4 columns
	fcn_VD_maneuverEnvelopesTransform([1 2 3 4], [0 0 0]);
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
