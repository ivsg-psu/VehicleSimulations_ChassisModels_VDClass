% script_test_fcn_VD_maneuverEnvelopesPointOfNoReturn.m
% tests fcn_VD_maneuverEnvelopesPointOfNoReturn.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverPointOfNoReturn
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverPointOfNoReturn
%   % * First write (W040 step 7; design note section 7.5 test 3)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPointOfNoReturn
%   % * Renamed from script_test_fcn_VD_maneuverPointOfNoReturn (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPointOfNoReturn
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

%% DEMO case: Prius at 55 mph, straight at the 10 in cube 80 m ahead
figNum = 10001;
titleString = sprintf('DEMO case: 55 mph, cube ahead');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speed55 = 55*0.44704;
mu = 0.75;
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed55, FrictionCoefficient=mu);
times = (0:0.01:3)';
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=41));
pathSpacing = 0.05;
pathX = (0:pathSpacing:79)';
pathPoses = [pathX zeros(size(pathX)) zeros(size(pathX))];
cubeCorners = 0.127*[-1 -1; 1 -1; 1 1; -1 1] + [80 0];
noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners, FrictionCoefficient=mu, ...
	VehicleParameters=vehicleParameters, FigNum=figNum);

% Check variable types
assert(isstruct(noReturn));

% Check variable sizes
assert(isequal(size(noReturn.FlagEitherSafe), [numel(pathX) 1]));

% Check variable values
fprintf(1,'   points of no return (station, m): braking %.2f, steering %.2f, either %.2f; stopping distance %.2f m\n', ...
	noReturn.StationBraking, noReturn.StationSteering, noReturn.StationEither, noReturn.StoppingDistance);
assert(noReturn.FlagEitherSafe(1));
assert(~noReturn.FlagEitherSafe(end));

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

%% TEST case: braking only, straight line, equals the textbook (design note 7.5 test 3)
figNum = 20001;
titleString = sprintf('TEST case: braking by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The last safe CG position is the cube's near face, less the CG to front
% bumper distance, less U^2/(2 mu g):
%   (80 - 0.127) - 1.994 - 24.5872^2/(2*0.75*9.81) = 77.879 - 41.0830 = 36.796 m
expectedStation = (80 - 0.127) - 1.994 - speed55^2/(2*mu*9.81);
assert(abs(noReturn.StoppingDistance - speed55^2/(2*mu*9.81)) < 1E-12);
assert(noReturn.StationBraking > expectedStation && noReturn.StationBraking <= expectedStation + pathSpacing + 1E-9);

%% TEST case: at speed steering saves you later than braking; at low speed the reverse
figNum = 20002;
titleString = sprintf('TEST case: which comes last');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(noReturn.StationSteering > noReturn.StationBraking);
assert(abs(noReturn.StationEither - max(noReturn.StationSteering, noReturn.StationBraking)) < 1E-12);

capabilitySlow = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 6, FrictionCoefficient=mu);
envelopeSlow = fcn_VD_maneuverEnvelopesSimulate(capabilitySlow, times, fcn_VD_maneuverEnvelopesPrimitives(capabilitySlow, times, NumberOfPrimitives=41));
noReturnSlow = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelopeSlow, pathPoses, cubeCorners, FrictionCoefficient=mu, VehicleParameters=vehicleParameters);
fprintf(1,'   at 6 m/s: braking %.2f m, steering %.2f m\n', noReturnSlow.StationBraking, noReturnSlow.StationSteering);
assert(noReturnSlow.StationBraking > noReturnSlow.StationSteering);

%% TEST case: braking agrees with fcn_VD_computePredictiveSafetySpeedProfile on a straight path
figNum = 20003;
titleString = sprintf('TEST case: same as the predictive speed planner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 1 m before the braking point of no return the planner can stop; 1 m after, it cannot.
grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, VehicleParameters=vehicleParameters);
grownOutline = grownBox([1 2 2 1 1; 3 3 4 4 3])';
plannerSettings = struct('U_posted', speed55, 'U_initial', speed55, 'U_terminal', speed55, 'lambda', 1, 'g', 9.81);
for offsetMeters = [-1 1]
	startX = noReturn.StationBraking + offsetMeters;
	predictedPath = [(startX:0.5:95)' zeros(numel(startX:0.5:95),1)];
	[~, ~, ~, sCollision, ~, ~, speedProfileData] = fcn_VD_computePredictiveSafetySpeedProfile( ...
		predictedPath, grownOutline, mu, plannerSettings, 0.05, []);
	fprintf(1,'   start %+.0f m: collision station %.3f m (expected %.3f), stopping feasible %d\n', ...
		offsetMeters, sCollision, grownBox(1) - startX, speedProfileData.is_stopping_feasible);
	assert(abs(sCollision - (grownBox(1) - startX)) < 0.1);
	assert(speedProfileData.is_stopping_feasible == (offsetMeters < 0));
end

%% TEST case: an obstacle off to the side never forces a stop
figNum = 20004;
titleString = sprintf('TEST case: obstacle beside the lane');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

noReturnSide = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners + [0 5], FrictionCoefficient=mu);
assert(all(noReturnSide.FlagBrakingSafe) && all(noReturnSide.FlagEitherSafe));
assert(isnan(noReturnSide.IndexEither) && isnan(noReturnSide.StationEither));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesPointOfNoReturn(struct('a',1), pathPoses, cubeCorners); ...
	@() fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses(:,1:2), cubeCorners); ...
	@() fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners(:,1)); ...
	@() fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners, FrictionCoefficient=0)};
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

shortPath = pathPoses(1:20:end,:);

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

noReturnShort = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, shortPath, cubeCorners, FigNum=[]);
assert(~noReturnShort.FlagEitherSafe(end));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

noReturnShort = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, shortPath, cubeCorners, FigNum=-1);
assert(~noReturnShort.FlagEitherSafe(end));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 5;
tic;
for ith_test = 1:Niterations
	noReturnShort = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, shortPath, cubeCorners, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	noReturnShort = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, shortPath, cubeCorners, FigNum=-1);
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
	% Zero friction
	fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, cubeCorners, FrictionCoefficient=0);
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
