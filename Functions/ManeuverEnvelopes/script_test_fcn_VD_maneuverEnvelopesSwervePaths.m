% script_test_fcn_VD_maneuverEnvelopesSwervePaths.m
% tests fcn_VD_maneuverEnvelopesSwervePaths.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSwervePaths
%   % * First write (W159, D299, D300)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesSwervePaths
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: the swerves on a left curve of 250 m
figNum = 10001;
titleString = sprintf('DEMO case: on a 250 m curve');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);   % one speed, m/s
fprintf(1,'Making a table of swerves (about 30 s)...\n');
swerveTable = fcn_VD_maneuverEnvelopesSwerveTable(capability, vehicleParameters);
swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/250, FigNum=figNum);   % 1/250: a left curve of 250 m radius

% Check variable types
assert(isstruct(swerves));

% Check variable sizes
assert(isequal(size(swerves.Offsets), [71 12 5]));
assert(isequal(size(swerves.Distances), [71 12 5]));

% Check variable values
assert(1/250==swerves.Curvature);
assert(swerves.HoldingSteering > 0);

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

%% TEST case: looked up against simulated, halfway between the stored turns
figNum = 20001;
titleString = sprintf('TEST case: looked up against st5dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

middles = swerveTable.HoldingSteering(1:end-1) + diff(swerveTable.HoldingSteering)/2;    % the worst places
testCurvatures = sign(middles).*interp1(swerveTable.CurveSteering, swerveTable.CurveCurvatures, abs(middles));
largestError = 0;
for ith_curve = 1:numel(testCurvatures)
	curvature = testCurvatures(ith_curve);
	steadyTurn = fcn_VD_maneuverEnvelopesSteadyTurn(vehicleParameters, capability.Speed, curvature);
	swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, curvature);
	for ith_period = [2 5 9 12]
		period = swerves.Periods(ith_period);
		[distances, offsets] = fcn_INTERNAL_simulate(steadyTurn, swerves.FullAmplitudes(ith_period), period, curvature, vehicleParameters);
		instants = min(swerveTable.PeriodShares*period + swerveTable.TimesAfter, period + 1);
		times = 0.01*(0:numel(distances)-1)';
		errors = hypot(interp1(times, distances, instants) - swerves.Distances(:,ith_period,end), interp1(times, offsets, instants) - swerves.Offsets(:,ith_period,end));
		largestError = max(largestError, max(errors));
	end
end
fprintf(1,'   largest position error: %.3f m\n', largestError);
assert(largestError < 0.25);

%% TEST case: a stored turn comes back unchanged
figNum = 20002;
titleString = sprintf('TEST case: a stored turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, swerveTable.Curvatures(7));
stored = reshape(swerveTable.Paths(:,2,:,:,7), 71, 12, 5);
largestChange = max(abs(swerves.Offsets - stored), [], 'all');
fprintf(1,'   a stored turn, looked up: %.4f m off (the steering that holds it is interpolated)\n', largestChange);
assert(largestChange < 0.01);

%% TEST case: outside the table, and bad inputs
figNum = 20003;
titleString = sprintf('TEST case: outside the table, and bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

tightest = swerveTable.Curvatures(end);
badCalls = { ...
	@() fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1.01*tightest), 'outsideTable'; ...
	@() fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, -1.01*tightest, FigNum=-1), 'outsideTable'; ...
	@() fcn_VD_maneuverEnvelopesSwervePaths(struct('a',1), 0), 'badTable'; ...
	@() fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, [0 0]), 'badCurvature'};
for ith_call = 1:size(badCalls,1)
	errorFound = '';
	try
		badCalls{ith_call,1}();
	catch thisError
		errorFound = thisError.identifier;
	end
	assert(endsWith(errorFound, badCalls{ith_call,2}), 'Bad call %d gave "%s".', ith_call, errorFound);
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

swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/250, FigNum=[]);
assert(1/250==swerves.Curvature);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

fastSwerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/250, FigNum=-1);
assert(isequal(fastSwerves, swerves));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
	% A turn tighter than the table holds
	fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/20);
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

%% fcn_INTERNAL_simulate
function [distances, offsets] = fcn_INTERNAL_simulate(steadyTurn, amplitude, period, curvature, vehicleParameters)
% One swerve with st5dof, laid out along the car's own lane line: a circle
% through the start, whose center is found from the direction of motion
times = (0:0.01:period+1)';
steering = steadyTurn.Steering + amplitude*sin(2*pi*times/period).*(times < period);
states = fcn_VD_st5dofRK4(steadyTurn.InitialStates, 0.01, [0 times(end)], ...
	[times steering repmat([steadyTurn.FrontTorque 0], numel(times), 1)], vehicleParameters, FrictionCoefficient=0.75);
direction = atan2(states(1,2), states(1,1));
center = [-sin(direction) cos(direction)]/curvature;
fromCenter = states(:,6:7) - center;
angles = unwrap(atan2(fromCenter(:,2), fromCenter(:,1)));
distances = (angles - angles(1))/curvature;
offsets = 1/curvature - sign(curvature)*vecnorm(fromCenter, 2, 2);
end % Ends fcn_INTERNAL_simulate
