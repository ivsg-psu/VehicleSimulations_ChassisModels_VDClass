% script_test_fcn_VD_suspensionQuarterCarAirborne.m
% tests fcn_VD_suspensionQuarterCarAirborne.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarAirborne
%   % * First write (W183)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarAirborne
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu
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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a road rough enough to throw the car into the air
figNum = 10001;
titleString = sprintf('DEMO case: a road rough enough to throw the car into the air');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road's height under the tire, and its rate of change, at time t:
%    up and down 15 cm, 1.5 times a second
roadMotion = @(t) deal(0.15*sin(3*pi*t), 0.15*3*pi*cos(3*pi*t));

% 2. The times to give results at, in s
times = (0:0.01:5)';

% The call, exactly as you would type it. The quarter-car is the default
% one, and its suspension travels 11 cm each way
[bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roadMotion, times, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(bodyStates), [numel(times) 2]) && isequal(size(results.TireStates), [numel(times) 2]));
assert(any(results.IsAirborne) && ~all(results.IsAirborne(2:end)));
assert(numel(findobj(figHandle,'Type','axes')) == 2);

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

%% TEST case: on a flat road nothing moves
figNum = 20001;
titleString = sprintf('TEST case: on a flat road nothing moves');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flatRoad = @(t) deal(zeros(size(t)), zeros(size(t)));
[bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(flatRoad, (0:0.01:1)');
assert(all(bodyStates == 0, 'all') && all(results.TireStates == 0, 'all'));
assert(~any(results.IsAirborne) && all(results.StopSides == 0));

%% TEST case: on a gentle road it moves as fcn_VD_suspensionQuarterCarRigidTire does
figNum = 20002;
titleString = sprintf('TEST case: on a gentle road it moves as fcn_VD_suspensionQuarterCarRigidTire does');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

times = (0:0.01:4)';
gentleRoad = @(t) deal(0.02*sin(9*t) + 0.01*sin(14*t), 0.18*cos(9*t) + 0.14*cos(14*t));
[bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(gentleRoad, times);
rigidStates = fcn_VD_suspensionQuarterCarRigidTire(gentleRoad, times);
assert(~any(results.IsAirborne));
assert(max(abs(bodyStates(:,1) - rigidStates(:,1))) < 5E-5);      % m, two different ways of solving

%% TEST case: the tire leaves the road when fcn_VD_suspensionQuarterCarRigidTire says the road would have to pull
figNum = 20003;
titleString = sprintf('TEST case: the tire leaves the road when fcn_VD_suspensionQuarterCarRigidTire says the road would have to pull');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

times = (0:0.001:4)';
roughRoad = @(t) deal(0.15*sin(3*pi*t), 0.15*3*pi*cos(3*pi*t));
[~, results] = fcn_VD_suspensionQuarterCarAirborne(roughRoad, times, TravelLimits=[-1 1]);
[~, rigidResults] = fcn_VD_suspensionQuarterCarRigidTire(roughRoad, times);
assert(abs(find(results.IsAirborne, 1) - find(rigidResults.IsLiftOff, 1)) <= 2);     % within 2 ms

%% TEST case: in the air, body and tire together fall at exactly g, whatever the spring and the stops do between them
figNum = 20004;
titleString = sprintf('TEST case: in the air, body and tire together fall at exactly g, whatever the spring and the stops do between them');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A short longest stop, so the suspension hits it in the air (the default,
% 11 cm, is about where the spring is slack: it gets there only slowly)
[bodyStates, results] = fcn_VD_suspensionQuarterCarAirborne(roughRoad, times, TravelLimits=[-0.11 0.06]);
centerHeights = (306*bodyStates(:,1) + 39*results.TireStates(:,1))/345;
centerRates = (306*bodyStates(:,2) + 39*results.TireStates(:,2))/345;
flightStarts = find(diff([false; results.IsAirborne]) == 1);
flightEnds = find(diff([results.IsAirborne; false]) == -1);
[flightSteps, longestFlight] = max(flightEnds - flightStarts);
thisFlight = flightStarts(longestFlight):flightEnds(longestFlight);
flightTimes = times(thisFlight) - times(thisFlight(1));
assert(flightSteps > 150);                                                 % more than 0.15 s in the air
assert(any(results.StopSides(thisFlight) == 1));                           % and the suspension reaches its longest stop there
assert(max(abs(centerRates(thisFlight) - (centerRates(thisFlight(1)) - 9.81*flightTimes))) < 1E-9);
fallHeights = centerHeights(thisFlight(1)) + centerRates(thisFlight(1))*flightTimes - 9.81/2*flightTimes.^2;
assert(max(abs(centerHeights(thisFlight) - fallHeights)) < 2E-3);          % m, over a fall of decimeters

%% TEST case: the spring stays between the stops, and the tire never goes into the road
figNum = 20005;
titleString = sprintf('TEST case: the spring stays between the stops, and the tire never goes into the road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for travelLimits = [-0.06 -0.05 -0.08; 0.06 0.10 0.04]
	[~, results] = fcn_VD_suspensionQuarterCarAirborne(roughRoad, times, TravelLimits=travelLimits');
	assert(min(results.SpringElongations) >= travelLimits(1) - 1E-9 && max(results.SpringElongations) <= travelLimits(2) + 1E-9);
	assert(any(results.StopSides == -1) && any(results.StopSides == 1));   % both stops are used
	assert(min(results.Clearances) >= 0);
	assert(all(results.Clearances(~results.IsAirborne) == 0));
end

%% TEST case: halving the internal step hardly changes the answer
figNum = 20006;
titleString = sprintf('TEST case: halving the internal step hardly changes the answer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[coarseStates, coarseResults] = fcn_VD_suspensionQuarterCarAirborne(roughRoad, times);
[fineStates, fineResults] = fcn_VD_suspensionQuarterCarAirborne(roughRoad, times, InternalStep=5E-5);
assert(max(abs(coarseStates(:,1) - fineStates(:,1))) < 3E-3);              % m, landings and stops included
assert(max(abs(coarseResults.Clearances - fineResults.Clearances)) < 3E-3);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20007;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodTimes = (0:0.1:1)';
badCalls = { ...
	{[0 1], goodTimes}, 'roadMotion'; ...
	{flatRoad, goodTimes'}, 'times'; ...
	{flatRoad, goodTimes, 'Mass', 0}, 'mass'; ...
	{flatRoad, goodTimes, 'NaturalFrequency', -1}, 'naturalFrequency'; ...
	{flatRoad, goodTimes, 'DampingRatio', -0.1}, 'dampingRatio'; ...
	{flatRoad, goodTimes, 'TireMass', 0}, 'tireMass'; ...
	{flatRoad, goodTimes, 'TravelLimits', [0.11 -0.11]}, 'travelLimits'; ...
	{flatRoad, goodTimes, 'TravelLimits', 0.11}, 'travelLimits'; ...
	{flatRoad, goodTimes, 'InternalStep', 0}, 'internalStep'; ...
	{flatRoad, goodTimes, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionQuarterCarAirborne(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionQuarterCarAirborne:' badCalls{ith_call,2}]), ...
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

fastStates = fcn_VD_suspensionQuarterCarAirborne(roughRoad, goodTimes, FigNum=-1);
assert(isequal(fastStates, fcn_VD_suspensionQuarterCarAirborne(roughRoad, goodTimes)));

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

	%% Fails because the travel limits are the wrong way around
	fcn_VD_suspensionQuarterCarAirborne(@(t) deal(0*t, 0*t), (0:0.1:1)', TravelLimits=[0.11 -0.11]);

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
