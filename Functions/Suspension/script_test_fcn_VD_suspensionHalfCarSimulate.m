% script_test_fcn_VD_suspensionHalfCarSimulate.m
% tests fcn_VD_suspensionHalfCarSimulate.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarSimulate
%   % * First write (W191)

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

%% DEMO case: a car that rolls, set up by hand: the right wheel over a bump
figNum = 10001;
titleString = sprintf('DEMO case: a car that rolls, set up by hand: the right wheel over a bump');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road: [station, height under the left wheel, height under the right one]
road = fcn_VD_suspensionRoadAlongLine([0 0 0; 3 0 0; 3.5 0 0.05; 4 0 0; 50 0 0], [0.76 -0.76]);

% 2. Where the wheels are at time 0: [station transverse], m; left is positive
wheelOffsets = [0 0.76; 0 -0.76];

% 3. The car: springs, dampers, wheels and tires, and the body on them
corners = fcn_VD_fillSuspensionCorners([306; 306]);
body = struct('Mass', 612, 'Inertia', 155, 'Arms', [0.76; -0.76]);

% 4. The times to give results at, in s
times = (0:0.005:2)';

% The call, exactly as you would type it (10 is the speed, in m/s; the road the
% tires feel is the road as it is):
[states, results] = fcn_VD_suspensionHalfCarSimulate(road, road, wheelOffsets, 10, times, corners, body);

axesHandle = axes(figHandle);
plot(axesHandle, times, 100*results.BodyHeights, '-', 'LineWidth', 2);
grid(axesHandle, 'on');
xlabel(axesHandle, 'Time [s]');
ylabel(axesHandle, 'Body above each wheel [cm]');
legend(axesHandle, {'left', 'right'});
title(axesHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(states), [numel(times) 8]) && max(results.BodyHeights(:,2)) > 0.01);
assert(~isfield(results, 'AntiRollForces'));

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

%% TEST case: the results fit the states and the derivatives
figNum = 20001;
titleString = sprintf('TEST case: the results fit the states and the derivatives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

body.AntiRollStiffness = 9000;
[states, results] = fcn_VD_suspensionHalfCarSimulate(road, road, wheelOffsets, 10, times, corners, body);
for ith_time = [1 63 75 90 200]
	positions = [10*times(ith_time)*[1; 1], wheelOffsets(:,2)];
	[heights, rates] = fcn_VD_suspensionRoadMotion(road, positions, [10 0]);
	[~, forces] = fcn_VD_suspensionHalfCarDerivatives(states(ith_time,:)', heights, rates, corners, body);
	assert(max(abs(results.RoadHeights(ith_time,:)' - heights)) < 1E-12);
	assert(max(abs(results.SuspensionForces(ith_time,:)' - forces.SuspensionForces)) < 1E-9);
	assert(max(abs(results.AntiRollForces(ith_time,:)' - forces.AntiRollForces)) < 1E-9);
	assert(max(abs(results.TireForces(ith_time,:)' - forces.TireForces)) < 1E-9);
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20002;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{road, road, [0 0], 10, times, corners, body}, 'wheelOffsets'; ...
	{road, road, wheelOffsets, 0, times, corners, body}, 'speed'; ...
	{road, road, wheelOffsets, 10, times', corners, body}, 'times'; ...
	{road, road, wheelOffsets, 10, times, corners, body, 'InternalStep', 0}, 'internalStep'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionHalfCarSimulate(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionHalfCarSimulate:' badCalls{ith_call,2}]), ...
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

fastStates = fcn_VD_suspensionHalfCarSimulate(road, road, wheelOffsets, 10, times, corners, body, FigNum=-1);
assert(isequal(fastStates, states));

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

	%% Fails because the car must drive forward
	fcn_VD_suspensionHalfCarSimulate(road, road, wheelOffsets, -10, times, corners, body);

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
