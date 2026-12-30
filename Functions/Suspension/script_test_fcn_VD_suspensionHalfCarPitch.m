% script_test_fcn_VD_suspensionHalfCarPitch.m
% tests fcn_VD_suspensionHalfCarPitch.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarPitch
%   % * First write (W190)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarPitch
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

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

%% DEMO case: both wheels over a speed bump at 10 m/s
figNum = 10001;
titleString = sprintf('DEMO case: both wheels over a speed bump at 10 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road: a bump 1 m long and 8 cm high, from its corners [station height]
bumpStations = (0:0.025:1)';
road = [0 0; 3 + bumpStations, 0.04*(1 - cos(2*pi*bumpStations)); 60 0];

% 2. The times to give results at, in s
times = (0:0.005:3)';

% The call, exactly as you would type it (10 is the speed, in m/s):
[states, results] = fcn_VD_suspensionHalfCarPitch(road, 10, times, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(states), [numel(times) 8]) && isequal(size(results.TireForces), [numel(times) 2]));
[~, frontHighest] = max(states(:,5));
[~, rearHighest] = max(states(:,7));
assert(abs(times(rearHighest) - times(frontHighest) - 2.7/10) < 0.03);      % the rear wheel follows a wheelbase later
assert(min(states(:,3)) < -0.01 && max(states(:,3)) > 0.01);                % nose up, then nose down
assert(numel(findobj(figHandle,'Type','axes')) == 3);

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
simulate = @fcn_VD_suspensionHalfCarPitch;

%% TEST case: on a level road nothing moves, and the tires carry the car's weight, more in front
figNum = 20001;
titleString = sprintf('TEST case: on a level road nothing moves, and the tires carry the car''s weight, more in front');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[states, results] = simulate([0 0; 100 0], 20, (0:0.01:0.5)');
assert(max(abs(states), [], 'all') < 1E-10);
assert(max(abs(sum(results.TireForces, 2) - (612 + 78)*9.81)) < 1E-6);
assert(max(abs(results.TireForces(:,1) - (612*1.63/2.7 + 39)*9.81)) < 1E-6);

%% TEST case: with inertia m*a*b, each end moves exactly as a quarter-car, the rear one a wheelbase later
figNum = 20002;
titleString = sprintf('TEST case: with inertia m*a*b, each end moves exactly as a quarter-car, the rear one a wheelbase later');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A wheelbase of 2.7 m at 10 m/s: 0.27 s
times = (0:0.001:2.5)';
[~, results] = simulate(road, 10, times, PitchInertia=612*1.07*1.63);
frontQuarter = fcn_VD_suspensionQuarterCarFlexibleTire(road, 10, times, Mass=612*1.63/2.7, TireShape="envelope");
rearQuarter = fcn_VD_suspensionQuarterCarFlexibleTire(road, 10, times - 0.27, Mass=612*1.07/2.7, TireShape="envelope");
assert(max(abs(results.BodyHeights(:,1) - frontQuarter(:,1))) < 1E-9);
% Not to rounding in the rear: there speed*t - 2.7 and speed*(t - 0.27) may fall
% on two sides of a corner of the road, where its slope changes
rearGap = max(abs(results.BodyHeights(:,2) - rearQuarter(:,1)));
fprintf(1,'   rear of the body against its quarter-car: %.1e m\n', rearGap);
assert(rearGap < 1E-6);
% With twice that inertia, the rear of the body moves with the front before
% its own wheel has met the bump; with 0.7 times, the other way
beforeRear = times < (3 - 0.3 + 2.7)/10;
[~, largeResults] = simulate(road, 10, times, PitchInertia=2*612*1.07*1.63);
[~, smallResults] = simulate(road, 10, times, PitchInertia=0.7*612*1.07*1.63);
assert(max(abs(results.BodyHeights(beforeRear,2))) < 1E-9);
assert(max(largeResults.BodyHeights(beforeRear,2)) > 0.003);
assert(min(smallResults.BodyHeights(beforeRear,2)) < -0.003);

%% TEST case: on waves it follows the exact steady solution of the linear equations
figNum = 20003;
titleString = sprintf('TEST case: on waves it follows the exact steady solution of the linear equations');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The linear equations x' = A*x + B*u + D*uDot, with u the road under both
% wheels, have for u = imag(U*exp(i*w*t)) the steady solution
% x = imag((i*w*I - A)\(B + i*w*D)*U*exp(i*w*t)). The rear wheel meets each wave
% later, by the angle 2*pi*wheelbase/wavelength
[~, results] = simulate(road, 10, (0:0.01:0.1)');
corners = results.Corners; body = results.Body;
fromRates = @(x, u, uDot) fcn_VD_suspensionHalfCarDerivatives(x, u, uDot, corners, body);
% The equations are linear while the tires touch, so a unit step gives a column
smallStep = 1E-4;
atRest = fromRates(zeros(8,1), [0;0], [0;0]);
A = zeros(8); B = zeros(8,2); D = zeros(8,2);
for ith_state = 1:8
	A(:,ith_state) = (fromRates(smallStep*((1:8)' == ith_state), [0;0], [0;0]) - atRest)/smallStep;
end
for ith_wheel = 1:2
	B(:,ith_wheel) = (fromRates(zeros(8,1), smallStep*((1:2)' == ith_wheel), [0;0]) - atRest)/smallStep;
	D(:,ith_wheel) = (fromRates(zeros(8,1), [0;0], smallStep*((1:2)' == ith_wheel)) - atRest)/smallStep;
end
frequency = 1.5;                                              % Hz, of the waves under a wheel
waveHeight = 0.01;                                            % m
heaveAndPitch = zeros(4,2);
wavesPerWheelbase = [1 1.5 2 2.5];
for ith_case = 1:4
	waveLength = 2.7/wavesPerWheelbase(ith_case);
	waveSpeed = frequency*waveLength;
	stations = (0:waveLength/200:waveSpeed*8 + 5)';
	waveRoad = [stations, waveHeight*sin(2*pi*stations/waveLength)];
	times = (0:0.01:8)';
	states = simulate(waveRoad, waveSpeed, times, TireShape="point");
	rate = 2*pi*frequency;
	U = waveHeight*[1; exp(-2i*pi*wavesPerWheelbase(ith_case))];
	X = (1i*rate*eye(8) - A)\((B + 1i*rate*D)*U);
	exact = imag(X.*exp(1i*rate*times'))';
	isSettled = times > 6;
	assert(max(abs(states(isSettled,[1 3 5 7]) - exact(isSettled,[1 3 5 7])), [], 'all') < 2E-5);
	heaveAndPitch(ith_case,:) = abs(X([1 3]))';
end
% Whole waves between the wheels lift the car most, half ones rock it most; and
% it repeats: 2 waves act as 1, and 2.5 as 1.5
assert(max(abs(heaveAndPitch(3,:) - heaveAndPitch(1,:))) < 1E-10 && max(abs(heaveAndPitch(4,:) - heaveAndPitch(2,:))) < 1E-10);
assert(heaveAndPitch(1,1) > 3*heaveAndPitch(2,1) && heaveAndPitch(2,2) > 3*heaveAndPitch(1,2));

%% TEST case: a short step is short enough, also when a wheel leaves the road and the stops are hit
figNum = 20004;
titleString = sprintf('TEST case: a short step is short enough, also when a wheel leaves the road and the stops are hit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

deepHole = [0 0; 1 0; 1.01 -0.15; 4 -0.15; 4.01 0; 100 0];
times = (0:0.001:1)';
[states, results] = simulate(deepHole, 20, times, TravelLimits=[-0.05 0.05]);
fineStates = simulate(deepHole, 20, times, TravelLimits=[-0.05 0.05], InternalStep=2E-4);
assert(any(results.IsAirborne(:)) && max(abs(results.SpringElongations), [], 'all') > 0.05);
assert(max(abs(states(:,1) - fineStates(:,1))) < 2E-4);       % m
assert(max(abs(states(:,3) - fineStates(:,3))) < 2E-4);       % rad

%% TEST case: a road structure drives as the same corners in a list, and where the car drives across it matters
figNum = 20005;
titleString = sprintf('TEST case: a road structure drives as the same corners in a list, and where the car drives across it matters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

rightHole = struct('Type','stGrid', 'Stations', deepHole(:,1)', 'Transverse', [-2 -0.01 0.01 2], ...
	'Heights', [deepHole(:,2)'; deepHole(:,2)'; zeros(2,6)]);
listStates = simulate(deepHole, 20, times);
assert(max(abs(simulate(rightHole, 20, times, TransversePosition=-1) - listStates), [], 'all') < 1E-9);
assert(max(abs(simulate(rightHole, 20, times, TransversePosition=1)), [], 'all') < 1E-9);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20006;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

levelRoad = [0 0; 100 0];
goodTimes = (0:0.1:0.5)';
badCalls = { ...
	{levelRoad, 0, goodTimes}, 'speed'; ...
	{levelRoad, 10, goodTimes'}, 'times'; ...
	{levelRoad, 10, goodTimes, 'PitchInertia', 0}, 'positive'; ...
	{levelRoad, 10, goodTimes, 'TireShape', "circle"}, 'tireShape'; ...
	{levelRoad, 10, goodTimes, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionHalfCarPitch(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionHalfCarPitch:' badCalls{ith_call,2}]), ...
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

fastStates = fcn_VD_suspensionHalfCarPitch(deepHole, 20, goodTimes, FigNum=-1);
assert(isequal(fastStates, fcn_VD_suspensionHalfCarPitch(deepHole, 20, goodTimes)));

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
	fcn_VD_suspensionHalfCarPitch([0 0; 10 0], -5, (0:0.1:1)');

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
