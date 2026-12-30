% script_test_fcn_VD_suspensionHalfCarRoll.m
% tests fcn_VD_suspensionHalfCarRoll.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarRoll
%   % * First write (W191)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarRoll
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

%% DEMO case: a bump under the right wheel only, at 10 m/s
figNum = 10001;
titleString = sprintf('DEMO case: a bump under the right wheel only, at 10 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road: a bump 1 m long and 8 cm high, from its corners
%    [station, height under the left wheel, height under the right wheel]
bumpStations = (0:0.025:1)';
bumpHeights = 0.04*(1 - cos(2*pi*bumpStations));
rightBump = [0 0 0; 3 + bumpStations, 0*bumpHeights, bumpHeights; 60 0 0];

% 2. The times to give results at, in s
times = (0:0.005:3)';

% The call, exactly as you would type it (10 is the speed, in m/s):
[states, results] = fcn_VD_suspensionHalfCarRoll(rightBump, 10, times, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(states), [numel(times) 8]) && isequal(size(results.TireForces), [numel(times) 2]));
assert(max(states(:,1)) > 0.01 && min(states(:,3)) < -0.01);                 % up, and first the right side up: roll below 0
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
simulate = @fcn_VD_suspensionHalfCarRoll;

%% TEST case: on a level road nothing moves, and each tire carries half the weight
figNum = 20001;
titleString = sprintf('TEST case: on a level road nothing moves, and each tire carries half the weight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[states, results] = simulate([0 0; 100 0], 20, (0:0.01:0.5)', AntiRollStiffness=10000);
assert(max(abs(states), [], 'all') < 1E-10);
assert(max(abs(results.TireForces - (612/2 + 39)*9.81), [], 'all') < 1E-6);
assert(max(abs(results.AntiRollForces), [], 'all') < 1E-6);

%% TEST case: with inertia m*(track/2)^2 and no bar, each side moves exactly as a quarter-car
figNum = 20002;
titleString = sprintf('TEST case: with inertia m*(track/2)^2 and no bar, each side moves exactly as a quarter-car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Different ground on both sides: a bump at right, a dip half as deep at left
twoSides = [rightBump(:,1), -0.5*rightBump(:,3), rightBump(:,3)];
fineTimes = (0:0.001:2)';
% A road smoothed for two wheels at once may differ by 0.1 mm from one smoothed
% for each (fcn_VD_suspensionRoadAlongLine), so there the gap may be larger
allowedGaps = [1E-9 2E-4];                                    % m
tireShapes = ["point" "envelope"];
for ith_shape = 1:2
	[~, results] = simulate(twoSides, 10, fineTimes, RollInertia=612*0.76^2, TireShape=tireShapes(ith_shape));
	for ith_side = 1:2
		quarterStates = fcn_VD_suspensionQuarterCarFlexibleTire(twoSides(:,[1 1 + ith_side]), 10, fineTimes, Mass=306, TireShape=tireShapes(ith_shape));
		sideGap = max(abs(results.BodyHeights(:,ith_side) - quarterStates(:,1)));
		fprintf(1,'   %s, side %d: %.1e m from its quarter-car\n', tireShapes(ith_shape), ith_side, sideGap);
		assert(sideGap < allowedGaps(ith_shape));
	end
end
% With twice that inertia the left side first moves with the right one, with
% half of it the other way
soon = fineTimes < 0.37;
[~, sameResults] = simulate(rightBump, 10, fineTimes, RollInertia=612*0.76^2);
[~, largeResults] = simulate(rightBump, 10, fineTimes, RollInertia=2*612*0.76^2);
[~, smallResults] = simulate(rightBump, 10, fineTimes, RollInertia=0.5*612*0.76^2);
assert(max(abs(sameResults.BodyHeights(:,1))) < 1E-9);
assert(max(largeResults.BodyHeights(soon,1)) > 0.003 && min(smallResults.BodyHeights(soon,1)) < -0.003);

%% TEST case: the same bump on both sides gives no roll, opposite waves no heave, and left and right may be swapped
figNum = 20003;
titleString = sprintf('TEST case: the same bump on both sides gives no roll, opposite waves no heave, and left and right may be swapped');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A bar does nothing when both sides move alike
plainStates = simulate(rightBump(:,[1 3]), 10, times);
barStates = simulate(rightBump(:,[1 3 3]), 10, times, AntiRollStiffness=20000);
assert(max(abs(plainStates(:,3))) < 1E-12 && max(abs(plainStates - barStates), [], 'all') < 1E-12);
% Opposite waves, low enough for the tires to stay on the ground
waveStations = (0:0.05:60)';
waves = 0.02*sin(2*pi*waveStations/6);
assert(max(abs(simulate([waveStations waves -waves], 10, times, TireShape="point")*[1; zeros(7,1)])) < 1E-9);
% Swapped sides: the same heave, the opposite roll, and the wheels changed over
states = simulate(rightBump, 10, times, AntiRollStiffness=15000);
swappedStates = simulate(rightBump(:,[1 3 2]), 10, times, AntiRollStiffness=15000);
assert(max(abs(swappedStates - states(:,[1 2 3 4 7 8 5 6]).*[1 1 -1 -1 1 1 1 1]), [], 'all') < 1E-12);

%% TEST case: on waves it follows the exact steady solution of the linear equations, with a bar too
figNum = 20004;
titleString = sprintf('TEST case: on waves it follows the exact steady solution of the linear equations, with a bar too');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% As in the test of fcn_VD_suspensionHalfCarPitch. Here the matrices are written
% out by hand: x = [z zDot roll rollDot zl zlDot zr zrDot], with stiffness k,
% damping c, bar kb, half track h
m = 612; I = 155; h = 0.76; mt = 39; kb = 9000;
[~, results] = simulate(rightBump, 10, (0:0.01:0.1)', AntiRollStiffness=kb);
k = results.Corners.SpringRates(1); c = results.Corners.DamperRates(1);
kt = results.Corners.TireStiffnesses(1); ct = results.Corners.TireDamperRates(1);
left = [1 0 h 0 -1 0 0 0]; right = [1 0 -h 0 0 0 -1 0];                      % the springs' elongations
leftRate = [0 1 0 h 0 -1 0 0]; rightRate = [0 1 0 -h 0 0 0 -1];
leftForce = -k*left - c*leftRate - kb*(left - right);
rightForce = -k*right - c*rightRate - kb*(right - left);
unit = eye(8);
A = [unit(2,:); (leftForce + rightForce)/m; unit(4,:); h*(leftForce - rightForce)/I; ...
	unit(6,:); (-leftForce - kt*unit(5,:) - ct*unit(6,:))/mt; unit(8,:); (-rightForce - kt*unit(7,:) - ct*unit(8,:))/mt];
B = zeros(8,2); B(6,1) = kt/mt; B(8,2) = kt/mt;
D = zeros(8,2); D(6,1) = ct/mt; D(8,2) = ct/mt;
frequency = 1.6;                                              % Hz, of the waves under a wheel
waveLength = 10/frequency;
stations = (0:waveLength/200:85)';
sideWaves = 0.01*[sin(2*pi*stations/waveLength), 0.5*sin(2*pi*stations/waveLength)];
longTimes = (0:0.01:8)';
states = simulate([stations sideWaves], 10, longTimes, TireShape="point", AntiRollStiffness=kb);
rate = 2*pi*frequency;
X = (1i*rate*eye(8) - A)\((B + 1i*rate*D)*[0.01; 0.005]);
exact = imag(X.*exp(1i*rate*longTimes'))';
isSettled = longTimes > 6;
assert(max(abs(states(isSettled,[1 3 5 7]) - exact(isSettled,[1 3 5 7])), [], 'all') < 2E-5);

%% TEST case: an anti-roll bar carries a bump to the other side
figNum = 20005;
titleString = sprintf('TEST case: an anti-roll bar carries a bump to the other side');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[~, barResults] = simulate(rightBump, 10, fineTimes, RollInertia=612*0.76^2, AntiRollStiffness=k);
assert(max(abs(barResults.BodyHeights(:,1))) > 0.01);        % m; without the bar 0, see above
assert(max(abs(sum(barResults.AntiRollForces, 2))) < 1E-9 && max(abs(barResults.AntiRollForces(:,1))) > 100);

%% TEST case: a short step is short enough, also when a wheel leaves the road and the stops are hit
figNum = 20006;
titleString = sprintf('TEST case: a short step is short enough, also when a wheel leaves the road and the stops are hit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

deepHole = [0 0 0; 1 0 0; 1.01 0 -0.15; 4 0 -0.15; 4.01 0 0; 100 0 0];
shortTimes = (0:0.001:1)';
[states, results] = simulate(deepHole, 20, shortTimes, TravelLimits=[-0.05 0.05], AntiRollStiffness=20000);
fineStates = simulate(deepHole, 20, shortTimes, TravelLimits=[-0.05 0.05], AntiRollStiffness=20000, InternalStep=2E-4);
assert(any(results.IsAirborne(:)) && max(abs(results.SpringElongations), [], 'all') > 0.05);
stepErrors = max(abs(states(:,[1 3]) - fineStates(:,[1 3])));
fprintf(1,'   1 ms against 0.2 ms steps: %.1e m, %.1e rad\n', stepErrors);
assert(stepErrors(1) < 2E-4 && stepErrors(2) < 5E-4);

%% TEST case: a road structure drives as the same corners in a list, and where the car drives across it matters
figNum = 20007;
titleString = sprintf('TEST case: a road structure drives as the same corners in a list, and where the car drives across it matters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

rightHole = struct('Type','stGrid', 'Stations', deepHole(:,1)', 'Transverse', [-6 -0.01 0.01 6], ...
	'Heights', [deepHole(:,3)'; deepHole(:,3)'; zeros(2,6)]);
listStates = simulate(deepHole, 20, shortTimes);
assert(max(abs(simulate(rightHole, 20, shortTimes) - listStates), [], 'all') < 1E-9);
assert(max(abs(simulate(rightHole, 20, shortTimes, TransversePosition=2)), [], 'all') < 1E-9);
bothStates = simulate(rightHole, 20, shortTimes, TransversePosition=-2);
assert(max(abs(bothStates(:,3))) < 1E-12 && max(abs(bothStates(:,1))) > 0.01);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20008;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

levelRoad = [0 0; 100 0];
goodTimes = (0:0.1:0.5)';
badCalls = { ...
	{levelRoad, 0, goodTimes}, 'speed'; ...
	{levelRoad, 10, goodTimes'}, 'times'; ...
	{levelRoad, 10, goodTimes, 'RollInertia', 0}, 'positive'; ...
	{levelRoad, 10, goodTimes, 'AntiRollStiffness', -5}, 'antiRollStiffness'; ...
	{levelRoad, 10, goodTimes, 'TireShape', "circle"}, 'tireShape'; ...
	{levelRoad, 10, goodTimes, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionHalfCarRoll(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionHalfCarRoll:' badCalls{ith_call,2}]), ...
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

fastStates = fcn_VD_suspensionHalfCarRoll(deepHole, 20, goodTimes, FigNum=-1);
assert(isequal(fastStates, fcn_VD_suspensionHalfCarRoll(deepHole, 20, goodTimes)));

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
	fcn_VD_suspensionHalfCarRoll([0 0; 10 0], -5, (0:0.1:1)');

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
