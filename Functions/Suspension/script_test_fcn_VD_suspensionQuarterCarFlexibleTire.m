% script_test_fcn_VD_suspensionQuarterCarFlexibleTire.m
% tests fcn_VD_suspensionQuarterCarFlexibleTire.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarFlexibleTire
%   % * First write (W186)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarFlexibleTire
%   % * New TEST 20010 to 20012: a road structure, a rolled-over road, and the
%   %   1 ms step (W190, Q422)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarFlexibleTire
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

%% DEMO case: a square pothole at 10 m/s
figNum = 10001;
titleString = sprintf('DEMO case: a square pothole at 10 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road's corners, [station height] in m: a pothole 0.5 m long and
%    5 cm deep. Its walls are 1 cm long, since stations must increase
roadPath = [0 0; 2 0; 2.01 -0.05; 2.50 -0.05; 2.51 0; 10 0];

% 2. The times to give results at, in s
times = (0:0.001:1)';

% The call, exactly as you would type it (10 is the speed, in m/s):
[states, results] = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(states), [numel(times) 4]));
assert(any(results.IsAirborne));                              % the road drops away faster than the wheel can fall
assert(max(results.TireCompressions) > 2*results.RestCompression);
assert(numel(findobj(figHandle,'Type','axes')) == 2);

%% DEMO case: the same pothole with a round tire, and with a pivot arm
figNum = 10002;
titleString = sprintf('DEMO case: the same pothole with a round tire, and with a pivot arm');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% TireShape - "circle": the tire touches the road ahead of its center too
% ArmLength - the wheel hangs on an arm 0.4 m long, its pivot in front
roundStates = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, TireShape="circle");
armStates = fcn_VD_suspensionQuarterCarFlexibleTire(roadPath, 10, times, ArmLength=0.4);

axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');
plot(axesHandle, times, 100*states(:,3), '-', 'LineWidth', 5, 'Color', [0.7 0.7 0.7], 'DisplayName', 'wheel: one contact point');
plot(axesHandle, times, 100*armStates(:,3), '-', 'LineWidth', 1.5, 'Color', [0 0 0], 'DisplayName', 'wheel: on a pivot arm');
plot(axesHandle, times, 100*roundStates(:,3), '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410], 'DisplayName', 'wheel: round tire');
legend(axesHandle, 'Location', 'best');
xlabel(axesHandle, 'Time [s]');
ylabel(axesHandle, 'Height from rest [cm]');
title(axesHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(roundStates), size(states)) && isequal(size(armStates), size(states)));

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
simulate = @fcn_VD_suspensionQuarterCarFlexibleTire;

%% TEST case: on a level road nothing moves, and the tire carries the weight, in every variation
figNum = 20001;
titleString = sprintf('TEST case: on a level road nothing moves, and the tire carries the weight, in every variation');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

levelRoad = [0 0; 100 0];
for tireShape = ["point" "circle"]
	for armLength = [Inf 0.4]
		[states, results] = simulate(levelRoad, 10, (0:0.01:0.5)', TireShape=tireShape, ArmLength=armLength);
		assert(max(abs(states), [], 'all') < 1E-10);
		assert(max(abs(results.TireForces - [0 345*9.81]), [], 'all') < 1E-4);
		assert(max(abs(results.TireCompressions - 345*9.81/200000)) < 1E-9);
	end
end
assert(abs(results.TireDamperRate - 2*0.04*sqrt(200000*39)) < 1E-9);      % 223 N*s/m (D326, Q430)

%% TEST case: after a small step it swings as the exact solution of the linear equations
figNum = 20002;
titleString = sprintf('TEST case: after a small step it swings as the exact solution of the linear equations');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% While the tire touches the road and the stops are not reached, the
% equations are linear: x' = A*(x - rest on the step), with x = [z zDot zt ztDot]
stepHeight = 0.002;
times = (0:0.002:1.5)';
[states, results] = simulate([0 0; 1 0; 1.01 stepHeight; 100 stepHeight], 10, times);
assert(~any(results.IsAirborne));
k = results.SpringRate; c = results.DamperRate; kt = 200000; ct = results.TireDamperRate; m = 306; mt = 39;
systemMatrix = [0 1 0 0; -k/m -c/m k/m c/m; 0 0 0 1; k/mt c/mt -(k + kt)/mt -(c + ct)/mt];
firstAfter = find(times > 0.102, 1);                          % the step is behind it
restStates = [stepHeight; 0; stepHeight; 0];
for ith_time = firstAfter:50:numel(times)
	exactStates = restStates + expm(systemMatrix*(times(ith_time) - times(firstAfter)))*(states(firstAfter,:)' - restStates);
	assert(max(abs(states(ith_time,:)' - exactStates)) < 1E-7);
end
% The two motions: the body near 1.5 Hz, the wheel hopping near 12 Hz (Q430)
frequencies = sort(abs(eig(systemMatrix)))/(2*pi);
assert(frequencies(1) > 1.2 && frequencies(1) < 1.6 && frequencies(4) > 10 && frequencies(4) < 14);

%% TEST case: with a very stiff tire the body moves as in fcn_VD_suspensionQuarterCarRigidTire
figNum = 20003;
titleString = sprintf('TEST case: with a very stiff tire the body moves as in fcn_VD_suspensionQuarterCarRigidTire');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

stations = (0:0.01:40)';
wavyRoad = [stations, 0.01*(1 - cos(2*pi*stations/8))];       % 2 cm high, 8 m long, level at the start
times = (0:0.01:3)';
stiffStates = simulate(wavyRoad, 10, times, TireStiffness=2E7, InternalStep=5E-5);
rigidRoad = @(t) deal(0.01*(1 - cos(2*pi*10*t/8)), 0.01*2*pi*10/8*sin(2*pi*10*t/8));
rigidStates = fcn_VD_suspensionQuarterCarRigidTire(rigidRoad, times);
assert(max(abs(stiffStates(:,1) - rigidStates(:,1))) < 1E-4);

%% TEST case: in the air, body and wheel together fall at exactly g
figNum = 20004;
titleString = sprintf('TEST case: in the air, body and wheel together fall at exactly g');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

rampRoad = [0 0; 2 0; 4 0.4; 4.01 0; 100 0];                  % a ramp that ends in the air
times = (0:0.001:0.8)';
[states, results] = simulate(rampRoad, 10, times);
flight = find(results.IsAirborne & times > 0.4);
flight = flight(1:find([diff(flight); 2] > 1, 1));            % the first flight, unbroken
assert(numel(flight) > 200);                                  % more than 0.2 s
centerRates = (306*states(flight,2) + 39*states(flight,4))/345;
assert(max(abs(centerRates - centerRates(1) + 9.81*(times(flight) - times(flight(1))))) < 1E-6);
assert(max(abs(results.TireForces(flight,:)), [], 'all') == 0);
% The travel stops at the rubber, which gives only a little
assert(min(results.SpringElongations) > -0.13 && max(results.SpringElongations) < 0.13);

%% TEST case: a round tire meets a bump where geometry says, pushes back first and forward after
figNum = 20005;
titleString = sprintf('TEST case: a round tire meets a bump where geometry says, pushes back first and forward after');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The triangle: up and down again, 1 m long and 8 cm high
triangleRoad = [0 0; 3 0; 3.5 0.08; 4 0; 100 0];
times = (0:0.0005:1.6)';
[~, results] = simulate(triangleRoad, 3, times, TireShape="circle");
stationsHere = 3*times;
isUphill = stationsHere > 3.1 & stationsHere < 3.35;
isDownhill = stationsHere > 3.65 & stationsHere < 3.85;
assert(all(results.TireForces(isUphill,1) < 0) && all(results.ContactOffsets(isUphill) > 0));     % ahead of the center, pushed back
assert(all(results.TireForces(isDownhill,1) > 0) && all(results.ContactOffsets(isDownhill) < 0)); % behind it, pushed forward
% On a straight slope the tire touches where the road is square to the spoke
slopeAngle = atan(0.08/0.5);
middleOfSlope = find(stationsHere > 3.25, 1);
spokeLength = 0.3 - results.TireCompressions(middleOfSlope);
assert(abs(results.ContactOffsets(middleOfSlope) - spokeLength*sin(slopeAngle)) < 1E-9);
% A square edge h high is first felt sqrt(2*R*h - h^2) ahead, less a little
% for the tire's compression at rest
[~, results] = simulate([0 0; 3 0; 3.01 0.05; 100 0.05], 3, times, TireShape="circle");
firstTouch = max(results.ContactOffsets);
centerHeight = 0.3 - results.RestCompression;
expectedTouch = sqrt((0.3 - results.RestCompression)^2 - (centerHeight - 0.05)^2);   % as near as the ground below
assert(abs(firstTouch - expectedTouch) < 0.005);
% With one contact point there is no push along the road
[~, results] = simulate(triangleRoad, 3, times);
assert(all(results.TireForces(:,1) == 0) && all(results.ContactOffsets == 0));

%% TEST case: the tire's diameter matters less to the body at higher speed (D326)
figNum = 20006;
titleString = sprintf('TEST case: the tire''s diameter matters less to the body at higher speed (D326)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

curbRoad = [0 0; 3 0; 3.01 0.05; 100 0.05];
bodyGaps = zeros(1,3);
speedsHere = [2 5 15];
for ith_speed = 1:3
	times = (0:0.001:3/speedsHere(ith_speed) + 1)';
	pointStates = simulate(curbRoad, speedsHere(ith_speed), times);
	roundStates = simulate(curbRoad, speedsHere(ith_speed), times, TireShape="circle");
	bodyGaps(ith_speed) = max(abs(pointStates(:,1) - roundStates(:,1)));
end
assert(all(diff(bodyGaps) < 0) && bodyGaps(3) < 0.004 && bodyGaps(1) > 0.015);       % m, on a 5 cm curb

%% TEST case: an endless arm is no arm, and a real one changes the up and down motion very little
figNum = 20007;
titleString = sprintf('TEST case: an endless arm is no arm, and a real one changes the up and down motion very little');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

potholeRoad = [0 0; 1 0; 1.01 -0.05; 1.50 -0.05; 1.51 0; 100 0];
times = (0:0.001:0.8)';
[straightStates, straightResults] = simulate(potholeRoad, 5, times);
longStates = simulate(potholeRoad, 5, times, ArmLength=10000);
assert(max(abs(longStates(:,[1 3]) - straightStates(:,[1 3])), [], 'all') < 1E-6);
[armStates, armResults] = simulate(potholeRoad, 5, times, ArmLength=0.4);
assert(max(abs(armStates(:,[1 3]) - straightStates(:,[1 3])), [], 'all') < 0.001);   % m
% The wheel stays an arm's length from its pivot, and only moves forward
pivotToWheel = [0.4 - armResults.WheelShifts, armStates(:,3) - armStates(:,1)];
assert(max(abs(sqrt(sum(pivotToWheel.^2, 2)) - 0.4)) < 1E-12);
assert(min(armResults.WheelShifts) >= 0 && max(armResults.WheelShifts) > 0.001);
assert(all(straightResults.WheelShifts == 0));

%% TEST case: halving the internal step hardly changes the answer
figNum = 20008;
titleString = sprintf('TEST case: halving the internal step hardly changes the answer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

for tireShape = ["point" "circle"]
	coarseStates = simulate(potholeRoad, 5, times, TireShape=tireShape, ArmLength=0.4);
	fineStates = simulate(potholeRoad, 5, times, TireShape=tireShape, ArmLength=0.4, InternalStep=5E-4);
	assert(max(abs(coarseStates(:,[1 3]) - fineStates(:,[1 3])), [], 'all') < 2E-4);   % m, edges and landings included
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20009;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodTimes = (0:0.1:0.5)';
badCalls = { ...
	{[0 0; 0 0.1], 10, goodTimes}, 'roadPath'; ...            % a vertical wall
	{levelRoad, 0, goodTimes}, 'speed'; ...
	{levelRoad, 10, goodTimes'}, 'times'; ...
	{levelRoad, 10, goodTimes, 'TireShape', "square"}, 'tireShape'; ...
	{levelRoad, 10, goodTimes, 'ArmLength', 0}, 'armLength'; ...
	{levelRoad, 10, goodTimes, 'TireStiffness', -1}, 'positive'; ...
	{levelRoad, 10, goodTimes, 'TireDampingRatio', -0.1}, 'ratio'; ...
	{levelRoad, 10, goodTimes, 'TravelLimits', [0.1 -0.1]}, 'travelLimits'; ...
	{levelRoad, 10, goodTimes, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		simulate(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionQuarterCarFlexibleTire:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
end

%% TEST case: a road structure drives as the same corners in a list, and where the tire drives across it matters
figNum = 20010;
titleString = sprintf('TEST case: a road structure drives as the same corners in a list, and where the tire drives across it matters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The pothole on the right half only
rightPothole = struct('Type','stGrid', 'Stations', potholeRoad(:,1)', 'Transverse', [-2 -0.01 0.01 2], ...
	'Heights', [potholeRoad(:,2)'; potholeRoad(:,2)'; zeros(2,6)]);
times = (0:0.001:0.8)';
for tireShape = ["point" "envelope" "circle"]
	listStates = simulate(potholeRoad, 5, times, TireShape=tireShape);
	rightStates = simulate(rightPothole, 5, times, TireShape=tireShape, TransversePosition=-1);
	leftStates = simulate(rightPothole, 5, times, TireShape=tireShape, TransversePosition=1);
	% The two rolled roads may differ by the tolerance of their grid lines, 0.1 mm
	assert(max(abs(rightStates(:,[1 3]) - listStates(:,[1 3])), [], 'all') < 1E-9 + 2E-4*(tireShape == "envelope"));
	assert(max(abs(leftStates), [], 'all') < 1E-9);
end

%% TEST case: on a rolled-over road one contact point comes close to the round tire's force (D337)
figNum = 20011;
titleString = sprintf('TEST case: on a rolled-over road one contact point comes close to the round tire''s force (D337)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

times = (0:0.0002:0.8)';
[~, roundResults] = simulate(curbRoad, 20, times, TireShape="circle", InternalStep=1E-4);
forceErrors = zeros(1,2);
bothShapes = ["point" "envelope"];
for ith_shape = 1:2
	[~, results] = simulate(curbRoad, 20, times, TireShape=bothShapes(ith_shape), InternalStep=1E-4);
	forceErrors(ith_shape) = sqrt(mean((results.TireForces(:,2) - roundResults.TireForces(:,2)).^2))/std(roundResults.TireForces(:,2));
end
fprintf(1,'   tire force against the round tire, RMS: %.0f%% with one point, %.0f%% on the rolled road\n', 100*forceErrors);
assert(forceErrors(1) > 0.4 && forceErrors(2) < 0.15);

%% TEST case: a 1 ms step is short enough at 20 and 40 m/s, also when the suspension hits its stops (Q422)
figNum = 20012;
titleString = sprintf('TEST case: a 1 ms step is short enough at 20 and 40 m/s, also when the suspension hits its stops (Q422)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

deepHole = [0 0; 1 0; 1.01 -0.15; 4 -0.15; 4.01 0; 100 0];
times = (0:0.001:0.6)';
for tireShape = ["envelope" "circle"]
	for speed = [20 40]
		[oneMsStates, oneMsResults] = simulate(deepHole, speed, times, TireShape=tireShape, TravelLimits=[-0.05 0.05]);
		[fineStates, fineResults] = simulate(deepHole, speed, times, TireShape=tireShape, TravelLimits=[-0.05 0.05], InternalStep=1E-4);
		assert(max(abs(fineResults.SpringElongations)) > 0.05);      % the stops are reached
		assert(max(abs(oneMsStates(:,1) - fineStates(:,1))) < 2E-4);  % m, the body
		forceGap = oneMsResults.TireForces(:,2) - fineResults.TireForces(:,2);
		assert(sqrt(mean(forceGap.^2)) < 0.01*345*9.81);             % 1% of the force at rest
	end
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

fastStates = fcn_VD_suspensionQuarterCarFlexibleTire(potholeRoad, 5, goodTimes, FigNum=-1);
assert(isequal(fastStates, fcn_VD_suspensionQuarterCarFlexibleTire(potholeRoad, 5, goodTimes)));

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

	%% Fails because a wall straight up has two heights at one station
	fcn_VD_suspensionQuarterCarFlexibleTire([0 0; 1 0; 1 0.05; 2 0.05], 10, (0:0.1:1)');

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
