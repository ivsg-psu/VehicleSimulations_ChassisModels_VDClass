% script_test_fcn_VD_suspensionHalfCarDerivatives.m
% tests fcn_VD_suspensionHalfCarDerivatives.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarDerivatives
%   % * First write (W190)
%   % * An anti-roll bar (W191)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionHalfCarDerivatives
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

%% DEMO case: the nose is 1 degree down: which way does the body go?
figNum = 10001;
titleString = sprintf('DEMO case: the nose is 1 degree down: which way does the body go?');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. The body: half of a car's, with its center of mass 1.07 m behind the
%    front axle and 1.63 m ahead of the rear one. Pitch is positive nose down
body = struct('Mass', 612, 'Inertia', 750, 'Arms', [-1.07; 1.63]);

% 2. The springs, dampers, wheels and tires: front, then rear. Each carries its
%    share of the body
corners = fcn_VD_fillSuspensionCorners(612*[1.63; 1.07]/2.70);

% 3. The states: [z zDot pitch pitchDot zt1 zt1Dot zt2 zt2Dot]
states = [0; 0; pi/180; 0; 0; 0; 0; 0];

% The call, exactly as you would type it (the road is level: zeros):
[dStatesDt, forces] = fcn_VD_suspensionHalfCarDerivatives(states, [0; 0], [0; 0], corners, body);

fprintf(1,'Pitch acceleration: %.1f rad/s^2 (below 0: the nose comes up)\n', dStatesDt(4));

% For automatic testing only: check the results
assert(dStatesDt(4) < 0);
assert(forces.SuspensionForces(1) > corners.SuspensionRestForces(1) && forces.SuspensionForces(2) < corners.SuspensionRestForces(2));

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

%% TEST case: the derivatives equal the linear equations written out by hand
figNum = 20001;
titleString = sprintf('TEST case: the derivatives equal the linear equations written out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

m = 600; I = 700; a = 1.1; b = 1.5; mt = [20; 24]; kt = [200000; 180000]; k = [30000; 22000]; c = [2500; 2000];
corners = fcn_VD_fillSuspensionCorners(m*[b; a]/(a + b), SpringRates=k, DamperRates=c, WheelMasses=mt, TireStiffnesses=kt);
ct = corners.TireDamperRates;
body = struct('Mass', m, 'Inertia', I, 'Arms', [-a; b]);
x = [0.01; -0.1; 0.015; 0.2; 0.004; 0.3; -0.003; -0.2];
road = [0.006; -0.002]; roadRates = [0.4; 0.1];
F = [-k(1)*(x(1) - a*x(3) - x(5)) - c(1)*(x(2) - a*x(4) - x(6)); -k(2)*(x(1) + b*x(3) - x(7)) - c(2)*(x(2) + b*x(4) - x(8))];   % change from rest
T = [kt(1)*(road(1) - x(5)) + ct(1)*(roadRates(1) - x(6)); kt(2)*(road(2) - x(7)) + ct(2)*(roadRates(2) - x(8))];
byHand = [x(2); (F(1) + F(2))/m; x(4); (-a*F(1) + b*F(2))/I; x(6); (T(1) - F(1))/mt(1); x(8); (T(2) - F(2))/mt(2)];
[dStatesDt, forces] = fcn_VD_suspensionHalfCarDerivatives(x, road, roadRates, corners, body);
assert(max(abs(dStatesDt - byHand)) < 1E-9);
assert(max(abs(forces.SuspensionForces - (F + corners.SuspensionRestForces))) < 1E-9);
assert(max(abs(forces.TireForces - (T + corners.TireRestForces))) < 1E-9);

%% TEST case: with inertia m*a*b, each end of the body accelerates exactly as a quarter-car
figNum = 20002;
titleString = sprintf('TEST case: with inertia m*a*b, each end of the body accelerates exactly as a quarter-car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

uncoupledBody = setfield(body, 'Inertia', m*a*b); %#ok<SFLD>
rates = fcn_VD_suspensionHalfCarDerivatives(x, road, roadRates, corners, uncoupledBody);
for ith_wheel = 1:2
	corner = fcn_VD_fillSuspensionCorners(corners.BodyMasses(ith_wheel), SpringRates=k(ith_wheel), DamperRates=c(ith_wheel), ...
		WheelMasses=mt(ith_wheel), TireStiffnesses=kt(ith_wheel));
	arm = body.Arms(ith_wheel);
	quarterStates = [x(1) + arm*x(3); x(2) + arm*x(4); x(3 + 2*ith_wheel); x(4 + 2*ith_wheel)];
	quarterRates = fcn_VD_suspensionQuarterCarDerivatives(quarterStates, road(ith_wheel), roadRates(ith_wheel), corner);
	assert(max(abs([rates(2) + arm*rates(4); rates(4 + 2*ith_wheel)] - quarterRates([2 4]))) < 1E-10);
end

%% TEST case: a push in front moves the rear the same way with a large inertia, the other way with a small one
figNum = 20003;
titleString = sprintf('TEST case: a push in front moves the rear the same way with a large inertia, the other way with a small one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

raisedFrontWheel = [0; 0; 0; 0; 0.01; 0; 0; 0];               % its spring pushes the body up
inertiaRatios = [0.5 1 2];
rearAccelerations = zeros(1,3);
for ith_ratio = 1:3
	thisBody = struct('Mass', m, 'Inertia', inertiaRatios(ith_ratio)*m*a*b, 'Arms', [-a; b]);
	rates = fcn_VD_suspensionHalfCarDerivatives(raisedFrontWheel, [0; 0], [0; 0], corners, thisBody);
	rearAccelerations(ith_ratio) = rates(2) + b*rates(4);
end
assert(max(abs(rearAccelerations - 0.01*k(1)/m*(1 - 1./inertiaRatios))) < 1E-10);
assert(rearAccelerations(1) < 0 && abs(rearAccelerations(2)) < 1E-10 && rearAccelerations(3) > 0);

%% TEST case: seen from the rear, the same function rolls
figNum = 20004;
titleString = sprintf('TEST case: seen from the rear, the same function rolls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Left and right wheel alike; the road lifts the left one. Positive roll is
% right side down, so the body starts to roll that way
track = 1.52;
rollBody = struct('Mass', 700, 'Inertia', 250, 'Arms', [track/2; -track/2]);
rollCorners = fcn_VD_fillSuspensionCorners([350; 350]);
rates = fcn_VD_suspensionHalfCarDerivatives([0; 0; 0; 0; 0.01; 0; 0; 0], [0.01; 0], [0; 0], rollCorners, rollBody);
assert(rates(2) > 0 && abs(rates(4) - track/2*rollCorners.SpringRates(1)*0.01/250) < 1E-10);
% An anti-roll bar: the left suspension is 1 cm shorter, so the bar pushes the
% body up there with 1 cm times its stiffness, and down at the right
barStiffness = 12000;
barBody = setfield(rollBody, 'AntiRollStiffness', barStiffness); %#ok<SFLD>
[barRates, barForces] = fcn_VD_suspensionHalfCarDerivatives([0; 0; 0; 0; 0.01; 0; 0; 0], [0.01; 0], [0; 0], rollCorners, barBody);
assert(max(abs(barForces.AntiRollForces - 120*[1; -1])) < 1E-10);
assert(abs(barRates(2) - rates(2)) < 1E-10 && abs(barRates(4) - rates(4) - 2*track/2*120/250) < 1E-10);
assert(max(abs(barRates([6 8]) - rates([6 8]) - 120/39*[-1; 1])) < 1E-10);

%% TEST case: in the air, the car's center of mass falls at exactly g and its turning does not change
figNum = 20005;
titleString = sprintf('TEST case: in the air, the car''s center of mass falls at exactly g and its turning does not change');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[rates, forces] = fcn_VD_suspensionHalfCarDerivatives([0.5; 1; 0.02; 0.3; 0.45; -2; 0.47; 1], [0; 0], [0; 0], corners, body);
assert(isequal(forces.TireForces, [0; 0]));
wheelAccelerations = rates([6 8]);
assert(abs((m*rates(2) + sum(mt.*wheelAccelerations))/(m + sum(mt)) + 9.81) < 1E-10);
% The rate of change of all angular momentum about the body's center: the
% body's own, and the wheels' (gravity on the wheels included)
assert(abs(I*rates(4) + sum(body.Arms.*mt.*(wheelAccelerations + 9.81))) < 1E-8);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20006;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{x(1:4), road, roadRates, corners, body}, 'states'; ...
	{x, 0, roadRates, corners, body}, 'road'; ...
	{x, road, roadRates, fcn_VD_fillSuspensionCorners(300), body}, 'corners'; ...
	{x, road, roadRates, corners, struct('Mass', m)}, 'body'; ...
	{x, road, roadRates, corners, struct('Mass', m, 'Inertia', I, 'Arms', [-a; b], 'AntiRollStiffness', -1)}, 'antiRollStiffness'; ...
	{x, road, roadRates, corners, struct('Mass', m, 'Inertia', I, 'Arms', [-b; a])}, 'balance'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionHalfCarDerivatives(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionHalfCarDerivatives:' badCalls{ith_call,2}]), ...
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

fastRates = fcn_VD_suspensionHalfCarDerivatives(x, road, roadRates, corners, body, FigNum=-1);
assert(isequal(fastRates, fcn_VD_suspensionHalfCarDerivatives(x, road, roadRates, corners, body)));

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

	%% Fails because the springs do not carry the body where its center of mass is
	fcn_VD_suspensionHalfCarDerivatives(x, road, roadRates, fcn_VD_fillSuspensionCorners([300; 300]), body);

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
