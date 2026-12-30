% script_test_fcn_VD_suspensionQuarterCarRigidTire.m
% tests fcn_VD_suspensionQuarterCarRigidTire.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionOneWheel
%   % * First write (W180)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarRigidTire
%   % * Renamed with its function; the mass is now a quarter of the body
%   % * New TEST 20006: the motion does not depend on the mass (D320)
%   % * New TEST 20008: the road's push and lift-off, by hand (W182)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarRigidTire
%   % * New TEST 20009: a sharp edge is never missed (W190, Q422)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarRigidTire
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a road that rises and falls 2 cm, once a second
figNum = 10001;
titleString = sprintf('DEMO case: a road that rises and falls 2 cm, once a second');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The road's height under the tire, and its rate of change, at time t
roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));

% 2. The times to simulate, in s
times = (0:0.01:5)';

% The call, exactly as you would type it. The quarter-car is the default
% one: a 306 kg body on a 1.5 Hz spring, damping ratio 0.45
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, FigNum=figNum);

sgtitle(figHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(isequal(size(bodyStates), [numel(times) 2]));
assert(isstruct(results));
assert(max(abs(results.SpringElongations - (bodyStates(:,1) - results.RoadHeights))) < 1E-12);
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

%% TEST case: on a flat road nothing moves, and the spring carries the weight
figNum = 20001;
titleString = sprintf('TEST case: on a flat road nothing moves, and the spring carries the weight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

flatRoad = @(t) deal(zeros(size(t)), zeros(size(t)));
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(flatRoad, (0:0.01:1)');
assert(all(bodyStates == 0, 'all'));
assert(max(abs(results.SuspensionForces - 306*9.81)) < 1E-9);
assert(max(abs(results.RoadForces - (306 + 39)*9.81)) < 1E-9 && ~any(results.IsLiftOff));

%% TEST case: pushed down and let go, it swings as the textbook says
figNum = 20002;
titleString = sprintf('TEST case: pushed down and let go, it swings as the textbook says');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% From z0 at rest: z = z0*exp(-zeta*wn*t)*(cos(wd*t) + zeta/sqrt(1-zeta^2)*sin(wd*t))
naturalRate = 2*pi*1.5;
dampingRatio = 0.45;
dampedRate = naturalRate*sqrt(1 - dampingRatio^2);
times = (0:0.005:3)';
bodyStates = fcn_VD_suspensionQuarterCarRigidTire(flatRoad, times, InitialStates=[-0.05; 0]);
textbook = -0.05*exp(-dampingRatio*naturalRate*times).*(cos(dampedRate*times) + dampingRatio/sqrt(1 - dampingRatio^2)*sin(dampedRate*times));
assert(max(abs(bodyStates(:,1) - textbook)) < 1E-8);

%% TEST case: on a sine road it follows the exact steady solution, slow, at resonance and fast
figNum = 20003;
titleString = sprintf('TEST case: on a sine road it follows the exact steady solution, slow, at resonance and fast');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% For the road zr = A*sin(w*t) the steady solution is the imaginary part of
% A*H*exp(i*w*t), with H = (wn^2 + 2*zeta*wn*i*w)/(wn^2 - w^2 + 2*zeta*wn*i*w)
sizeRatios = zeros(1,3);
roadFrequencies = [0.2 1.5 6];               % Hz
for ith_frequency = 1:3
	roadRate = 2*pi*roadFrequencies(ith_frequency);
	response = (naturalRate^2 + 2i*dampingRatio*naturalRate*roadRate)/(naturalRate^2 - roadRate^2 + 2i*dampingRatio*naturalRate*roadRate);
	times = (0:0.002:3)';
	steadyHeights = imag(0.02*response*exp(1i*roadRate*times));
	steadySpeeds = imag(0.02*response*1i*roadRate*exp(1i*roadRate*times));
	roadMotion = @(t) deal(0.02*sin(roadRate*t), 0.02*roadRate*cos(roadRate*t));
	bodyStates = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, InitialStates=[steadyHeights(1); steadySpeeds(1)]);
	assert(max(abs(bodyStates(:,1) - steadyHeights)) < 1E-7);
	assert(max(abs(bodyStates(:,2) - steadySpeeds)) < 1E-6);
	sizeRatios(ith_frequency) = abs(response);
end
% Slow waves: the body rides along. Near its own frequency it moves more
% than the road. Fast ones: less
assert(abs(sizeRatios(1) - 1) < 0.05 && sizeRatios(2) > 1.3 && sizeRatios(3) < 0.5);

%% TEST case: halving the time step hardly changes the answer
figNum = 20004;
titleString = sprintf('TEST case: halving the time step hardly changes the answer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

roadMotion = @(t) deal(0.02*sin(9*t) + 0.01*sin(14*t), 0.18*cos(9*t) + 0.14*cos(14*t));
coarseStates = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, (0:0.01:4)');
fineStates = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, (0:0.005:4)');
assert(max(abs(coarseStates - fineStates(1:2:end,:)), [], 'all') < 1E-6);

%% TEST case: the suspension's force is the mass times gravity plus its acceleration
figNum = 20005;
titleString = sprintf('TEST case: the suspension''s force is the mass times gravity plus its acceleration');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

times = (0:0.001:2)';
[bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, Mass=30, NaturalFrequency=2, DampingRatio=0.3);
accelerations = (bodyStates(3:end,2) - bodyStates(1:end-2,2))/0.002;   % from the speeds, not from the forces
assert(max(abs(results.SuspensionForces(2:end-1) - 30*(9.81 + accelerations))) < 0.05);
assert(abs(results.SpringRate - 30*(4*pi)^2) < 1E-9 && abs(results.DamperRate - 2*0.3*30*4*pi) < 1E-9);

%% TEST case: with the same frequency and damping ratio, the mass changes the forces but not the motion
figNum = 20006;
titleString = sprintf('TEST case: with the same frequency and damping ratio, the mass changes the forces but not the motion');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[lightStates, lightResults] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, Mass=20);
[heavyStates, heavyResults] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, Mass=306);
assert(max(abs(lightStates - heavyStates), [], 'all') < 1E-12);
assert(max(abs(heavyResults.SuspensionForces/306 - lightResults.SuspensionForces/20)) < 1E-9);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20007;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

goodTimes = (0:0.1:1)';
badCalls = { ...
	{[0 1], goodTimes}, 'roadMotion'; ...
	{flatRoad, goodTimes'}, 'times'; ...
	{flatRoad, flipud(goodTimes)}, 'times'; ...
	{flatRoad, goodTimes, 'Mass', 0}, 'mass'; ...
	{flatRoad, goodTimes, 'NaturalFrequency', -1}, 'naturalFrequency'; ...
	{flatRoad, goodTimes, 'DampingRatio', -0.1}, 'dampingRatio'; ...
	{flatRoad, goodTimes, 'TireMass', -1}, 'tireMass'; ...
	{flatRoad, goodTimes, 'InitialStates', [0 0]}, 'initialStates'; ...
	{flatRoad, goodTimes, 'InternalStep', 0}, 'internalStep'; ...
	{flatRoad, goodTimes, 'FigNum', 0.5}, 'figNum'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionQuarterCarRigidTire(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionQuarterCarRigidTire:' badCalls{ith_call,2}]), ...
		'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
end

%% TEST case: the road's push equals the textbook's on a sine road, and lift-off starts at the wave height it predicts
figNum = 20008;
titleString = sprintf('TEST case: the road''s push equals the textbook''s on a sine road, and lift-off starts at the wave height it predicts');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% On the steady sine road zr = A*sin(w*t), body and tire accelerate by the
% imaginary parts of -w^2*A*H*exp(i*w*t) and -w^2*A*exp(i*w*t). The push is
% the weight plus mass times acceleration of both, so it first reaches 0 at
% A = weight/(w^2*|M*H + m|)
bodyMass = 306; tireMass = 39; roadRate = 2*pi*2.5;
response = (naturalRate^2 + 2i*dampingRatio*naturalRate*roadRate)/(naturalRate^2 - roadRate^2 + 2i*dampingRatio*naturalRate*roadRate);
liftOffAmplitude = (bodyMass + tireMass)*9.81/(roadRate^2*abs(bodyMass*response + tireMass));
times = (0:0.001:2)';
for amplitudeRatio = [0.99 1.01]
	amplitude = amplitudeRatio*liftOffAmplitude;
	roadMotion = @(t) deal(amplitude*sin(roadRate*t), amplitude*roadRate*cos(roadRate*t));
	startStates = [imag(amplitude*response); imag(amplitude*response*1i*roadRate)];
	[~, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, TireMass=tireMass, InitialStates=startStates);
	textbookForces = (bodyMass + tireMass)*9.81 - roadRate^2*amplitude*imag((bodyMass*response + tireMass)*exp(1i*roadRate*times));
	assert(max(abs(results.RoadForces - textbookForces)) < 0.01);        % N, of about 3200 N
	assert(any(results.IsLiftOff) == (amplitudeRatio > 1));
	assert(isequal(results.IsLiftOff, results.RoadForces < 0));
end

%% TEST case: no step jumps over a sharp edge, however far apart the times are (Q422)
figNum = 20009;
titleString = sprintf('TEST case: no step jumps over a sharp edge, however far apart the times are (Q422)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% A step 5 cm up, 1 cm long, at 40 m/s: it lasts 0.25 ms. The textbook's
% answer to a step at once, from rest, is z = H*(1 - exp(-zeta*wn*t)*(cos(wd*t)
% - zeta/sqrt(1-zeta^2)*sin(wd*t)))
stepTime = 0.1003;                                            % s, not on any time step
edgeMotion = @(t) deal(0.05*min(1, max(0, (t - stepTime)/0.00025)), 0.05/0.00025*(t > stepTime & t < stepTime + 0.00025));
for timeStep = [0.1 0.01 0.001]
	times = (0:timeStep:1)';
	bodyStates = fcn_VD_suspensionQuarterCarRigidTire(edgeMotion, times);
	sinceStep = max(0, times - stepTime - 0.000125);
	textbook = 0.05*(1 - exp(-dampingRatio*naturalRate*sinceStep).*(cos(dampedRate*sinceStep) - dampingRatio/sqrt(1 - dampingRatio^2)*sin(dampedRate*sinceStep)));
	textbook(times < stepTime) = 0;
	assert(max(abs(bodyStates(:,1) - textbook)) < 2E-4);        % m, on a 5 cm step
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

fastStates = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, goodTimes, FigNum=-1);
assert(isequal(fastStates, fcn_VD_suspensionQuarterCarRigidTire(roadMotion, goodTimes)));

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

	%% Fails because the road is a list, not a function of time
	fcn_VD_suspensionQuarterCarRigidTire([0 0.02 0], (0:0.1:0.2)');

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
