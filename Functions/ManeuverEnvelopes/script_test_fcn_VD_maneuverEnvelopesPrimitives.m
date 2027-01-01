% script_test_fcn_VD_maneuverEnvelopesPrimitives.m
% tests fcn_VD_maneuverEnvelopesPrimitives.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverPrimitives
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverPrimitives
%   % * First write (W040 step 4)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPrimitives
%   % * Renamed from script_test_fcn_VD_maneuverPrimitives (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesPrimitives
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

%% DEMO case: 11 primitives at a parking-lot speed, from straight ahead
figNum = 10001;
titleString = sprintf('DEMO case: 11 primitives at 3 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

capability = fcn_VD_maneuverEnvelopesCapability(struct('L',2.70), 3);   % steering-limited: 30 deg
times = (0:0.01:2)';
[steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=11, FigNum=figNum);

% Check variable types
assert(isnumeric(steeringHistories));

% Check variable sizes
assert(isequal(size(steeringHistories), [numel(times) 11]));
assert(isequal(size(targetSteering), [1 11]));

% Check variable values
assert(abs(targetSteering(end) - 30*pi/180) < 1E-12);
assert(abs(targetSteering(6)) < 1E-15);
assert(max(abs(steeringHistories(end,:) - targetSteering)) < 1E-12);   % 1 s is enough to reach 30 deg at 30 deg/s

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

%% TEST case: each ramp matches fcn_VD_steeringApplyRateLimit on a step
figNum = 20001;
titleString = sprintf('TEST case: same as the rate limiter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A step to each target, rate-limited by the library's own limiter, must
% give the same ramp. The limiter takes the rate in deg/s.
capability = fcn_VD_maneuverEnvelopesCapability(struct('L',2.70), 3, MaxSteeringRate=20*pi/180);
times = (0:0.01:2)';
[steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=5);
for ith_primitive = 1:numel(targetSteering)
	stepInput = [times [0; targetSteering(ith_primitive)*ones(numel(times)-1,1)]];
	limited = fcn_VD_steeringApplyRateLimit(stepInput, 20, -1);
	assert(max(abs(limited(:,2) - steeringHistories(:,ith_primitive))) < 1E-12, ...
		'Primitive %d differs from the rate limiter by %.3g rad.', ith_primitive, max(abs(limited(:,2) - steeringHistories(:,ith_primitive))));
end

%% TEST case: starting from a steering angle that is not zero
figNum = 20002;
titleString = sprintf('TEST case: present steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

presentSteering = 10*pi/180;
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=3, PresentSteering=presentSteering);
assert(max(abs(steeringHistories(1,:) - presentSteering)) < 1E-15);
% The straight-ahead primitive goes back to 0 at 20 deg/s: 0.5 s
assert(abs(steeringHistories(times==0.25,2) - 5*pi/180) < 1E-12);
assert(abs(steeringHistories(end,2)) < 1E-15);
% No step changes faster than the limit
assert(max(abs(diff(steeringHistories)), [], 'all') <= 20*pi/180*0.01 + 1E-12);

%% TEST case: constant shape and a single primitive
figNum = 20003;
titleString = sprintf('TEST case: constant and K = 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[steeringHistories, targetSteering] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=4, Shape="constant");
assert(isequal(steeringHistories, repmat(targetSteering, numel(times), 1)));
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=1);
assert(isequal(steeringHistories, zeros(numel(times),1)));

%% TEST case: 100 000 primitives at once
figNum = 20004;
titleString = sprintf('TEST case: K = 100 000');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timesShort = (0:0.05:2)';
tic;
steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, timesShort, NumberOfPrimitives=100000);
fprintf(1,'   100 000 primitives x %d times: %.3f s\n', numel(timesShort), toc);
assert(isequal(size(steeringHistories), [numel(timesShort) 100000]));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesPrimitives(struct('a',1), times); ...
	@() fcn_VD_maneuverEnvelopesPrimitives(fcn_VD_maneuverEnvelopesCapability(struct('L',2.7),[3 4]), times); ...
	@() fcn_VD_maneuverEnvelopesPrimitives(capability, times'); ...
	@() fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=2.5); ...
	@() fcn_VD_maneuverEnvelopesPrimitives(capability, times, Shape="zigzag")};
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

steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, FigNum=[]);
assert(isequal(size(steeringHistories), [numel(times) 21]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, FigNum=-1);
assert(isequal(size(steeringHistories), [numel(times) 21]));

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
	steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, FigNum=-1);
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
	% Times as a row
	fcn_VD_maneuverEnvelopesPrimitives(capability, times');
	% An unknown shape
	fcn_VD_maneuverEnvelopesPrimitives(capability, times, Shape="zigzag");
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
