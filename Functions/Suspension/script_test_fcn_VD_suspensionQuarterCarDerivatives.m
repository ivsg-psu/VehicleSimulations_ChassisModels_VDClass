% script_test_fcn_VD_suspensionQuarterCarDerivatives.m
% tests fcn_VD_suspensionQuarterCarDerivatives.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionQuarterCarDerivatives
%   % * First write (W190)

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

%% DEMO case: a whole quarter-car simulation in a few lines
figNum = 10001;
titleString = sprintf('DEMO case: a whole quarter-car simulation in a few lines');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The corner of the car: 306 kg of body, with the default spring and tire
corner = fcn_VD_fillSuspensionCorners(306);

% 2. The road, driven at 5 m/s, 5 m to the right of its centerline, with a
%    speed bump at station 5 to 6
roadSurface = fcn_VD_fillStandardRoadSurface('speedBump', PatchStart=5);
speed = 5;

% 3. The road under the tire at time t, then the derivatives at that time,
%    exactly as you would type them
roadNow = @(t) fcn_VD_suspensionRoadMotion(roadSurface, [speed*t -5], [speed 0], FigNum=-1);
derivatives = @(t, states, ~) fcn_INTERNAL_carOnRoad(states, roadNow, t, corner);

% 4. The simulation, from rest
times = (0:0.0005:4)';
states = fcn_VD_simulateRungeKutta(derivatives, zeros(4,1), times, FigNum=-1);

axesHandle = axes(figHandle);
hold(axesHandle, 'on'); grid(axesHandle, 'on'); box(axesHandle, 'on');
plot(axesHandle, times, 100*states(:,3), '-', 'LineWidth', 2, 'Color', [0.2 0.2 0.2], 'DisplayName', 'wheel');
plot(axesHandle, times, 100*states(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'body');
legend(axesHandle, 'Location', 'best');
xlabel(axesHandle, 'Time [s]');
ylabel(axesHandle, 'Height from rest [cm]');
title(axesHandle, titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(max(states(:,3)) > 0.05 && max(states(:,1)) > 0.03);
assert(max(abs(states(end,:))) < 0.01);                       % settled again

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

%% TEST case: both forms equal their equations written out by hand
figNum = 20001;
titleString = sprintf('TEST case: both forms equal their equations written out by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

m = 300; k = 20000; c = 1500; mt = 25; kt = 180000;
corner = fcn_VD_fillSuspensionCorners(m, SpringRates=k, DamperRates=c, WheelMasses=mt, TireStiffnesses=kt);
ct = 2*0.04*sqrt(kt*mt);
zr = 0.01; zrDot = 0.2;
% 2 states: m*zDotDot = k*(zr - z) + c*(zrDot - zDot)
[dStatesDt, forces] = fcn_VD_suspensionQuarterCarDerivatives([0.02; -0.1], zr, zrDot, corner);
assert(max(abs(dStatesDt - [-0.1; (k*(zr - 0.02) + c*(zrDot + 0.1))/m])) < 1E-10);
assert(isnan(forces.TireForce));
% 4 states, with x' = A*x + the road's part while the tire touches the road
systemMatrix = [0 1 0 0; -k/m -c/m k/m c/m; 0 0 0 1; k/mt c/mt -(k + kt)/mt -(c + ct)/mt];
x = [0.02; -0.1; 0.012; 0.3];
[dStatesDt, forces] = fcn_VD_suspensionQuarterCarDerivatives(x, zr, zrDot, corner);
assert(max(abs(dStatesDt - (systemMatrix*x + [0; 0; 0; (kt*zr + ct*zrDot)/mt]))) < 1E-9);
assert(abs(forces.TireForce - ((m + mt)*9.81 + kt*(zr - 0.012) + ct*(zrDot - 0.3))) < 1E-9);

%% TEST case: in the air, body and wheel together fall at exactly g
figNum = 20002;
titleString = sprintf('TEST case: in the air, body and wheel together fall at exactly g');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

[dStatesDt, forces] = fcn_VD_suspensionQuarterCarDerivatives([0.5; 1; 0.45; -2], 0, 0, corner);
assert(forces.TireForce == 0);
assert(abs((m*dStatesDt(2) + mt*dStatesDt(4))/(m + mt) + 9.81) < 1E-10);

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20003;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0; 0; 0], 0, 0, corner}, 'states'; ...
	{[0; 0], [0; 0], 0, corner}, 'road'; ...
	{[0; 0], 0, 0, fcn_VD_fillSuspensionCorners([300; 300])}, 'corner'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionQuarterCarDerivatives(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionQuarterCarDerivatives:' badCalls{ith_call,2}]), ...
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

fastRates = fcn_VD_suspensionQuarterCarDerivatives(x, zr, zrDot, corner, FigNum=-1);
assert(isequal(fastRates, fcn_VD_suspensionQuarterCarDerivatives(x, zr, zrDot, corner)));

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

	%% Fails because the model has 2 or 4 states
	fcn_VD_suspensionQuarterCarDerivatives([0; 0; 0], 0, 0, corner);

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

%% fcn_INTERNAL_carOnRoad
function dStatesDt = fcn_INTERNAL_carOnRoad(states, roadNow, t, corner)
% The road under the tire at time t, and from it the car's derivatives
[roadHeight, roadHeightRate] = roadNow(t);
dStatesDt = fcn_VD_suspensionQuarterCarDerivatives(states, roadHeight, roadHeightRate, corner, FigNum=-1);
end % Ends fcn_INTERNAL_carOnRoad
