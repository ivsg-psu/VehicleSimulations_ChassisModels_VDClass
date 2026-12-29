% script_test_fcn_VD_suspensionForces.m
% tests fcn_VD_suspensionForces.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionForces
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

%% DEMO case: a spring pressed shorter and shorter, into its rubber stop
figNum = 10001;
titleString = sprintf('DEMO case: a spring pressed shorter and shorter, into its rubber stop');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The spring, damper and stops of one corner that carries 306 kg
corner = fcn_VD_fillSuspensionCorners(306);

% 2. How much longer than at rest it is, in m, and how fast that changes
elongations = [0; -0.05; -0.10; -0.112];
elongationRates = [0; 0; 0; 0];

% The call, exactly as you would type it:
[suspensionForces, isAtStops] = fcn_VD_suspensionForces(elongations, elongationRates, corner, FigNum=figNum);

title(findobj(figHandle,'Type','axes'), titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(all(diff(suspensionForces) > 0));
assert(isequal(isAtStops, [false; false; false; true]));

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

%% TEST case: at rest it carries the body, and off rest it follows spring and damper by hand
figNum = 20001;
titleString = sprintf('TEST case: at rest it carries the body, and off rest it follows spring and damper by hand');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

corner = fcn_VD_fillSuspensionCorners(300, SpringRates=20000, DamperRates=1500);
assert(abs(fcn_VD_suspensionForces(0, 0, corner) - 300*9.81) < 1E-9);
assert(abs(fcn_VD_suspensionForces(0.02, -0.3, corner) - (300*9.81 - 400 + 450)) < 1E-9);

%% TEST case: the rubber stops push back at both ends, and their damper works only while pressed further
figNum = 20002;
titleString = sprintf('TEST case: the rubber stops push back at both ends, and their damper works only while pressed further');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

plain = @(elongation, rate) 300*9.81 - 20000*elongation - 1500*rate;
% Too short, 2 mm into the stop, pressed further at 0.1 m/s, then let go
assert(abs(fcn_VD_suspensionForces(-0.112, -0.1, corner) - (plain(-0.112, -0.1) + 2000 + 200)) < 1E-6);
assert(abs(fcn_VD_suspensionForces(-0.112, 0.1, corner) - (plain(-0.112, 0.1) + 2000)) < 1E-6);
% Too long, the same the other way
assert(abs(fcn_VD_suspensionForces(0.112, 0.1, corner) - (plain(0.112, 0.1) - 2000 - 200)) < 1E-6);
assert(abs(fcn_VD_suspensionForces(0.112, -0.1, corner) - (plain(0.112, -0.1) - 2000)) < 1E-6);
% No stops
noStops = fcn_VD_fillSuspensionCorners(300, SpringRates=20000, DamperRates=1500, TravelLimits=[-Inf Inf]);
[force, isAtStop] = fcn_VD_suspensionForces(-0.5, 0, noStops);
assert(abs(force - plain(-0.5, 0)) < 1E-9 && ~isAtStop);

%% TEST case: four wheels in one call give the same as four calls
figNum = 20003;
titleString = sprintf('TEST case: four wheels in one call give the same as four calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bodyMasses = [340; 270; 260; 350];
limits = [-0.10 0.12; -0.08 0.08; -0.11 0.11; -0.05 0.05];
elongations = [0.01; -0.09; 0.03; 0.06];
elongationRates = [-0.2; -0.4; 0.1; 0.3];
together = fcn_VD_suspensionForces(elongations, elongationRates, fcn_VD_fillSuspensionCorners(bodyMasses, TravelLimits=limits));
for ith_wheel = 1:4
	oneCorner = fcn_VD_fillSuspensionCorners(bodyMasses(ith_wheel), TravelLimits=limits(ith_wheel,:));
	assert(fcn_VD_suspensionForces(elongations(ith_wheel), elongationRates(ith_wheel), oneCorner) == together(ith_wheel));
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20004;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 0], 0, corner}, 'elongations'; ...
	{[0; 0], 0, corner}, 'elongationRates'; ...
	{0, 0, 5}, 'corners'; ...
	{[0; 0; 0], [0; 0; 0], fcn_VD_fillSuspensionCorners([300; 300])}, 'corners'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionForces(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionForces:' badCalls{ith_call,2}]), ...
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

fastForce = fcn_VD_suspensionForces(0.02, -0.3, corner, FigNum=-1);
assert(isequal(fastForce, fcn_VD_suspensionForces(0.02, -0.3, corner)));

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

	%% Fails because the corners have not been filled
	fcn_VD_suspensionForces(0, 0, struct());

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
