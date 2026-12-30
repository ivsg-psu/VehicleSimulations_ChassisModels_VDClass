% script_test_fcn_VD_suspensionTireForces.m
% tests fcn_VD_suspensionTireForces.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionTireForces
%   % * First write (W190)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_suspensionTireForces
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

%% DEMO case: a tire in the air, just touching, at rest and squeezed
figNum = 10001;
titleString = sprintf('DEMO case: a tire in the air, just touching, at rest and squeezed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf(figHandle);

% 1. The tire of one corner that carries 306 kg of body and its own 39 kg
corner = fcn_VD_fillSuspensionCorners(306);

% 2. The road's height minus the wheel's, from rest, in m, and its rate
roadAboveWheels = [-0.05; -corner.TireRestCompressions; 0; 0.02];
roadAboveWheelRates = [0; 0; 0; 0];

% The call, exactly as you would type it:
[tireForces, compressions, isAirborne] = fcn_VD_suspensionTireForces(roadAboveWheels, roadAboveWheelRates, corner, FigNum=figNum);

title(findobj(figHandle,'Type','axes'), titleString, 'Interpreter','none');

% For automatic testing only: check the results
assert(max(abs(tireForces - [0; 0; 345*9.81; 345*9.81 + 4000])) < 1E-6);
assert(compressions(1) == 0 && isAirborne(1) && ~isAirborne(3));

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

%% TEST case: the road pushes and never pulls
figNum = 20001;
titleString = sprintf('TEST case: the road pushes and never pulls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

corner = fcn_VD_fillSuspensionCorners(306);
% Squeezed 1 mm but let go fast: spring and damper together would pull
barelySqueezed = 0.001 - corner.TireRestCompressions;
[force, compression, isAirborne] = fcn_VD_suspensionTireForces(barelySqueezed, -5, corner);
assert(force == 0 && abs(compression - 0.001) < 1E-12 && ~isAirborne);
% In the air, however fast the road comes nearer
assert(fcn_VD_suspensionTireForces(-0.1, 50, corner) == 0);
% The damper adds while it is squeezed further
assert(abs(fcn_VD_suspensionTireForces(0, 0.5, corner) - (345*9.81 + 0.5*2*0.04*sqrt(200000*39))) < 1E-6);

%% TEST case: four wheels in one call give the same as four calls
figNum = 20002;
titleString = sprintf('TEST case: four wheels in one call give the same as four calls');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

bodyMasses = [340; 270; 260; 350];
stiffnesses = [200000; 180000; 180000; 210000];
roadAboveWheels = [0.01; -0.05; 0; -0.005];
rates = [0.3; 0.2; -0.1; -0.4];
together = fcn_VD_suspensionTireForces(roadAboveWheels, rates, fcn_VD_fillSuspensionCorners(bodyMasses, TireStiffnesses=stiffnesses));
for ith_wheel = 1:4
	oneCorner = fcn_VD_fillSuspensionCorners(bodyMasses(ith_wheel), TireStiffnesses=stiffnesses(ith_wheel));
	assert(fcn_VD_suspensionTireForces(roadAboveWheels(ith_wheel), rates(ith_wheel), oneCorner) == together(ith_wheel));
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20003;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[0 0], 0, corner}, 'roadAboveWheels'; ...
	{[0; 0], NaN, corner}, 'roadAboveWheelRates'; ...
	{0, 0, 5}, 'corners'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_suspensionTireForces(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_suspensionTireForces:' badCalls{ith_call,2}]), ...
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

fastForce = fcn_VD_suspensionTireForces(0.01, 0.3, corner, FigNum=-1);
assert(isequal(fastForce, fcn_VD_suspensionTireForces(0.01, 0.3, corner)));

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

	%% Fails because heights and rates must be equally long
	fcn_VD_suspensionTireForces([0; 0], 0, corner);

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
