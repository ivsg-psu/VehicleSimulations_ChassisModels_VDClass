% script_test_fcn_VD_fillSuspensionCorners.m
% tests fcn_VD_fillSuspensionCorners.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillSuspensionCorners
%   % * First write (W190)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_fillSuspensionCorners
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

%% DEMO case: the four corners of a car, front heavier than rear
figNum = 10001;
titleString = sprintf('DEMO case: the four corners of a car, front heavier than rear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% 1. What each wheel carries of the body, kg, in the order FL RL RR FR
bodyMasses = [340; 270; 270; 340];

% The call, exactly as you would type it (1.4 Hz in front, 1.6 Hz behind):
corners = fcn_VD_fillSuspensionCorners(bodyMasses, NaturalFrequencies=[1.4; 1.6; 1.6; 1.4]);

disp(corners);

% For automatic testing only: check the results
assert(isequal(corners.BodyMasses, bodyMasses));
assert(max(abs(corners.SpringRates - bodyMasses.*(2*pi*[1.4; 1.6; 1.6; 1.4]).^2)) < 1E-9);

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

%% TEST case: one corner with the defaults has the values Sean chose
figNum = 20001;
titleString = sprintf('TEST case: one corner with the defaults has the values Sean chose');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

corner = fcn_VD_fillSuspensionCorners(306);
assert(abs(corner.SpringRates - 306*(3*pi)^2) < 1E-9 && abs(corner.DamperRates - 2*0.45*306*3*pi) < 1E-9);
assert(corner.WheelMasses == 39 && corner.TireStiffnesses == 200000 && corner.TireRadii == 0.3);
assert(abs(corner.TireDamperRates - 2*0.04*sqrt(200000*39)) < 1E-9);               % D326
% The wheel hops as fast as those of passenger cars do, 10 to 16 Hz (Q430)
wheelHopFrequency = sqrt((corner.SpringRates + corner.TireStiffnesses)/corner.WheelMasses)/(2*pi);
fprintf(1,'   wheel hop: %.1f Hz\n', wheelHopFrequency);
assert(wheelHopFrequency > 10 && wheelHopFrequency < 16);
assert(isequal(corner.TravelLimits, [-0.11 0.11]));
assert(abs(corner.SuspensionRestForces - 306*9.81) < 1E-9 && abs(corner.TireRestForces - 345*9.81) < 1E-9);
assert(abs(corner.TireRestCompressions - 345*9.81/200000) < 1E-15);

%% TEST case: given rates are used as they are, and every field has one row per wheel
figNum = 20002;
titleString = sprintf('TEST case: given rates are used as they are, and every field has one row per wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

corners = fcn_VD_fillSuspensionCorners(300*ones(6,1), SpringRates=25000, DamperRates=(1:6)'*1000, TravelLimits=[-Inf Inf]);
assert(all(corners.SpringRates == 25000) && isequal(corners.DamperRates, (1:6)'*1000));
names = fieldnames(corners);
for ith_name = 1:numel(names)
	expectedRows = 6;
	if strcmp(names{ith_name}, 'Gravity'), expectedRows = 1; end
	assert(size(corners.(names{ith_name}), 1) == expectedRows, 'Field %s has the wrong number of rows.', names{ith_name});
end

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20003;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

badCalls = { ...
	{[300 300]}, 'bodyMasses'; ...
	{[300; 0]}, 'bodyMasses'; ...
	{300, 'NaturalFrequencies', 0}, 'positive'; ...
	{[300; 300], 'SpringRates', [1; 2; 3]}, 'positive'; ...
	{300, 'WheelMasses', -1}, 'zeroOrMore'; ...
	{300, 'DamperRates', -1}, 'zeroOrMore'; ...
	{300, 'TravelLimits', [0.1 -0.1]}, 'travelLimits'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_fillSuspensionCorners(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, ['fcn_VD_fillSuspensionCorners:' badCalls{ith_call,2}]), ...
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

fastCorner = fcn_VD_fillSuspensionCorners(306, FigNum=-1);
assert(isequal(fastCorner, fcn_VD_fillSuspensionCorners(306)));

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

	%% Fails because the masses must be a column, one row per wheel
	fcn_VD_fillSuspensionCorners([300 300 300 300]);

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
