% script_test_fcn_VD_dt14dofSimulink.m
% tests fcn_VD_dt14dofSimulink.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofSimulink
%   % * First write (W156). The full comparison with MATLAB is
%   %   script_compare_dt14dof_MATvsSIM
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt14dofSimulink
%   % * TEST 20007: a car with swing arms (W157)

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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a left turn at 20 m/s
figNum = 10001;
titleString = sprintf('DEMO case: a left turn at 20 m/s');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% 1. The car: a 2013 Prius
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);

% 2. Where it starts: [X Y Phi U V r], here at the origin, heading along X, 20 m/s
initialStates = [0 0 0 20 0 0];

% 3. The steering over time: [t steering torque], in s, rad and N*m. Straight for
%    1 s, then 2 degrees to the left
steering = [0 0 0; 1 0 0; 1.2 2*pi/180 0; 5 2*pi/180 0];

% The call, exactly as you would type it: results every 0.01 s, from 0 to 4 s
[states, t, inputsUsed, results] = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 4], steering, vehicleParameters, SpeedToHold=20, FigNum=figNum);

% For automatic testing only: check the results
tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');
[statesMATLAB, tMATLAB, inputsMATLAB, resultsMATLAB] = fcn_VD_dt14dofRK4(initialStates, 0.01, [0 4], steering, vehicleParameters, SpeedToHold=20);
assert(isequal(size(states), [401 24]) && isequal(size(t), [401 1]) && isequal(size(inputsUsed), [401 5]));
assert(max(abs(states - statesMATLAB), [], 'all') < tolerance && max(abs(t - tMATLAB)) < 1E-9 && max(abs(inputsUsed - inputsMATLAB), [], 'all') < tolerance);
assert(isequal(sort(fieldnames(results)), sort(fieldnames(resultsMATLAB))));          % one can take the other's place
assert(states(end,2) > 1 && states(end,13) > 0 && results.EndReason == "end of time");
assert(~isempty(findall(groot, 'Type', 'figure', 'Number', figNum)));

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

%% TEST case: on level ground, straight ahead, nothing moves but the car
figNum = 20001;
titleString = sprintf('TEST case: on level ground, straight ahead, nothing moves but the car');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

straight = [0 0 0; 10 0 0];
[states, t] = fcn_VD_dt14dofSimulink([3 4 0.5 20 0 0], 0.01, [0 1], straight, vehicleParameters);
assert(max(abs(states(:,[5 6 11:24])), [], 'all') < 1E-9);
assert(max(abs(states(:,1:2) - [3 4] - 20*t*[cos(0.5) sin(0.5)]), [], 'all') < 1E-9);

%% TEST case: a run that starts late, with inputs that start later and end early
figNum = 20002;
titleString = sprintf('TEST case: a run that starts late, with inputs that start later and end early');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% Outside their table, the inputs are 0; the results carry the caller's times
lateInputs = [3.505 0.02 100; 4.205 0.02 100];
lateCall = {[1 2 0.3 20 0 0], 0.01, [3 5], lateInputs, vehicleParameters};
[states, t, inputsUsed] = fcn_VD_dt14dofSimulink(lateCall{:});
statesMATLAB = fcn_VD_dt14dofRK4(lateCall{:});
assert(abs(t(1) - 3) < 1E-12 && abs(t(end) - 5) < 1E-9);
assert(all(inputsUsed(t < 3.5 | t > 4.21,:) == 0, 'all') && all(abs(inputsUsed(t > 3.51 & t < 4.2,1) - 0.02) < 1E-12));
assert(max(abs(states - statesMATLAB), [], 'all') < tolerance);

%% TEST case: started from all 24 states, a run can be continued
figNum = 20003;
titleString = sprintf('TEST case: started from all 24 states, a run can be continued');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

whole = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 2], steering, vehicleParameters);
secondHalf = fcn_VD_dt14dofSimulink(whole(151,:), 0.01, [1.5 2], steering, vehicleParameters);
assert(max(abs(secondHalf - whole(151:end,:)), [], 'all') < 1E-9);

%% TEST case: a car that becomes too slow for the step gives a warning that says what to do
figNum = 20004;
titleString = sprintf('TEST case: a car that becomes too slow for the step gives a warning');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

oldWarning = warning('off', 'fcn_VD_dt14dofSimulink:stepTooLong');            % tested here, so not shown
lastwarn('');
fcn_VD_dt14dofSimulink([0 0 0 5 0 0], 0.01, [0 1.5], [0 0 -300 -200 -200 -300; 5 0 -300 -200 -200 -300], vehicleParameters);
[~, warningName] = lastwarn;
warning(oldWarning);
assert(strcmp(warningName, 'fcn_VD_dt14dofSimulink:stepTooLong'));

%% TEST case: nothing is read from, or left in, the base workspace
figNum = 20005;
titleString = sprintf('TEST case: nothing is read from, or left in, the base workspace');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

evalin('base', 'deltaT = 7; stopSpeed = 1000;');                              % would ruin the run, if read
namesBefore = evalin('base', 'who');
states = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 0.5], steering, vehicleParameters);
assert(size(states,1) == 51 && evalin('base', 'deltaT') == 7);
assert(isempty(setdiff(evalin('base', 'who'), [namesBefore; {'namesBefore'}])));
evalin('base', 'clear deltaT stopSpeed');

%% TEST case: inputs that make no sense are refused, with a message saying why
figNum = 20006;
titleString = sprintf('TEST case: inputs that make no sense are refused, with a message saying why');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% The first two are checked here, the others by fcn_VD_dt14dofRK4
goodCall = {initialStates, 0.01, [0 0.1], straight, vehicleParameters};
badCalls = { ...
	{goodCall{1}, 0, goodCall{3:5}}, 'fcn_VD_dt14dofSimulink:deltaT'; ...
	{goodCall{1:2}, [1 0], goodCall{4:5}}, 'fcn_VD_dt14dofSimulink:timeInterval'; ...
	{[20 0 0 0 0 0], goodCall{2:5}}, 'fcn_VD_dt14dofRK4:tooSlow'; ...
	{goodCall{1:3}, [0 0], goodCall{5}}, 'fcn_VD_dt14dofRK4:inputsVsTime'; ...
	{goodCall{1:4}, 5}, 'fcn_VD_dt14dofRK4:vehicleParameters'; ...
	[goodCall, {'TireShape', "square"}], 'fcn_VD_dt14dofRK4:tireShape'};
for ith_call = 1:size(badCalls, 1)
	foundIdentifier = 'no error';
	try
		fcn_VD_dt14dofSimulink(badCalls{ith_call,1}{:});
	catch errorStruct
		foundIdentifier = errorStruct.identifier;
	end
	assert(strcmp(foundIdentifier, badCalls{ith_call,2}), 'Bad call %d gave "%s", expected "%s"', ith_call, foundIdentifier, badCalls{ith_call,2});
end

%% TEST case: a car with swing arms pitches less when it brakes, as in MATLAB
figNum = 20007;
titleString = sprintf('TEST case: a car with swing arms pitches less when it brakes, as in MATLAB');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

braking = [0 0 0 0 0 0; 0.2 0 -700 -350 -350 -700; 5 0 -700 -350 -350 -700];      % [t steering, torques FL RL RR FR]
armCar = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=[1.5 0.45; 1.4 0.84]);
plainStates = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 1.5], braking, vehicleParameters);
[armStates, ~, ~, armResults] = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 1.5], braking, armCar);
[armStatesMATLAB, ~, ~, armResultsMATLAB] = fcn_VD_dt14dofRK4(initialStates, 0.01, [0 1.5], braking, armCar);
assert(max(abs(armStates - armStatesMATLAB), [], 'all') < tolerance && max(abs(armResults.ArmForces - armResultsMATLAB.ArmForces), [], 'all') < tolerance);
assert(plainStates(end,15) > 0 && armStates(end,15) < 0.3*plainStates(end,15));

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

fastStates = fcn_VD_dt14dofSimulink(initialStates, 0.01, [0 0.5], steering, vehicleParameters, FigNum=-1);
assert(isequal(fastStates, states));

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

	%% Fails because the states are in dt7dof's order, so the speed is 0
	fcn_VD_dt14dofSimulink([20 0 0 0 0 0], 0.01, [0 1], straight, vehicleParameters);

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
