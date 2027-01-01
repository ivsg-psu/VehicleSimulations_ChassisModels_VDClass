% script_test_fcn_VD_dt7dofPathFollowing.m
% tests fcn_VD_dt7dofPathFollowing.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofPathFollowing
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofPathFollowing
%   % * First write (W146)
%   % * The actuator runs last 2 s (1 s before): with the driver's smaller
%   %   gain (W154) the car has hardly begun to steer after 1 s
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofPathFollowing
%   % * TEST 20004: Simulink at 0.005 and 0.02 s (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofPathFollowing
%   % * Section titles and header as in the IVSG template; same code (W189)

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

fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a four-wheel car follows a path, in MATLAB
figNum = 10001;
titleString = sprintf('DEMO case: a four-wheel car follows a path, in MATLAB');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Inputs: which tool runs it ("MATLAB" or "Simulink"), and how long [s]
results = fcn_VD_dt7dofPathFollowing("MATLAB", 6, FigNum=figNum);
title(titleString, 'Interpreter','none');

assert(isequal(size(results.Pose), [601 3]));
assert(isequal(size(results.Delta), [601 4]));
assert(isequal(size(results.States), [601 9]));
% The car really turns, and the wheels get the driver's angle itself
assert(max(abs(results.Pose(:,2))) > 1);
assert(isequal(results.Delta(:,1), results.SteeringCommanded));
% Only the front wheels steer (FL RL RR FR)
assert(isequal(results.Delta(:,1), results.Delta(:,4)));
assert(~any(results.Delta(:,[2 3]), 'all'));

%% DEMO case: the same drive in Simulink, with a steering actuator
fprintf(1,'Figure 10002: DEMO case: with a steering actuator, in Simulink (no plot)\n');

% A first-order steering actuator, with its default time constant
actuator = struct('Function', @fcn_VD_controllerSubsystemSteeringFirstOrder, ...
	'Parameters', fcn_VD_controllerSubsystemSteeringFirstOrder("defaults"));
results = fcn_VD_dt7dofPathFollowing("Simulink", 2, SteeringSubsystem=actuator);
assert(isequal(size(results.Pose), [201 3]));
assert(max(abs(results.Delta(:,1) - results.SteeringCommanded)) > 1E-3);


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

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: MATLAB and Simulink agree (6 s in script_compare_dt7dofPathFollowing_MATvsSIM)
fprintf(1,'Figure 20001: TEST case: MATLAB and Simulink agree (no plot)\n');
resultsMATLAB = fcn_VD_dt7dofPathFollowing("MATLAB", 2, SteeringSubsystem=actuator);
assert(isequal(sort(fieldnames(resultsMATLAB)), sort(fieldnames(results))));
for fieldName = ["Time" "Pose" "States" "SteeringCommanded" "Delta" "Alpha" "Kappa" "Fz" "Fx" "Fy"]
	assert(max(abs(resultsMATLAB.(fieldName) - results.(fieldName)), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));
end

%% TEST case: one run does not change the next
fprintf(1,'Figure 20002: TEST case: no memory between runs (no plot)\n');
assert(isequal(fcn_VD_dt7dofPathFollowing("MATLAB", 1), fcn_VD_dt7dofPathFollowing("MATLAB", 1)));

%% TEST case: MATLAB and Simulink agree at other time steps too
fprintf(1,'Figure 20004: TEST case: time steps of 0.005 and 0.02 s (no plot)\n');
for thisStep = [0.005 0.02]
	resultsMATLAB = fcn_VD_dt7dofPathFollowing("MATLAB", 2, DeltaT=thisStep);
	resultsSimulink = fcn_VD_dt7dofPathFollowing("Simulink", 2, DeltaT=thisStep);
	assert(numel(resultsSimulink.Time) == round(2/thisStep) + 1);
	for fieldName = ["Time" "Pose" "States" "SteeringCommanded" "Delta" "Alpha" "Kappa" "Fz" "Fx" "Fy"]
		assert(max(abs(resultsMATLAB.(fieldName) - resultsSimulink.(fieldName)), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));
	end
end

%% TEST case: a wrong tool name stops with a clear error
fprintf(1,'Figure 20003: TEST case: clear errors (no plot)\n');
wrongCalls = {@() fcn_VD_dt7dofPathFollowing("Excel", 1), 'fcn_VD_dt7dofPathFollowing:toolName'};
for ith_call = 1:size(wrongCalls,1)
	errorID = '';
	try
		wrongCalls{ith_call,1}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, wrongCalls{ith_call,2}));
end


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8
% Figures start with 8 (8XXXXXX: FAST cases)


%% Basic fast mode: the same answer, no figure
figNum = 80001;
fprintf(1,'Figure %.0f: FAST mode\n',figNum);
assert(isequal(fcn_VD_dt7dofPathFollowing("MATLAB", 0.5, FigNum=-1), fcn_VD_dt7dofPathFollowing("MATLAB", 0.5)));
assert(isempty(findall(groot, 'Type', 'figure', 'Number', figNum)));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

%% Fail conditions
if 1==0
	% Not a tool this function knows
	fcn_VD_dt7dofPathFollowing("Excel", 1);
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

% (none)
