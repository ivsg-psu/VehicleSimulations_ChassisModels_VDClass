% script_test_fcn_VD_getStateNames.m
% tests fcn_VD_getStateNames.m
% Each %% section runs on its own (as fcn_DebugTools_testRepoForRelease
% runs it).

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStateNames
%   % * First write (VDCore W030)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStateNames
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStateNames
%   % * dt7dof's wheel speeds in README C5's order (W018)
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStateNames
%   % * dt14dof (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_getStateNames
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1
% Figures start with 1 (1XXXXXX: DEMO cases)

%% DEMO case: print the dt7dof state table
figNum = 10001;
titleString = sprintf('DEMO case: print the dt7dof state table');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[stateNames, stateUnits, stateDescriptions] = fcn_VD_getStateNames("dt7dof", FigNum=figNum);

% Check variable types and sizes
assert(isstring(stateNames) && isstring(stateUnits) && isstring(stateDescriptions));
assert(isequal(size(stateNames),[10 1]));
assert(isequal(size(stateUnits),[10 1]));
assert(isequal(size(stateDescriptions),[10 1]));

% Check variable values
assert(isequal(stateNames(1:3)', ["U" "V" "r"]));
assert(isequal(stateNames(8:10)', ["X" "Y" "Phi"]));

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2
% Figures start with 2 (2XXXXXX: TEST cases)

%% TEST case: every model's order, as read from each model's code
figNum = 20001;
titleString = sprintf('TEST case: every model''s order');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expected = struct( ...
	'st2dof',             ["V" "r" "X" "Y" "Phi"], ...
	'st5dof',             ["U" "V" "r" "omegaFront" "omegaRear" "X" "Y" "Phi"], ...
	'dt7dof',             ["U" "V" "r" "omegaFL" "omegaRL" "omegaRR" "omegaFR" "X" "Y" "Phi"], ... % README C5's order FL RL RR FR (W018)
	'dt14dof',            ["X" "Y" "Phi" "U" "V" "r" "omegaFL" "omegaRL" "omegaRR" "omegaFR" "z" "zDot" "roll" "rollRate" "pitch" "pitchRate" ...
		"zFL" "zFLDot" "zRL" "zRLDot" "zRR" "zRRDot" "zFR" "zFRDot"], ... % README C4 (W156)
	'kinematicPointMass', ["X" "Y" "Phi"], ...
	'kinematicBicycle',   ["X" "Y" "Phi"], ...
	'body2Global',        ["X" "Y" "Phi"], ...
	'firstOrderEngine',   "omegaMotor");
modelNames = fieldnames(expected);
for ith_model = 1:length(modelNames)
	stateNames = fcn_VD_getStateNames(modelNames{ith_model}, FigNum=[]);
	assert(isequal(stateNames', expected.(modelNames{ith_model})), ...
		'State order of %s changed', modelNames{ith_model});
end

%% TEST case: the st2dof order agrees with fcn_VD_st2dofStatesToStruct
figNum = 20002;
titleString = sprintf('TEST case: st2dof agrees with fcn_VD_st2dofStatesToStruct');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

stateNames = fcn_VD_getStateNames("st2dof");
states = [0.1 0.2 3 4 0.5];
vehicleState = fcn_VD_st2dofStatesToStruct(states, 20);
for ith_state = 1:length(stateNames)
	assert(isequal(vehicleState.(stateNames(ith_state)), states(ith_state)));
end

%% TEST case: the number of states agrees with each simulation's output
figNum = 20003;
titleString = sprintf('TEST case: number of states agrees with the RK4 functions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
[stateTrajectory, ~] = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 0.1], [0 0; 1 0], vehicleParameters, 20, -1);
assert(size(stateTrajectory,2)==length(fcn_VD_getStateNames("st2dof")));
[stateTrajectory, ~] = fcn_VD_body2GlobalCoordinatesRK4([0 0 0], 0.01, [0 0.1], [0 0; 1 0], struct('U',20), -1);
assert(size(stateTrajectory,2)==length(fcn_VD_getStateNames("body2Global")));

%% TEST case: case of the model name does not matter
figNum = 20004;
titleString = sprintf('TEST case: model name in any case');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_getStateNames("ST5DOF"), fcn_VD_getStateNames("st5dof")));
assert(isequal(fcn_VD_getStateNames('KinematicBicycle'), fcn_VD_getStateNames("kinematicBicycle")));

%% TEST case: every state name is in README C6 (the one list of names)
figNum = 20006;
fprintf(1,'Figure %.0f: TEST case: every state name is in README C6\n',figNum);

% Names in backticks on the README's C6 line
readmeLines = splitlines(fileread(fullfile(pwd,'README.md')));
c6Line = readmeLines{find(startsWith(strtrim(readmeLines), '- C6.'), 1)};
c6Names = string(regexp(c6Line, '`([A-Za-z0-9]+)`', 'tokens'));
% Names allowed although not in C6 (none now; VDCore Q091 added omegaMotor)
notYetInC6 = strings(0,1);

modelNames = ["st2dof" "st5dof" "dt7dof" "dt14dof" "kinematicPointMass" "kinematicBicycle" "body2Global" "firstOrderEngine"];
for ith_model = 1:length(modelNames)
	stateNames = fcn_VD_getStateNames(modelNames(ith_model));
	for ith_state = 1:length(stateNames)
		assert(ismember(stateNames(ith_state), c6Names) || ismember(stateNames(ith_state), notYetInC6), ...
			'State %s of %s is not in README C6', stateNames(ith_state), modelNames(ith_model));
	end
end

%% TEST case: unknown model gives a clear error
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: unknown model gives a clear error\n',figNum);
try
	fcn_VD_getStateNames("st3dof");
	error('script_test:noError','An unknown model did not give an error');
catch errorCaught
	assert(strcmp(errorCaught.identifier,'fcn_VD_getStateNames:unknownModel'));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8
% Figures start with 8 (8XXXXXX: FAST cases)

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
stateNames = fcn_VD_getStateNames("st5dof", FigNum=[]);
assert(length(stateNames)==8);

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
stateNames = fcn_VD_getStateNames("st5dof", FigNum=-1);
assert(length(stateNames)==8);

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG

%% Fail conditions
if 1==0
	%% An unknown model name gives its own error
	fcn_VD_getStateNames("st3dof");
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
