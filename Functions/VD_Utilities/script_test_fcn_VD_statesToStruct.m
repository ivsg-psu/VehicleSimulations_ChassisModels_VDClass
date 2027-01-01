% script_test_fcn_VD_statesToStruct.m
% tests fcn_VD_statesToStruct.m
% Each %% section runs on its own (as fcn_DebugTools_testRepoForRelease
% runs it).

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_statesToStruct
%   % * First write (VDCore W030)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_statesToStruct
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

%% DEMO case: one st5dof state vector
figNum = 10001;
titleString = sprintf('DEMO case: one st5dof state vector');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

states = [20 0.5 0.1 60 61 100 200 0.3];
vehicleState = fcn_VD_statesToStruct(states, "st5dof");

% Check variable types
assert(isstruct(vehicleState));

% Check variable values: each name has its own number
assert(vehicleState.U==20 && vehicleState.V==0.5 && vehicleState.r==0.1);
assert(vehicleState.omegaFront==60 && vehicleState.omegaRear==61);
assert(vehicleState.X==100 && vehicleState.Y==200 && vehicleState.Phi==0.3);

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

%% TEST case: a column vector gives the same as a row
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: column same as row\n',figNum);
states = [1 2 3 4 5 6 7 8 9 10];
assert(isequal(fcn_VD_statesToStruct(states, "dt7dof"), fcn_VD_statesToStruct(states', "dt7dof")));

%% TEST case: a whole history, from the st2dof simulation
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: st2dof history\n',figNum);
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
[stateTrajectory, t] = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 1], [0 0.05; 1 0.05], vehicleParameters, 20, -1);
vehicleState = fcn_VD_statesToStruct(stateTrajectory, "st2dof");
assert(isequal(size(vehicleState.Phi), size(t)));
assert(isequal(vehicleState.V,   stateTrajectory(:,1)));
assert(isequal(vehicleState.r,   stateTrajectory(:,2)));
assert(isequal(vehicleState.X,   stateTrajectory(:,3)));
assert(isequal(vehicleState.Y,   stateTrajectory(:,4)));
assert(isequal(vehicleState.Phi, stateTrajectory(:,5)));

%% TEST case: same names as fcn_VD_st2dofStatesToStruct, for one vector
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: agrees with fcn_VD_st2dofStatesToStruct\n',figNum);
states = [0.1 0.2 3 4 0.5];
vehicleState = fcn_VD_statesToStruct(states, "st2dof");
vehicleStateOld = fcn_VD_st2dofStatesToStruct(states, 20);
vehicleStateOld = rmfield(vehicleStateOld, 'U'); % U is an input in st2dof
assert(isequal(vehicleState, vehicleStateOld));

%% TEST case: wrong number of states gives a clear error
figNum = 20004;
fprintf(1,'Figure %.0f: TEST case: wrong number of states\n',figNum);
try
	fcn_VD_statesToStruct([1 2 3 4], "st2dof");
	error('script_test:noError','A wrong-size input did not give an error');
catch errorCaught
	assert(strcmp(errorCaught.identifier,'fcn_VD_statesToStruct:wrongSize'));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8
% Figures start with 8 (8XXXXXX: FAST cases)

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
vehicleState = fcn_VD_statesToStruct([1 2 3], "kinematicBicycle", FigNum=[]);
assert(vehicleState.Phi==3);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
vehicleState = fcn_VD_statesToStruct([1 2 3], "kinematicBicycle", FigNum=-1);
assert(vehicleState.Phi==3);
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

%% BUG

%% Fail conditions
if 1==0
	%% Wrong number of states
	fcn_VD_statesToStruct([1 2 3 4], "st2dof");
end

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
