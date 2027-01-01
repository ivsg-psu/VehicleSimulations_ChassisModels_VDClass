% script_test_fcn_VD_st2dofSimulink.m
% tests fcn_VD_st2dofSimulink.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st2dofSimulink
%
% 2026_11_12 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_st2dofSimulink
%   % * First write of function
%   % * Used script_test_fcn_VD_kinematicBicycleModelSimulink as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * Test 20001 now asserts MATLAB and Simulink agree within 1E-6
%   %   (W047: the st2dof models switched from ode3 to ode4)
%   % * New test 20002: the same check for every standard test case
%   %   (fcn_VD_fillStandardTestCase, W055) at 3, 20 and 25 deg
%   % * Tolerance from fcn_VD_getTestTolerances (W058)
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * States read by name (vehicleMATLAB.Y), not by column number (W006)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * TEST 20003: time steps of 0.005 and 0.02 s (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st2dofSimulink
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_11_12 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: basic call
figNum = 10001;
titleString = sprintf('DEMO case: basic call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 0;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = [];
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1);
assert(size(stateTrajectory,2)==5);
assert(size(t,1)==size(stateTrajectory,1));
assert(size(t,2)==1);
assert(size(steeringUsed,1)==size(stateTrajectory,1));
assert(size(steeringUsed,2)==1);

% Check variable values
% (too complex to check)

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

%% TEST case: compare with MATLAB
figNum = 20001;
titleString = sprintf('DEMO case: compare with MATLAB');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 0;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = [];
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1);
assert(size(stateTrajectory,2)==5);
assert(size(t,1)==size(stateTrajectory,1));
assert(size(t,2)==1);
assert(size(steeringUsed,1)==size(stateTrajectory,1));
assert(size(steeringUsed,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

% Call the MATLAB function
stateTrajectorySimulink = stateTrajectory;
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofRK4(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (figNum)); %#ok<ASGLU>

% Check that MATLAB (RK4) and Simulink (ode4, the same method) agree.
% Until 2026-12-02 the Simulink model used ode3, which gave differences
% up to 2.3E-5; with ode4 they agree to round-off (W047). The tolerance
% comes from fcn_VD_getTestTolerances (README guideline D2).
numCompare = min(size(stateTrajectory,1), size(stateTrajectorySimulink,1));
maxDifference = max(abs(stateTrajectory(1:numCompare,:) - stateTrajectorySimulink(1:numCompare,:)), [], 'all');
fprintf(1,'Max difference MATLAB vs Simulink, all states: %.3e\n', maxDifference);
assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));

%% TEST case: MATLAB and Simulink agree for every steering test case
figNum = 20002;
titleString = sprintf('TEST case: MATLAB and Simulink agree for every steering test case');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Every standard test case at every standard amplitude, from the one
% helper (README guideline D1): zero, constant, single sine, repeated
% sine, PRBS; 3, 20 and 25 deg; the Prius at 20 m/s.
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
[~, allCaseNames, allAmplitudesDegrees] = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
for ith_case = 1:numel(allCaseNames)
	for amplitude = allAmplitudesDegrees
		testCase = fcn_VD_fillStandardTestCase(allCaseNames{ith_case}, AmplitudeDegrees=amplitude, FigNum=-1);
		inputsVsTime = fcn_VD_steeringApplyRateLimit(testCase.SteeringInputsVsTime, ([]), (-1));

		stateTrajectorySimulink = ...
			fcn_VD_st2dofSimulink(initialStates, testCase.DeltaT, testCase.TimeInterval, inputsVsTime, testCase.VehicleParameters, testCase.U, (-1));
		stateTrajectoryMATLAB = ...
			fcn_VD_st2dofRK4(initialStates, testCase.DeltaT, testCase.TimeInterval, inputsVsTime, testCase.VehicleParameters, testCase.U, (-1));

		% The trajectories must move, except with zero steering (a test
		% that compares two zeros proves nothing)
		if ~strcmp(testCase.CaseName,'zero')
			vehicleMATLAB = fcn_VD_statesToStruct(stateTrajectoryMATLAB, 'st2dof', FigNum=-1);   % the states by name
			assert(max(abs(vehicleMATLAB.Y))>0);
		end

		numCompare = min(size(stateTrajectoryMATLAB,1), size(stateTrajectorySimulink,1));
		maxDifference = max(abs(stateTrajectoryMATLAB(1:numCompare,:) - stateTrajectorySimulink(1:numCompare,:)), [], 'all');
		fprintf(1,'   %-22s: max difference MATLAB vs Simulink %.3e\n', testCase.Name, maxDifference);
		assert(maxDifference < fcn_VD_getTestTolerances('MATLABvsSimulink'));

		if strcmp(testCase.CaseName,'zero')
			break  % the amplitude does not change the zero case
		end
	end
end

%% TEST case: other time steps, against MATLAB
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: time steps of 0.005 and 0.02 s (no plot)\n',figNum);
testCase = fcn_VD_fillStandardTestCase("singleSine", FigNum=-1);
for thisStep = [0.005 0.02]
	[statesMATLAB, timeMATLAB] = fcn_VD_st2dofRK4([0 0 0 0 0], thisStep, testCase.TimeInterval, testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
	[statesSimulink, timeSimulink] = fcn_VD_st2dofSimulink([0 0 0 0 0], thisStep, testCase.TimeInterval, testCase.SteeringInputsVsTime, testCase.VehicleParameters, testCase.U, -1);
	assert(max(abs(timeMATLAB - timeSimulink)) < 1E-9);
	assert(max(abs(statesMATLAB - statesSimulink), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));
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
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 0;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = [];
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, ([]));


% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1);
assert(size(stateTrajectory,2)==5);
assert(size(t,1)==size(stateTrajectory,1));
assert(size(t,2)==1);
assert(size(steeringUsed,1)==size(stateTrajectory,1));
assert(size(steeringUsed,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 0;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = [];
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

% Call the function
[stateTrajectory, t, steeringUsed] = ...
	fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));


% Check variable types
assert(isnumeric(stateTrajectory));
assert(isnumeric(t));
assert(isnumeric(steeringUsed));

% Check variable sizes
assert(size(stateTrajectory,1)>=1);
assert(size(stateTrajectory,2)==5);
assert(size(t,1)==size(stateTrajectory,1));
assert(size(t,2)==1);
assert(size(steeringUsed,1)==size(stateTrajectory,1));
assert(size(steeringUsed,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set the simulation time/state arguments
initialStates = [0 0 0 0 0]; % [V r X Y phi] in [m/s], [rad/sec], [m],[m],[rad]
deltaT = 0.01; % Units are [sec]
startTime = 0;
endTime = 4.5;
timeInterval = [startTime endTime];  % Units are [sec]

% Set the input arguments
rng(0);
testCaseID = 0;
testCaseOptions = [];
simulationTimes = [];
steeringInputsVsTime = fcn_VD_steeringFillTestCase( (testCaseID), (testCaseOptions), (simulationTimes), (-1));
rateLimitInDegPerSec = [];
inputsVsTime = fcn_VD_steeringApplyRateLimit(steeringInputsVsTime, (rateLimitInDegPerSec), (-1));

% Set up parameters
vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % Forward velocity, in m/s

Niterations = 5;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	[stateTrajectory, t, steeringUsed] = ...
		fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, ([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	[stateTrajectory, t, steeringUsed] = ...
		fcn_VD_st2dofSimulink(initialStates, deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));

end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
