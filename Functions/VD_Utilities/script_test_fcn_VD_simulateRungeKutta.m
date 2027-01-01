% script_test_fcn_VD_simulateRungeKutta.m
% tests fcn_VD_simulateRungeKutta.m

% REVISION HISTORY:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateRungeKutta
%   % * First write of the script (W057)
%   % * Each section makes its own inputs, so it passes when run alone
%   %   (fcn_DebugTools_testRepoForRelease runs sections one at a
%   %   time). VDCore W065.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateRungeKutta
%   % * TEST 20004, 20005 and three fail conditions for MultipleRuns
%   %   (K runs at once, D044)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateRungeKutta
%   % * TEST 20006: one step per call inside a for loop (closed loop, as
%   %   the old dt7dof/st5dof test scripts now use it, W005): same numbers
%   %   as fcn_VD_RungeKutta, and exactly 4 derivative calls per step in
%   %   fast mode
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_simulateRungeKutta
%   % * The error checks are now a TEST case (W189)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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

%% DEMO case: exponential decay, dy/dt = -y
figNum = 10001;
titleString = sprintf('DEMO case: exponential decay, dy/dt = -y');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

simulationTimes = (0:0.01:1)';
[stateHistory, timeHistory] = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, simulationTimes, FigNum=figNum);

% Check variable types
assert(isnumeric(stateHistory));
assert(isnumeric(timeHistory));

% Check variable sizes
assert(isequal(size(stateHistory),[length(simulationTimes) 1]));
assert(isequal(timeHistory, simulationTimes));

% Check variable values: RK4 with dt = 0.01 is accurate to about 1E-10 here
assert(max(abs(stateHistory - exp(-simulationTimes))) < 1E-8);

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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: two states, harmonic oscillator, uneven time steps
figNum = 20001;
titleString = sprintf('TEST case: two states, harmonic oscillator, uneven time steps');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

% y1' = y2, y2' = -y1, from [1; 0]: y1 = cos(t), y2 = -sin(t)
simulationTimes = sort([(0:0.01:2*pi)'; 0.005; 1.234]);
stateHistory = fcn_VD_simulateRungeKutta(@(t,y,u) [y(2); -y(1)], [1; 0], simulationTimes, FigNum=figNum);

assert(isequal(size(stateHistory),[length(simulationTimes) 2]));
assert(max(abs(stateHistory - [cos(simulationTimes) -sin(simulationTimes)]),[],'all') < 1E-8);
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: same numbers as fcn_VD_RungeKutta, step by step
figNum = 20002;
titleString = sprintf('TEST case: same numbers as fcn_VD_RungeKutta, step by step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A time-dependent, input-dependent derivative
derivativeWithInput = @(t,y,u) [y(2); -2*y(1) + sin(3*t) + u];
simulationTimes = (0:0.02:3)';
inputsVsTime = 0.5*cos(simulationTimes);
stateHistoryNew = fcn_VD_simulateRungeKutta(derivativeWithInput, [0.3; -0.1], simulationTimes, Inputs=inputsVsTime);

% The same thing with the one-step solver, the way the models' RK4
% functions loop today
stateHistoryOld = nan(length(simulationTimes),2);
currentStates = [0.3; -0.1];
stateHistoryOld(1,:) = currentStates';
for ith_time = 1:length(simulationTimes)-1
	thisInput = inputsVsTime(ith_time);
	[~, currentStates] = fcn_VD_RungeKutta(@(t,y) derivativeWithInput(t,y,thisInput), ...
		currentStates, simulationTimes(ith_time), simulationTimes(ith_time+1)-simulationTimes(ith_time), -1);
	stateHistoryOld(ith_time+1,:) = currentStates';
end
assert(max(abs(stateHistoryNew - stateHistoryOld),[],'all') < 1E-14);

%% TEST case: same result as fcn_VD_st2dofRK4 (a vehicle model)
figNum = 20003;
titleString = sprintf('TEST case: same result as fcn_VD_st2dofRK4 (a vehicle model)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicleParametersFile = fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat');
vehicleParameters = fcn_VD_getStudentVehicle((vehicleParametersFile), (-1));
U = 20; % m/s
deltaT = 0.01;
timeInterval = [0 4.5];
simulationTimes = (timeInterval(1):deltaT:timeInterval(2))';
steeringRadians = (3*pi/180)*sin((2*pi/3)*simulationTimes); % 3 deg sine, 3 s period
inputsVsTime = [simulationTimes steeringRadians];

% The model function (since 2026_12_02 it uses fcn_VD_simulateRungeKutta)
[stateTrajectoryModel, ~, steeringUsed] = fcn_VD_st2dofRK4([0 0 0 0 0], deltaT, timeInterval, inputsVsTime, vehicleParameters, U, (-1));

% The loop fcn_VD_st2dofRK4 had before 2026_12_02, written out here as the
% reference: states as a 1x5 row [V r X Y Phi], one fcn_VD_RungeKutta step
% per time, steering held over each step.
stateTrajectoryOld = nan(length(simulationTimes),5);
currentStates = [0 0 0 0 0];
for ith_time = 1:length(simulationTimes)
	stateTrajectoryOld(ith_time,:) = currentStates;
	thisSteering = steeringUsed(ith_time,1);
	[~, currentStates] = fcn_VD_RungeKutta( ...
		@(t,y) fcn_VD_st2dofDerivatives(y, thisSteering, vehicleParameters, U, (-1)), ...
		currentStates, simulationTimes(ith_time), deltaT, -1);
end

% The new solver called directly, states as a 5x1 column. The st2dof
% derivative still works on rows, so this wrapper turns the column into a
% row and back.
st2dofColumnDerivative = @(t,y,u) fcn_VD_st2dofDerivatives(y', u, vehicleParameters, U, (-1))';
stateHistoryNew = fcn_VD_simulateRungeKutta(st2dofColumnDerivative, zeros(5,1), simulationTimes, Inputs=steeringUsed);

assert(isequal(size(stateHistoryNew), size(stateTrajectoryOld)));
assert(max(abs(stateHistoryNew - stateTrajectoryOld),[],'all') < 1E-12);
assert(max(abs(stateTrajectoryModel - stateTrajectoryOld),[],'all') < 1E-12);

%% TEST case: K runs at once equal K single runs (MultipleRuns, D044)
figNum = 20004;
titleString = sprintf('TEST case: K runs at once equal K single runs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A forced, damped oscillator: x'' = -x - 0.3 x' + u, with a different
% starting state AND a different input history for every run. The
% derivative is written once for all columns (u is K x 1, one row per run).
oscillator = @(t,y,u) [y(2,:); -y(1,:) - 0.3*y(2,:) + u(:,1)'];
simulationTimes = [0; cumsum(0.01 + 0.02*rand(RandStream('mt19937ar','Seed',2),150,1))];   % uneven steps
Nruns = 7;
randomStream = RandStream('mt19937ar','Seed',3);
initialStatesAll = randn(randomStream, 2, Nruns);
inputsAll = reshape(sin(simulationTimes*(1:Nruns)), numel(simulationTimes), 1, Nruns);   % N x 1 x K
stateHistoryAll = fcn_VD_simulateRungeKutta(oscillator, initialStatesAll, simulationTimes, Inputs=inputsAll, MultipleRuns=true);
assert(isequal(size(stateHistoryAll), [numel(simulationTimes) 2 Nruns]));
worstDifference = 0;
for ith_run = 1:Nruns
	stateHistoryOne = fcn_VD_simulateRungeKutta(oscillator, initialStatesAll(:,ith_run), simulationTimes, Inputs=inputsAll(:,:,ith_run));
	worstDifference = max(worstDifference, max(abs(stateHistoryAll(:,:,ith_run) - stateHistoryOne), [], 'all'));
end
fprintf(1,'   largest difference, %d runs at once vs one at a time: %.2g\n', Nruns, worstDifference);
assert(worstDifference < 1E-12);

%% TEST case: shared inputs, and K = 1 gives the old answer
figNum = 20005;
titleString = sprintf('TEST case: MultipleRuns with shared inputs, and with K = 1');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

oscillator = @(t,y,u) [y(2,:); -y(1,:) - 0.3*y(2,:) + u(1)];
simulationTimes = (0:0.02:3)';
sharedInputs = cos(simulationTimes);                       % N x 1, the same for every run
initialStatesAll = [1 0 -2; 0 1 0.5];
stateHistoryAll = fcn_VD_simulateRungeKutta(oscillator, initialStatesAll, simulationTimes, Inputs=sharedInputs, MultipleRuns=true);
for ith_run = 1:3
	stateHistoryOne = fcn_VD_simulateRungeKutta(oscillator, initialStatesAll(:,ith_run), simulationTimes, Inputs=sharedInputs);
	assert(max(abs(stateHistoryAll(:,:,ith_run) - stateHistoryOne), [], 'all') < 1E-12);
end
% One run with MultipleRuns: N x n x 1, which is N x n, the same numbers
stateHistoryK1 = fcn_VD_simulateRungeKutta(oscillator, [1; 0], simulationTimes, Inputs=sharedInputs, MultipleRuns=true);
stateHistoryOld = fcn_VD_simulateRungeKutta(oscillator, [1; 0], simulationTimes, Inputs=sharedInputs);
assert(isequal(stateHistoryK1, stateHistoryOld));

%% TEST case: one step per call inside a for loop (closed loop, W005)
figNum = 20006;
titleString = sprintf('TEST case: one step per call inside a for loop (closed loop)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A closed loop: the input is recomputed from the states before every step,
% so the time stepping is a for loop and the solver takes one step per call
% (as the old dt7dof/st5dof test scripts and fcn_VD_st2dofClosedLoopRK4
% do). This must give the same numbers as fcn_VD_RungeKutta in the same
% loop, and in fast mode (FigNum=-1) call the derivative exactly 4 times per
% step: the old models keep a memory in global variables that is reset
% before each step and set at the first call, so one extra call (the input
% check's) would change their results.
callCounter = containers.Map({'calls'}, {0});
plantWithCounter = @(t,y,u) fcn_INTERNAL_countedPlant(t, y, u, callCounter);
simulationTimes = (0:0.02:4)';
Nsteps = numel(simulationTimes) - 1;
statesNew = [1; 0]; statesOld = [1; 0];
worstDifference = 0;
for ith_time = 1:Nsteps
	thisTime = simulationTimes(ith_time);
	deltaT = simulationTimes(ith_time+1) - thisTime;
	controlNew = -0.8*statesNew(1) - 0.4*statesNew(2);   % feedback, held over the step
	controlOld = -0.8*statesOld(1) - 0.4*statesOld(2);
	stepStates = fcn_VD_simulateRungeKutta(plantWithCounter, statesNew, [thisTime; thisTime+deltaT], ...
		Inputs=[controlNew; controlNew], FigNum=-1);
	statesNew = stepStates(end,:)';
	[~, statesOld] = fcn_VD_RungeKutta(@(t,y) [y(2); -y(1) - 0.3*y(2) + controlOld], statesOld, thisTime, deltaT, -1);
	worstDifference = max(worstDifference, max(abs(statesNew - statesOld)));
end
fprintf(1,'   largest difference, one step per call vs fcn_VD_RungeKutta: %.2g\n', worstDifference);
assert(worstDifference < 1E-12);
assert(callCounter('calls') == 4*Nsteps);

%% TEST case: bad inputs stop, each with its own error
% Each error is caught and its identifier checked, so the script still
% finishes
fprintf(1,'Fail conditions\n');

% States as a row (README C3 wants a column); still an error unless
% MultipleRuns=true is asked for
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, [1 2], (0:0.1:1)'), ...
	'fcn_VD_simulateRungeKutta:statesNotColumn');

% Times as a row
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, 0:0.1:1), ...
	'fcn_VD_simulateRungeKutta:timesNotColumn');

% Times not increasing
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, [0; 0.2; 0.1]), ...
	'fcn_VD_simulateRungeKutta:timesNotIncreasing');

% Inputs with the wrong number of rows
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, (0:0.1:1)', Inputs=zeros(3,1)), ...
	'fcn_VD_simulateRungeKutta:inputsRows');

% Derivative that returns a row
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y', [1; 2], (0:0.1:1)'), ...
	'fcn_VD_simulateRungeKutta:derivativeSize');

% Several runs' inputs (pages) without MultipleRuns
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, (0:0.1:1)', Inputs=zeros(11,1,3)), ...
	'fcn_VD_simulateRungeKutta:inputsPages');

% One page of inputs per run, but the wrong number of pages
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y, [1 2], (0:0.1:1)', Inputs=zeros(11,1,3), MultipleRuns=true), ...
	'fcn_VD_simulateRungeKutta:inputsPages');

% Many runs, but a derivative that returns only one column
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta(@(t,y,u) -y(:,1), [1 2 3], (0:0.1:1)', MultipleRuns=true), ...
	'fcn_VD_simulateRungeKutta:derivativeSize');

% Not a function handle
fcn_INTERNAL_assertErrorID(@() fcn_VD_simulateRungeKutta('notAHandle', 1, (0:0.1:1)'), ...
	'fcn_VD_simulateRungeKutta:badFunction');

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______        _     __  __           _        _______        _
%  |  ____|      | |   |  \/  |         | |      |__   __|      | |
%  | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
%  |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
%  | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
%  |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

simulationTimes = (0:0.01:1)';
stateHistory = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, simulationTimes, FigNum=[]);
assert(max(abs(stateHistory - exp(-simulationTimes))) < 1E-8);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

simulationTimes = (0:0.01:1)';
stateHistory = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, simulationTimes, FigNum=-1);
assert(max(abs(stateHistory - exp(-simulationTimes))) < 1E-8);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

simulationTimes = (0:0.01:1)';
Niterations = 20;
tic;
for ith_test = 1:Niterations
	stateHistory = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, simulationTimes, FigNum=[]);
end
slow_method = toc;
tic;
for ith_test = 1:Niterations
	stateHistory = fcn_VD_simulateRungeKutta(@(t,y,u) -y, 1, simulationTimes, FigNum=-1);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% (none yet)

%% Fail conditions
if 1==0
    % (none yet)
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

%% fcn_INTERNAL_assertErrorID
function fcn_INTERNAL_assertErrorID(functionToCall, expectedID)
% Calls the function and checks it stops with the expected error.
flagErrored = false;
try
	functionToCall();
catch ME
	flagErrored = true;
	assert(strcmp(ME.identifier, expectedID), ...
		'Expected error %s, got %s: %s', expectedID, ME.identifier, ME.message);
end
assert(flagErrored, 'Expected error %s, but no error was raised.', expectedID);
end % Ends fcn_INTERNAL_assertErrorID

%% fcn_INTERNAL_countedPlant
function dStatesDt = fcn_INTERNAL_countedPlant(~, states, controlInput, callCounter)
% A damped oscillator driven by controlInput; counts its own calls in
% callCounter (a containers.Map, which is a handle, so the count is kept).
callCounter('calls') = callCounter('calls') + 1; %#ok<NASGU>
dStatesDt = [states(2); -states(1) - 0.3*states(2) + controlInput];
end % Ends fcn_INTERNAL_countedPlant
