% script_test_fcn_VD_dt7dofRK4.m
% tests fcn_VD_dt7dofRK4.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofRK4
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofRK4
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: brake hard from 55 mph while changing lanes
figNum = 10001;
titleString = sprintf('DEMO case: brake from 55 mph while changing lanes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
U0 = 55*0.44704;                                    % 55 mph, m/s
steering = fcn_VD_steeringFillTestCase(1, {1, 3, 0.5}, (0:0.01:10)', -1);   % 1 deg single sine from 0.5 s
totalTorque = -2500*(steering(:,1) >= 0.5);         % brake (N-m, all four wheels) from 0.5 s
[stateTrajectory, t, inputsUsed, results] = fcn_VD_dt7dofRK4([U0 0 0 0 0 0], 0.01, [0 10], ...
	[steering totalTorque], vehicleParameters, FigNum=figNum);

% Check variable types
assert(isnumeric(stateTrajectory));
assert(isstruct(results));

% Check variable sizes
Nrows = size(stateTrajectory,1);
assert(size(stateTrajectory,2)==10);
assert(isequal(size(t), [Nrows 1]));
assert(isequal(size(inputsUsed), [Nrows 5]));
assert(isequal(size(results.Acceleration), [Nrows 2]));

% Check variable values: it stops, moved left, and never ran backward
fprintf(1,'   stopped %d at %.2f s after %.1f m; ended %.2f m to the left\n', results.FlagStopped, results.StopTime, results.StopDistance, stateTrajectory(end,9));
assert(results.FlagStopped && results.EndReason=="stopped");
assert(stateTrajectory(end,9) > 0);
assert(all(stateTrajectory(:,1) > 0));
assert(all(stateTrajectory(:,4:7) >= 0, 'all'));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: straight braking matches st5dof
figNum = 20001;
titleString = sprintf('TEST case: straight braking matches st5dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Straight ahead, left and right are the same, so the four-wheel model
% must stop exactly as the single-track model does.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
inputs = [0 0 0; 0.5 0 0; 0.6 0 -3000; 10 0 -3000];
[stStates, ~, ~, stResults] = fcn_VD_st5dofRK4([25 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters, FigNum=-1);
[dtStates, ~, ~, dtResults] = fcn_VD_dt7dofRK4([25 0 0 0 0 0], 0.01, [0 10], inputs, vehicleParameters, FigNum=-1);
fprintf(1,'   stopping distance: st5dof %.3f m, dt7dof %.3f m\n', stResults.StopDistance, dtResults.StopDistance);
assert(isequal(size(stStates,1), size(dtStates,1)));
assert(max(abs(stStates(:,1) - dtStates(:,1))) < 1E-9);
assert(max(abs(stStates(:,4) - dtStates(:,4)))  < 1E-6);
assert(abs(stResults.StopDistance - dtResults.StopDistance) < 1E-9);

%% TEST case: small steering matches the 2-DOF model
figNum = 20002;
titleString = sprintf('TEST case: small steering matches st2dof');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
U0 = 55*0.44704;
steering = fcn_VD_steeringFillTestCase(1, {0.05, 3, 1}, (0:0.01:6)', -1);   % 0.05 deg
st2dofStates = fcn_VD_st2dofRK4([0 0 0 0 0], 0.01, [0 6], steering, vehicleParameters, U0, -1);
dt7dofStates = fcn_VD_dt7dofRK4([U0 0 0 0 0 0], 0.01, [0 6], [steering zeros(size(steering,1),1)], vehicle, ...
	FrictionCoefficient=1.0, FigNum=-1);
peakYawRate = max(abs(st2dofStates(:,2)));
yawRateMiss = max(abs(st2dofStates(:,2) - dt7dofStates(:,3)));
fprintf(1,'   yaw rate: peak %.5f rad/s, largest difference %.2g rad/s (%.2f%%)\n', peakYawRate, yawRateMiss, 100*yawRateMiss/peakYawRate);
assert(yawRateMiss < 0.01*peakYawRate);
assert(abs(st2dofStates(end,4) - dt7dofStates(end,9)) < 0.01*abs(st2dofStates(end,4)));

%% TEST case: braking on split friction yaws toward the grippy side
figNum = 20003;
titleString = sprintf('TEST case: split-mu braking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Left wheels on dry road (0.75), right wheels on ice (0.1), all four
% braked hard: the left tires pull harder, so the car turns left.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
[stateTrajectory, ~, ~, results] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 -3000; 1 0 -3000], vehicleParameters, ...
	FrictionCoefficient=[0.75; 0.1; 0.75; 0.1], FigNum=-1);
fprintf(1,'   heading at the end: %.1f deg (positive is left); ended: %s\n', stateTrajectory(end,10)*180/pi, results.EndReason);
assert(stateTrajectory(end,10) > 0);
assert(all(isfinite(stateTrajectory), 'all'));
% It spins: the forward speed drops while it still slides sideways, so
% the run ends as "spun out", not "stopped"
[~, ~, ~, results] = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 10], [0 0 -4000; 10 0 -4000], vehicleParameters, ...
	FrictionCoefficient=[0.75; 0.075; 0.75; 0.075], FigNum=-1);
assert(results.EndReason=="spun out" && ~results.FlagStopped && isnan(results.StopDistance));

%% TEST case: six starting states roll the wheels freely
figNum = 20004;
titleString = sprintf('TEST case: 1 x 6 starting states');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
stateTrajectory = fcn_VD_dt7dofRK4([20 0 0 1 2 0.3], 0.01, [0 0.1], [0 0 0; 1 0 0], vehicle, FigNum=-1);
assert(max(abs(stateTrajectory(1,4:7) - 20./vehicle.Re')) < 1E-12);
assert(isequal(stateTrajectory(1,8:10), [1 2 0.3]));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
badCalls = { ...
	@() fcn_VD_dt7dofRK4([20 0 0 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...  % 8 states
	@() fcn_VD_dt7dofRK4([20 0 0 0 0 0]', 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...     % column
	@() fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0, [0 1], [0 0 0; 1 0 0], vehicleParameters); ...         % zero step
	@() fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0 0; 1 0 0 0], vehicleParameters); ...  % 4 input columns
	@() fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], singleTrack); ...            % per-axle structure
	@() fcn_VD_dt7dofRK4([0.1 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters)};        % below StopSpeed
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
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
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
stateTrajectory = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 0.5], [0 0 0; 1 0 0], vehicleParameters, FigNum=[]);
assert(size(stateTrajectory,1)==51);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
stateTrajectory = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 0.5], [0 0 0; 1 0 0], vehicleParameters, FigNum=-1);
assert(size(stateTrajectory,1)==51);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
Niterations = 3;
tic;
for ith_test = 1:Niterations
	stateTrajectory = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	stateTrajectory = fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], vehicleParameters, FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d runs of 1 s): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% A per-axle (st5dof) structure errors
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
	fcn_VD_dt7dofRK4([20 0 0 0 0 0], 0.01, [0 1], [0 0 0; 1 0 0], singleTrack);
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
