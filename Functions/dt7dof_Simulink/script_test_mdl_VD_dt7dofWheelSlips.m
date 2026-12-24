%% script_test_mdl_VD_dt7dofWheelSlips.m
% Plots the results of outputs of a simulink model: 'mdl_VD_dt7dofWheelSlips'.
% It uses a double-track vehicle model.

% REVISION HISTORY:
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2025_12_29 by Sean Brennan, sbrennan@psu.edu
% - Updated header formatting and comments
% - Updated tab stops
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Calls fcn_VD_setSimulinkFileFolders before sim, so Simulink's working
%   files (.slxc, slprj) go to a scratch folder, not the repository (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * Renamed from script_test_mdl_VD_dtWheelSlip; tests mdl_VD_dt7dofWheelSlips (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * The model's wheels are in README C5's order FL RL RR FR (W018,
%   %   D225: its steering Mux and wheel-speed Muxes rewired); vehicle.Ca
%   %   follows
%   % * New check: steering moves only wheels 1 and 4, and with no
%   %   steering the left wheels (1, 2) and right wheels (3, 4) slip alike
%   %   (the test had no check before; D228)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * The model takes signals from outside; random ones are checked against
%   %   the MATLAB functions (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofWheelSlips
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prep the workspace
close all; % close all the plots

%% Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Define vehicle properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

%% Define inputs to the model
U = 24.59; % longitudinal velocity [m/s]
V = 0.0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
omega = 0.98*U/vehicle.Re*ones(1,4); % angular velocity of wheel [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim, number of time points, etc.
TotalTime = 5; % This is how long the simulation will run. Usually 1.5 times the period is enough.
deltaT = 0.01; % simulation step size

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run the simulation in SIMULINK
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
fcn_VD_reloadIfStale('mdl_VD_dt7dofWheelSlips'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofWheelSlips.slx', TotalTime);

%% Check the wheel order: FL RL RR FR (README C5; W018)
% Every wheel spins at the same omega with the same radius, so the slips
% differ only through each wheel's speed along its own heading. The model
% makes its own speeds, so the check uses only how the four slips relate.
% 1. Front or rear: run again with no steering. Steering changes the
%    front wheels' (1 and 4) speed along their heading; the rear wheels
%    (2 and 3) are untouched.
kappaSteered = kappa;
steeringAmplitudeUsed = steering_amplitude;
steering_amplitude = 0;
fcn_VD_reloadIfStale('mdl_VD_dt7dofWheelSlips'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofWheelSlips.slx', TotalTime);
kappaNoSteer = kappa;
steering_amplitude = steeringAmplitudeUsed;
kappa = kappaSteered;
steerEffect = kappaSteered - kappaNoSteer;
tolerance = 1e-12;
assert(max(abs(steerEffect(:,[2 3])), [], 'all') < tolerance, 'Steering changed wheels 2 or 3, which should be the rear wheels (RL RR)');
assert(max(abs(steerEffect(:,1))) > 1e-6 && max(abs(steerEffect(:,4))) > 1e-6, 'Steering did not change wheels 1 and 4 (FL FR)');
% 2. Left or right: with no steering, both left wheels move forward at
%    U - d*r/2 and both right wheels at U + d*r/2, so wheels 1 and 2 (FL
%    RL) have the same slip, as do wheels 3 and 4 (RR FR), and left
%    differs from right whenever the car yaws.
assert(max(abs(kappaNoSteer(:,1) - kappaNoSteer(:,2))) < tolerance, 'Wheels 1 and 2 (FL RL) should both be left wheels');
assert(max(abs(kappaNoSteer(:,3) - kappaNoSteer(:,4))) < tolerance, 'Wheels 3 and 4 (RR FR) should both be right wheels');
assert(max(abs(kappaNoSteer(:,1) - kappaNoSteer(:,4))) > 1e-6, 'Left and right slips are equal: the check cannot tell them apart');

%% Signals from outside, against the MATLAB functions (W135, D227)
% The model takes a table of any signals, one row per time: time, then
% [U V r, 4 wheel speeds, 4 steering angles].
% Random ones at every step test every wheel's wiring at once. (Without a
% table, externalInputs.FlagOn = 0 in the model's own workspace, the model
% makes the signals above itself.)
randomStream = RandStream('mt19937ar', 'Seed', 1);
tableTimes = (0:deltaT:2)'; N_rows = numel(tableTimes);
tableU = 15 + 15*rand(randomStream,N_rows,1);          % m/s
tableV = 2*rand(randomStream,N_rows,1) - 1;            % m/s
tableR = 0.8*rand(randomStream,N_rows,1) - 0.4;        % rad/s
tableOmega = tableU/vehicle.Re.*(0.95 + 0.1*rand(randomStream,N_rows,4)); % rad/s
tableDelta = 0.1*rand(randomStream,N_rows,4) - 0.05;   % rad, FL RL RR FR
fcn_VD_reloadIfStale('mdl_VD_dt7dofWheelSlips'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofWheelSlips');
simulationInput = simulationInput.setVariable('externalInputs', ...
	struct('FlagOn', 1, 'InputsVsTime', [tableTimes tableU tableV tableR tableOmega tableDelta]), 'Workspace', 'mdl_VD_dt7dofWheelSlips');
simulationInput = simulationInput.setModelParameter('StopTime', '2');
simulationOutput = sim(simulationInput);
simulated_kappa = simulationOutput.get('kappa');
assert(size(simulated_kappa,1) == N_rows);
for ith_time = 1:N_rows
	expectedKappa = fcn_VD_wheelsSlipRatios(tableU(ith_time), tableV(ith_time), tableR(ith_time), tableOmega(ith_time,:)', tableDelta(ith_time,:)', vehicle);
	assert(max(abs(simulated_kappa(ith_time,:)' - expectedKappa)) < 1E-12);
end

%% Plot the results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____  _       _   _   _
%  |  __ \| |     | | | | (_)
%  | |__) | | ___ | |_| |_ _ _ __   __ _
%  |  ___/| |/ _ \| __| __| | '_ \ / _` |
%  | |    | | (_) | |_| |_| | | | | (_| |
%  |_|    |_|\___/ \__|\__|_|_| |_|\__, |
%                                   __/ |
%                                  |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fcn_VD_plotTimeWheelSlip(time, kappa);
