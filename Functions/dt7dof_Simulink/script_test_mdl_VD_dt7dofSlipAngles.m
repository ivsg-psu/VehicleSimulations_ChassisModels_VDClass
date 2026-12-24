%% script_test_mdl_VD_dt7dofSlipAngles.m
% Plots the results of outputs of a simulink model: 'mdl_VD_dt7dofSlipAngles'.
% It uses double-track vehicle model.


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
% - In script_test_mdl_VD_dt7dofSlipAngles
%   % * Renamed from script_test_mdl_VD_dtSlipAngle; tests mdl_VD_dt7dofSlipAngles (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofSlipAngles
%   % * The model's wheels are in README C5's order FL RL RR FR (W018,
%   %   D225: its steering Mux and slip-angle Demux and Mux rewired);
%   %   vehicle.Ca follows
%   % * New check: rear slip angles match fcn_VD_dt7dofSlipAngles, and the
%   %   two front wheels steer together (the test had no check before)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofSlipAngles
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofSlipAngles
%   % * The model takes signals from outside; random ones are checked against
%   %   the MATLAB functions (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofSlipAngles
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofSlipAngles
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
fcn_VD_reloadIfStale('mdl_VD_dt7dofSlipAngles'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofSlipAngles.slx', TotalTime);

%% Check the wheel order: FL RL RR FR (README C5; W018)
% The model makes its own speeds, which change in time, so the check uses
% only how the four slip angles relate to each other.
% 1. Front or rear: run again with no steering. Steering changes only the
%    front wheels (1 and 4), both by the same angle; the rear wheels (2 and
%    3) are untouched.
alphaSteered = alpha;
steeringAmplitudeUsed = steering_amplitude;
steering_amplitude = 0;
fcn_VD_reloadIfStale('mdl_VD_dt7dofSlipAngles'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofSlipAngles.slx', TotalTime);
alphaNoSteer = alpha;
steering_amplitude = steeringAmplitudeUsed;
alpha = alphaSteered;
steerEffect = alphaSteered - alphaNoSteer;
tolerance = 1e-9;
assert(max(abs(steerEffect(:,[2 3])), [], 'all') < tolerance, 'Steering changed wheels 2 or 3, which should be the rear wheels (RL RR)');
assert(max(abs(steerEffect(:,1) - steerEffect(:,4))) < tolerance, 'Wheels 1 and 4 (FL FR) do not steer together');
assert(max(abs(steerEffect(:,1))) > 0.5*steeringAmplitudeUsed, 'Wheels 1 and 4 (FL FR) do not steer');
% 2. Left or right: with no steering, tan(slip) = lateral / longitudinal
%    speed at each wheel. Wheels on one axle share the lateral speed, and
%    left wheels on both axles share the longitudinal speed U - d*r/2
%    (right: U + d*r/2), so tan(a1)/tan(a4) = tan(a2)/tan(a3). Swapping left
%    and right on one axle breaks this. (Cross-multiplied: no division.)
tanSlip = tan(alphaNoSteer);
usableRows = all(abs(tanSlip) > 1e-4, 2);
crossFront = tanSlip(usableRows,1).*tanSlip(usableRows,3);
crossRear  = tanSlip(usableRows,4).*tanSlip(usableRows,2);
assert(sum(usableRows) > 10, 'Too few times with slip on every wheel to check left and right');
assert(max(abs(crossFront - crossRear)./abs(crossFront)) < 1e-9, 'Left and right are swapped on one axle (expected FL RL RR FR)');
% ... and the check could see a swap: left and right differ on each axle
assert(max(abs(tanSlip(usableRows,1) - tanSlip(usableRows,4))) > 1e-4, 'Front left and right have the same slip: the check cannot tell them apart');

%% Signals from outside, against the MATLAB functions (W135, D227)
% The model takes a table of any signals, one row per time: time, then
% [U V r, 4 steering angles].
% Random ones at every step test every wheel's wiring at once. (Without a
% table, externalInputs.FlagOn = 0 in the model's own workspace, the model
% makes the signals above itself.)
randomStream = RandStream('mt19937ar', 'Seed', 1);
tableTimes = (0:deltaT:2)'; N_rows = numel(tableTimes);
tableU = 15 + 15*rand(randomStream,N_rows,1);          % m/s
tableV = 2*rand(randomStream,N_rows,1) - 1;            % m/s
tableR = 0.8*rand(randomStream,N_rows,1) - 0.4;        % rad/s
tableDelta = 0.1*rand(randomStream,N_rows,4) - 0.05;   % rad, FL RL RR FR
fcn_VD_reloadIfStale('mdl_VD_dt7dofSlipAngles'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofSlipAngles');
simulationInput = simulationInput.setVariable('externalInputs', ...
	struct('FlagOn', 1, 'InputsVsTime', [tableTimes tableU tableV tableR tableDelta]), 'Workspace', 'mdl_VD_dt7dofSlipAngles');
simulationInput = simulationInput.setModelParameter('StopTime', '2');
simulationOutput = sim(simulationInput);
simulated_alpha = simulationOutput.get('alpha');
assert(size(simulated_alpha,1) == N_rows);
for ith_time = 1:N_rows
	expectedAlpha = fcn_VD_wheelsSlipAngles(tableU(ith_time), tableV(ith_time), tableR(ith_time), tableDelta(ith_time,:)', vehicle);
	assert(max(abs(simulated_alpha(ith_time,:)' - expectedAlpha)) < 1E-12);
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
fcn_VD_plotTimeSlipAngle(time, alpha);
