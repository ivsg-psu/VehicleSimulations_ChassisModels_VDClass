%% script_test_mdl_VD_dt7dofNormalForces.m
% Plots the results of outputs of a simulink model: 'mdl_VD_dt7dofNormalForces'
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
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * Renamed from script_test_mdl_VD_dtNormalForce; tests mdl_VD_dt7dofNormalForces (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * The model's wheels are in README C5's order FL RL RR FR (W018,
%   %   D225: its Normal Force Mux rewired); vehicle.Ca follows
%   % * New check: the normal forces match fcn_VD_dt7dofNormalForces
%   %   wheel by wheel (the test had no check before)
%
% 2026_12_20 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * The model's Normal Force is the shared sub_VD_dt7dofNormalForces
%   %   (D231), whose load transfer uses the previous step's
%   %   acceleration, as fcn_VD_dt7dofDerivatives does (D233); the check
%   %   compares with that
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * The model takes signals from outside; random ones are checked against
%   %   the MATLAB functions (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_dt7dofNormalForces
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

%% Define load transfer conditions
vdParam.longitudinalTransfer = 1;
if vdParam.longitudinalTransfer
    vdParam.lateralTransfer = 1;
else
    vdParam.lateralTransfer = 0;
end

%% Define inputs to the model
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
acceleration = [2, 0.5]; % acceleration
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
fcn_VD_reloadIfStale('mdl_VD_dt7dofNormalForces'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofNormalForces.slx', TotalTime);

%% Check the results against the MATLAB function, wheel by wheel
% The model's accelerations are two sine waves; rebuild them from the
% Sine Wave blocks' own settings, then compute the normal forces with
% fcn_VD_wheelsNormalForces, which lists its wheels in README C5's order
% FL RL RR FR. Every column must match: a Mux wired in another order fails
% here (W018). Load transfer uses the PREVIOUS step's acceleration (zero
% at the start), in the model as in fcn_VD_dt7dofDerivatives (D233).
sineBlocks = {'mdl_VD_dt7dofNormalForces/acceleration/Sine Wave1', 'mdl_VD_dt7dofNormalForces/acceleration/Sine Wave2'};
sineValues = zeros(numel(time), 2);
for ith_sine = 1:2
	sineAmplitude = eval(get_param(sineBlocks{ith_sine}, 'Amplitude'));
	sineFrequency = eval(get_param(sineBlocks{ith_sine}, 'Frequency'));
	sinePhase     = eval(get_param(sineBlocks{ith_sine}, 'Phase'));
	sineBias      = eval(get_param(sineBlocks{ith_sine}, 'Bias'));
	sineValues(:,ith_sine) = sineAmplitude*sin(sineFrequency*time + sinePhase) + sineBias;
end
sineValues = [0 0; sineValues(1:end-1,:)];   % the previous step's acceleration (D233)
expectedFz = zeros(numel(time), 4);
for ith_time = 1:numel(time)
	expectedFz(ith_time,:) = fcn_VD_wheelsNormalForces(sineValues(ith_time,:)', vehicle, road_properties, 'both')';
end
largestDifference = max(abs(Fz - expectedFz), [], 'all');
assert(largestDifference < 1e-6*max(abs(expectedFz), [], 'all'), ...
	'Simulink normal forces differ from fcn_VD_wheelsNormalForces by %.3g N (wheel order FL RL RR FR?)', largestDifference);
% The check can tell the wheels apart: each pair of columns differs
for first = 1:3
	for second = first+1:4
		assert(max(abs(expectedFz(:,first) - expectedFz(:,second))) > 1, 'Wheels %d and %d carry the same load', first, second);
	end
end

%% Signals from outside, against the MATLAB functions (W135, D227)
% The model takes a table of any signals, one row per time: time, then
% [ax ay].
% Random ones at every step test every wheel's wiring at once. (Without a
% table, externalInputs.FlagOn = 0 in the model's own workspace, the model
% makes the signals above itself.)
randomStream = RandStream('mt19937ar', 'Seed', 1);
tableTimes = (0:deltaT:2)'; N_rows = numel(tableTimes);
tableA = 6*rand(randomStream,N_rows,2) - 3;            % m/s^2
previousA = [0 0; tableA(1:end-1,:)];                  % load transfer uses the step before (D233)
fcn_VD_reloadIfStale('mdl_VD_dt7dofNormalForces'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_dt7dofNormalForces');
simulationInput = simulationInput.setVariable('externalInputs', ...
	struct('FlagOn', 1, 'InputsVsTime', [tableTimes tableA]), 'Workspace', 'mdl_VD_dt7dofNormalForces');
simulationInput = simulationInput.setModelParameter('StopTime', '2');
simulationOutput = sim(simulationInput);
simulated_Fz = simulationOutput.get('Fz');
assert(size(simulated_Fz,1) == N_rows);
for ith_time = 1:N_rows
	expectedFz = fcn_VD_wheelsNormalForces(previousA(ith_time,:)', vehicle, road_properties, 'both');
	assert(max(abs(simulated_Fz(ith_time,:)' - expectedFz)) < 1E-8);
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
fcn_VD_plotTimeNormalForce(time, Fz);
