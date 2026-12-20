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
% Define a MATLAB structure that specifies the physical values for a vehicle.
% For convenience, we ask that you call this stucture 'vehicle'.
vehicle.m   = 1600; % mass (kg)
vehicle.Izz = 2500; % mass moment of inertia (kg m^2)
vehicle.Iw  = 1.2; % mass moment of inertia of a wheel (kg m^2)
vehicle.Re  = 0.32; % effective radius of a wheel (m)
vehicle.a   = 1.3; % length from front axle to CG (m)
vehicle.L   = 2.6; % wheelbase (m)
vehicle.b   = 1.3; % length from rear axle to CG (m)
vehicle.d   = 1.5; % track width (m)
vehicle.h_cg = 0.42; % height of the cg (m)
vehicle.Ca  = [95000; 110000; 110000; 95000]; % wheel cornering stiffnesses, FL RL RR FR (README C5)
vehicle.Cx  = [65000; 65000; 65000; 65000]; % longitudinal stiffnesses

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
sim('mdl_VD_dt7dofNormalForces.slx', TotalTime);

%% Check the results against the MATLAB function, wheel by wheel
% The model's accelerations are two sine waves; rebuild them from the
% Sine Wave blocks' own settings, then compute the normal forces with
% fcn_VD_dt7dofNormalForces, which lists its wheels in README C5's order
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
	expectedFz(ith_time,:) = fcn_VD_dt7dofNormalForces(sineValues(ith_time,:)', vehicle, road_properties, 'both')';
end
largestDifference = max(abs(Fz - expectedFz), [], 'all');
assert(largestDifference < 1e-6*max(abs(expectedFz), [], 'all'), ...
	'Simulink normal forces differ from fcn_VD_dt7dofNormalForces by %.3g N (wheel order FL RL RR FR?)', largestDifference);
% The check can tell the wheels apart: each pair of columns differs
for first = 1:3
	for second = first+1:4
		assert(max(abs(expectedFz(:,first) - expectedFz(:,second))) > 1, 'Wheels %d and %d carry the same load', first, second);
	end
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
