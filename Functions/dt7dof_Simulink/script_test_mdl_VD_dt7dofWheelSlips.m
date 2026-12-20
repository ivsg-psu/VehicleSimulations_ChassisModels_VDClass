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
