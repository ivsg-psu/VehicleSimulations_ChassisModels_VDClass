%% script_test_mdl_VD_st5dofModelFriction.m
% This scripts tests the simulink model 'mdl_VD_st5dofModelFriction'
% It uses bicycle/single-track vehicle model with brush tire model.

% REVISION HISTORY:
%
% 2021_07_26 by Satya Prasad, szm888@psu.edu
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
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st5dofModelFriction
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * Two tires per axle, as in every other st5dof file (one before)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st5dofModelFriction
%   % * The model takes steering and torques from outside; checked against
%   %   fcn_VD_st5dofRK4 (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_mdl_VD_st5dofModelFriction
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prep the workspace
close all % close all the plots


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
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]
vdParam.sampling_time_gps = 0.01; % [seconds]
vdParam.sampling_time_imu = 0.01;

%% Define initial conditions
initial.longitudinalSpeed = 25; % longitudinal velocity of vehicle [m/s]
initial.wheelSpeeds = initial.longitudinalSpeed*ones(1,2)/vehicle.Re; % angular velocity of wheel [rad/s]
initial.east    = 0; % initial pose
initial.north   = 0;
initial.heading = 0; % [rad]
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9, 0.9];

%% Define load transfer conditions
vdParam.longitudinalTransfer = 1;

%% Define inputs to the vehicle model
% Items used to define steering input
steering_amplitude = 2*pi/180; % 2 degrees of steering amplitude for input sinewave
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
wheel_torque = [0, 3]; % wheel torque [Nm]

% Define items used to determine how long to run sim
TotalTime = 1.5*Period; % This is how long the simulation will run.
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
fcn_VD_reloadIfStale('mdl_VD_st5dofModelFriction'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_st5dofModelFriction.slx', TotalTime);

%% Steering and torques from outside (W135, D227)
% The model takes a table instead of its built-in sine: [time, front
% steering, two axle torques], the same table as fcn_VD_st5dofRK4. Here a step of
% steering that slowly unwinds
tableTimes = (0:deltaT:4)'; N_rows = numel(tableTimes);
tableSteering = 0.03*(tableTimes >= 0.5).*exp(-0.4*tableTimes);
inputsVsTime = [tableTimes tableSteering zeros(N_rows,1) 120*ones(N_rows,1)];
fcn_VD_reloadIfStale('mdl_VD_st5dofModelFriction'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
simulationInput = Simulink.SimulationInput('mdl_VD_st5dofModelFriction');
simulationInput = simulationInput.setVariable('externalInputs', struct('FlagOn', 1, 'InputsVsTime', inputsVsTime), 'Workspace', 'mdl_VD_st5dofModelFriction');
simulationInput = simulationInput.setModelParameter('StopTime', '4');
simulationOutput = sim(simulationInput);
simulatedStates = simulationOutput.get('States'); simulatedPose = simulationOutput.get('pose'); simulatedDelta = simulationOutput.get('delta');
assert(max(abs(simulatedDelta(:,1) - tableSteering)) < 1E-12);
statesMATLAB = fcn_VD_st5dofRK4([initial.longitudinalSpeed 0 0 initial.wheelSpeeds 0 0 0], deltaT, [0 4], inputsVsTime, vehicle, ...
	FrictionCoefficient=friction_coefficient(:), LoadTransfer="longitudinal", Substeps=1, StopSpeed=0.1, FigNum=-1);
assert(max(abs([simulatedStates(:,1:5) simulatedPose] - statesMATLAB), [], 'all') < fcn_VD_getTestTolerances('MATLABvsSimulink'));
assert(max(abs(simulatedPose(:,2))) > 1); % the car really turns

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
fcn_VD_plotTimeSteeringInputs(time, delta); % was fcn_VD_plotTimeSteeringAngle, renamed (W035, 2026-12-02)
fcn_VD_plotTimeWheelTorque(time, out_wheel_torque);

fcn_VD_plotTimeSlipAngle(time, alpha);
fcn_VD_plotTimeWheelSlip(time, kappa);
fcn_VD_plotTimeLongitudinalTireForce(time, Fx);
fcn_VD_plotTimeLateralTireForce(time, Fy);
fcn_VD_plotTimeLongitudinalAcceleration(time, States(:,6));
fcn_VD_plotTimeLateralAcceleration(time, States(:,7));

fcn_VD_plotTimeLongitudinalVelocity(time, States(:,1));
fcn_VD_plotTimeLateralVelocity(time, States(:,2));
fcn_VD_plotTimeYawRate(time, States(:,3));
fcn_VD_plotTimeWheelSpeed(time, States(:,(4:5)));
fcn_VD_plotTrajectory(pose(:,[1,2]));
fcn_VD_plotTimeYaw(time, pose(:,3));

fcn_VD_plotTimeAligningMoment(time, Mz);
fcn_VD_plotTimeFriction(time, friction_coefficients_estimate);
