%% script_compare_dt7dofModelWithSteeringControl_MATvsSIM.m
% This script tests steering control of simulink model with matlab model

% REVISION HISTORY:
%
% 2021_07_20 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2024_03_21 - S. Brennan
% - removed workspace prep and moved this into the main demo code area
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
% - In script_test_dt7dofModelPathFollowing
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The driver's gain is 0.05 rad/m (was 0.1), for the softer tires:
%   %   it settles with a steering actuator too (search in
%   %   fcn_VD_dt7dofPathFollowing)
%   % * The rear tires are now RL and RR: the stiffnesses and the
%   %   torque were still in the old order FL FR RL RR (B018)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelPathFollowing
%   % * Calls fcn_VD_reloadIfStale before it runs a model (B019)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)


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
%% Define vehicle and controller properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

controller.look_ahead_distance = 20; % look-ahead distance [meters]
controller.steering_Pgain = 0.05; % gain, rad of steering per m of path error (W154)

% Load the reference_traversal from saved data. This was created out of the
% Path library using fcn_Path_convertPathToTraversalStructure
load('reference_traversal.mat','reference_traversal');
if 1==0
    fig_num = 378337;
    data.traversal{1} = reference_traversal;
    fcn_Path_plotTraversalsXY(data,fig_num);
end

% NOTE: this looks odd - usually station is first
inputTrajectory = [reference_traversal.X,reference_traversal.Y,...
    reference_traversal.Yaw,reference_traversal.Station];

vdParam.fieldsTrajectory.east = 1;
vdParam.fieldsTrajectory.north = 2;
vdParam.fieldsTrajectory.yaw = 3;
vdParam.fieldsTrajectory.station = 4;

vdParam.searchDistance = 4; % [meters]
vdParam.trajectorySize = size(inputTrajectory);
vdParam.sampling_time_gps = 0.01; % [seconds]
vdParam.sampling_time_imu = 0.01;

%% Define initial conditions
% Parameters and initial conditions for simulink model
initial.longitudinalSpeed = 25; % longitudinal velocity of vehicle [m/s]
initial.wheelSpeeds = initial.longitudinalSpeed*ones(1,4)/vehicle.Re; % angular velocity of wheel [rad/s]
initial.east    = 0; % initial pose
initial.north   = 0;
initial.heading = 0; % [rad]

% Parameters and initial conditions for matlab model
U = initial.longitudinalSpeed; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0; % yaw rate [rad/s]
omega = initial.wheelSpeeds'; % angular velocity of wheel [rad/s]
east = 0; north = 0; heading = 0; % initial pose

% Parameters and initial conditions for simulink and matlab model
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9, 0.9, 0.9, 0.9];

%% Define load transfer conditions
vdParam.longitudinalTransfer = 1;
if vdParam.longitudinalTransfer
    vdParam.lateralTransfer = 1;
    type_of_transfer = 'both';
else
    vdParam.lateralTransfer = 0;
    type_of_transfer = 'default';
end

%% Define inputs to the vehicle model
wheel_torque = [0, 5, 5, 0]; % wheel torque [Nm], FL RL RR FR (rear drive)

% Define items used to determine how long to run sim
TotalTime = 6; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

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
%% Run the simulation in SIMULINK
fcn_VD_setSimulinkFileFolders(FigNum=-1); % Simulink's working files go outside the repository (W035)
fcn_VD_reloadIfStale('mdl_VD_dt7dofModelPathFollowing'); % a copy loaded before its file changed (a pull, a merge) would run old code (W137, B019)
sim('mdl_VD_dt7dofModelPathFollowing.slx', TotalTime);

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
% fcn_VD_plotTimeSteeringAngle(time, delta); % Front (and rear) steering angles
% fcn_VD_plotTimeWheelTorque(time, out_wheel_torque); % Throttle command

% fcn_VD_plotTimeSlipAngle(time, alpha); % How much tire is sliding sideways
% fcn_VD_plotTimeWheelSlip(time, kappa); % How much tire is sliding fore/aft
% fcn_VD_plotTimeLongitudinalTireForce(time, Fx);
% fcn_VD_plotTimeLateralTireForce(time, Fy);
% fcn_VD_plotTimeLongitudinalAcceleration(time, States(:,6));
% fcn_VD_plotTimeLateralAcceleration(time, States(:,7));

% TO-DO: Add the G-G plot, add limiting elipse, add limits to above
% lat/long acceleration plots

% fcn_VD_plotTimeLongitudinalVelocity(time, States(:,1));
% fcn_VD_plotTimeLateralVelocity(time, States(:,2));
% fcn_VD_plotTimeYawRate(time, States(:,3));
% fcn_VD_plotTimeWheelSpeed(time, States(:,(4:5)));
fcn_VD_plotTrajectory(simulink_pose(:,[1,2]));
% fcn_VD_plotTimeYaw(time, pose(:,3));

if 1==1
    fig_num = 378337;
    figure(fig_num);
    clf;
    grid on;
    xlabel('X [m]');
    ylabel('Y [m]');

    measured_traversal = fcn_Path_convertPathToTraversalStructure(simulink_pose(:,1:2));
    data.traversal{1} = reference_traversal;
    data.traversal{2} = measured_traversal;
    fcn_Path_plotTraversalsXY(data,fig_num);
    legend('Reference path','Actual path');
end

% % For friction estimation
% fcn_VD_plotTimeAligningMoment(time, Mz);
% fcn_VD_plotTimeFriction(time, friction_coefficients_estimate);