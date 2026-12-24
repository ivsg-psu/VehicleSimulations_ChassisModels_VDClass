%% script_test_dt7dofModelWithSteeringControl.m
% This script tests steering control 'fcn_VD_dt7dofLookAheadLatController' on the
% vehicle model'fcn_VD_dt7dofModelForController'

% REVISION HISTORY:
%
% 2021_07_12 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2025_12_29 by Sean Brennan, sbrennan@psu.edu
% - Updated header formatting and comments
% - Updated tab stops
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - The reference and vehicle paths are drawn with two fcn_VD_plotTrajectory
%   calls into one figure, because fcn_VD_plotCompareTrajectory is in
%   VD_plot/OLD_willNotBeImplemented (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * Each time step calls fcn_VD_simulateRungeKutta for one step
%   %   instead of fcn_VD_RungeKutta (W005, Q110). Same results: largest
%   %   difference 2E-13 in the states, 2E-12 m in the pose (rounding),
%   %   checked by running the script before and after
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * The aligning moment gets the wheel slip too (W141)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%   % * The driver's gain is 0.05 rad/m (was 0.1), for the softer tires:
%   %   it settles with a steering actuator too (search in
%   %   fcn_VD_dt7dofPathFollowing)
%   % * The rear tires are now RL and RR: the stiffnesses and the
%   %   torque were still in the old order FL FR RL RR (B018)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * The last step's acceleration is passed to the model, not kept in
%   %   global variables (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_dt7dofModelWithSteeringControl
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Prepare the workspace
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
%% Define vehicle and controller properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

controller.look_ahead_distance = 20; % look-ahead distance [meters]
controller.steering_Pgain = 0.05; % gain, rad of steering per m of path error (W154)

load('reference_traversal.mat');
inputTrajectory = [reference_traversal.X,reference_traversal.Y,...
    reference_traversal.Yaw,reference_traversal.Station];
vdParam.fieldsTrajectory.east = 1;
vdParam.fieldsTrajectory.north = 2;
vdParam.fieldsTrajectory.yaw = 3;
vdParam.fieldsTrajectory.station = 4;
vdParam.searchDistance = 4; % [meters]
vdParam.trajectorySize = size(inputTrajectory);

%% Define initial conditions
% Parameters and initial conditions for matlab model
U = 25; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0; % yaw rate [rad/s]
omega = U*ones(4,1)/vehicle.Re; % angular velocity of wheel [rad/s]
east = 0; north = 0; heading = 0; % initial pose
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9, 0.9, 0.9, 0.9];

%% Define load transfer conditions
type_of_transfer = 'both';
% type_of_transfer = 'default';

%% Define inputs to the vehicle model
wheel_torque = [0; 5; 5; 0]; % wheel torque [Nm], FL RL RR FR (rear drive)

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
%% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_time = nan(N_timeSteps,1);
matlab_States = nan(N_timeSteps,9); matlab_pose = nan(N_timeSteps,3);
matlab_alpha = nan(N_timeSteps,4); matlab_kappa = nan(N_timeSteps,4);
matlab_Fz = nan(N_timeSteps,4); matlab_Mz = nan(N_timeSteps,4);
matlab_Fx = nan(N_timeSteps,4); matlab_Fy = nan(N_timeSteps,4);
matlab_friction = nan(N_timeSteps,4);

previous_acceleration = [0; 0]; % ax, ay of the step before (load transfer): none yet
input_states = [U;V;r;omega;east;north;heading]; % initial conditions
counter = 1;
for t = 0:deltaT:TotalTime
    matlab_time(counter) = t;
    matlab_States(counter,1:7) = input_states(1:7)';
    matlab_pose(counter,:)     = input_states(8:10)';

    %% Controller: Steering
    pose = matlab_pose(counter,:)';
    target_lookAhead_pose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose,...
        reference_traversal,controller);
    steering_angle = fcn_VD_dt7dofLookAheadLatController(pose,target_lookAhead_pose,...
        controller);

    %% Estimate Slips for time 't'
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);
    matlab_alpha(counter,:) = slip_angle';
    matlab_kappa(counter,:) = wheel_slip';

    %% 7-DoF Vehicle Model
    % One Runge-Kutta step, from t to t+deltaT, with the column-wise solver
    % (W005). This for loop does the time stepping, as in
    % fcn_VD_st2dofClosedLoopRK4
    model_rates = @(t,y,~) fcn_VD_dt7dofModelForController(t,y,...
        steering_angle,wheel_torque,...
        vehicle,road_properties,friction_coefficient',type_of_transfer,previous_acceleration);
    stepStates = fcn_VD_simulateRungeKutta(model_rates,input_states,[t; t+deltaT],FigNum=-1);
    [~, acceleration] = model_rates(t,input_states); % at the step's start
    y = stepStates(end,:)';
    U = y(1); V = y(2); r = y(3); omega = y(4:7);
    input_states = y; clear y;
    matlab_States(counter,8:9) = acceleration(1:2)';
    previous_acceleration = acceleration(1:2);

    %% Estimate Normal Forces for time 't'
    if 1==counter
        normal_force = fcn_VD_wheelsNormalForces([0;0],vehicle,road_properties,...
            type_of_transfer);
    else
        normal_force = fcn_VD_wheelsNormalForces(matlab_States(counter-1,8:9)',vehicle,...
            road_properties,type_of_transfer);
    end
    matlab_Fz(counter,:) = normal_force';

    %% Estimate Tire forces for time 't'
    tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
        friction_coefficient',vehicle);
    matlab_Fx(counter,:) = tire_force(:,1)';
    matlab_Fy(counter,:) = tire_force(:,2)';

    %% Aligning Moment
    aligning_moment = fcn_VD_tireBrushAligningMoments(slip_angle,normal_force,...
        friction_coefficient',vehicle,wheel_slip);
    matlab_Mz(counter,:) = aligning_moment';

    %% Friction Estimation
    estimated_vel = matlab_States(counter,1:3)'+...
        [normrnd(0,1.4142*0.25)*0.01; normrnd(0,1.4142*0.25)*0.01; ...
        normrnd(0,1.4142*0.009)*0.01];
    if 1==counter
        estimated_accel = [0; 0]+...
            [normrnd(0,0.5)*(0.01^2); normrnd(0,0.5)*(0.01^2)];
    else
        estimated_accel = matlab_States(counter-1,8:9)'+...
            [normrnd(0,0.5)*(0.01^2); normrnd(0,0.5)*(0.01^2)];
    end
    slip_angle = fcn_VD_wheelsSlipAngles(estimated_vel(1),estimated_vel(2),...
        estimated_vel(3),steering_angle,vehicle);
    normal_force = fcn_VD_wheelsNormalForces(estimated_accel,vehicle,road_properties,...
        type_of_transfer);
    friction_estimate = fcn_VD_tireBrushFrictionFromMoment(slip_angle,...
        normal_force,aligning_moment, [], vehicle);
    matlab_friction(counter,:) = friction_estimate';

    counter = counter+1;
end

%% Plots to check MATLAB simulation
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
fcn_VD_plotTimeSlipAngle(matlab_time,matlab_alpha);
fcn_VD_plotTimeWheelSlip(matlab_time,matlab_kappa);

fcn_VD_plotTimeNormalForce(matlab_time,matlab_Fz);
fcn_VD_plotTimeLongitudinalTireForce(matlab_time,matlab_Fx);
fcn_VD_plotTimeLateralTireForce(matlab_time,matlab_Fy);
fcn_VD_plotTimeAligningMoment(matlab_time,matlab_Mz);

fcn_VD_plotTimeLongitudinalAcceleration(matlab_time,matlab_States(:,8));
fcn_VD_plotTimeLateralAcceleration(matlab_time,matlab_States(:,9));

fcn_VD_plotTimeLongitudinalVelocity(matlab_time,matlab_States(:,1));
fcn_VD_plotTimeLateralVelocity(matlab_time,matlab_States(:,2));
fcn_VD_plotTimeYawRate(matlab_time,matlab_States(:,3));
fcn_VD_plotTimeWheelSpeed(matlab_time,matlab_States(:,(4:7)));

% Reference path and the path the vehicle drove, in one figure
trajectoryFigure = figure;
hReference = fcn_VD_plotTrajectory([reference_traversal.X, reference_traversal.Y], trajectoryFigure.Number);
set(hReference, 'DisplayName', 'Input (reference)');
hVehicle = fcn_VD_plotTrajectory(matlab_pose(:,[1,2]), trajectoryFigure.Number);
set(hVehicle, 'DisplayName', 'Output (vehicle)', 'LineWidth', 1.5);
fcn_VD_plotTimeYaw(matlab_time,matlab_pose(:,3));

fcn_VD_plotTimeFriction(matlab_time,matlab_friction);
