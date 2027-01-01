% script_test_fcn_VD_dt7dofModelForController.m
% tests fcn_VD_dt7dofModelForController.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofModelForController
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Real cases (VDClass W001): straight rolling gives only dX = U,
%   %   heading moves the velocity into Y, the same answer as calling the
%   %   building blocks one by one, the load-transfer memory (globals),
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * previous_acceleration is given in every case but the old-way one;
%   %   TEST 20005: no memory between calls (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofModelForController
%   % * Section titles and header as in the IVSG template; same code (W189)
%   % * New DEMO case, from script_test_dt7dofModelWithVelocityControl
%   %   (W189, Q448)
%   % * New DEMO case, from script_test_dt7dofModelWithSteeringControl
%   %   (W189, Q448)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - OLD-style vehicle and road structures, built by hand here (W006,
%   W017). No FigNum: FAST cases wait for W007.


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

%% DEMO case: rolling straight, no steering or torque: only the position moves
figNum = 10001;
titleString = sprintf('DEMO case: rolling straight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
U = 20;
y = [U; 0; 0; U/vehicle.Re*ones(4,1); 0; 0; 0];   % [U V r omega(FL RL RR FR) X Y Phi]
dydt = fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [10 1]));

% Check variable values: nothing changes except X, which grows at U
assert(max(abs(dydt - [0; 0; 0; 0; 0; 0; 0; U; 0; 0])) < 1E-9);


%% DEMO case: steering control along a saved path, step by step
% (until 2027-01-01 a script of its own, script_test_dt7dofModelWithSteeringControl)
figNum = 10002;
titleString = sprintf('DEMO case: steering control along a saved path, step by step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs
% Define vehicle and controller properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

controller.look_ahead_distance = 20; % look-ahead distance [meters]
controller.steering_Pgain = 0.05; % gain, rad of steering per m of path error (W154)

load(fullfile(pwd,'Data','reference_traversal.mat'),'reference_traversal');
inputTrajectory = [reference_traversal.X,reference_traversal.Y,...
    reference_traversal.Yaw,reference_traversal.Station];
vdParam.fieldsTrajectory.east = 1;
vdParam.fieldsTrajectory.north = 2;
vdParam.fieldsTrajectory.yaw = 3;
vdParam.fieldsTrajectory.station = 4;
vdParam.searchDistance = 4; % [meters]
vdParam.trajectorySize = size(inputTrajectory);

% Define initial conditions
% Parameters and initial conditions for matlab model
U = 25; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0; % yaw rate [rad/s]
omega = U*ones(4,1)/vehicle.Re; % angular velocity of wheel [rad/s]
east = 0; north = 0; heading = 0; % initial pose
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9, 0.9, 0.9, 0.9];

% Define load transfer conditions
type_of_transfer = 'both';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
wheel_torque = [0; 5; 5; 0]; % wheel torque [Nm], FL RL RR FR (rear drive)

% Define items used to determine how long to run sim
TotalTime = 6; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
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

    % Controller: Steering
    pose = matlab_pose(counter,:)';
    target_lookAhead_pose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose,...
        reference_traversal,controller);
    steering_angle = fcn_VD_dt7dofLookAheadLatController(pose,target_lookAhead_pose,...
        controller);

    % Estimate Slips for time 't'
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);
    matlab_alpha(counter,:) = slip_angle';
    matlab_kappa(counter,:) = wheel_slip';

    % 7-DoF Vehicle Model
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

    % Estimate Normal Forces for time 't'
    if 1==counter
        normal_force = fcn_VD_wheelsNormalForces([0;0],vehicle,road_properties,...
            type_of_transfer);
    else
        normal_force = fcn_VD_wheelsNormalForces(matlab_States(counter-1,8:9)',vehicle,...
            road_properties,type_of_transfer);
    end
    matlab_Fz(counter,:) = normal_force';

    % Estimate Tire forces for time 't'
    tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
        friction_coefficient',vehicle);
    matlab_Fx(counter,:) = tire_force(:,1)';
    matlab_Fy(counter,:) = tire_force(:,2)';

    % Aligning Moment
    aligning_moment = fcn_VD_tireBrushAligningMoments(slip_angle,normal_force,...
        friction_coefficient',vehicle,wheel_slip);
    matlab_Mz(counter,:) = aligning_moment';

    % Friction Estimation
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

% Plots to check MATLAB simulation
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

% The path moves about 10 m to the left, and the car ends near its last point
assert(all(isfinite(matlab_States), 'all'));
assert(abs(matlab_pose(end,2) - reference_traversal.Y(end)) < 0.5);

%% DEMO case: speed control from 20 to 25 m/s, step by step
% (until 2027-01-01 a script of its own, script_test_dt7dofModelWithVelocityControl)
figNum = 10003;
titleString = sprintf('DEMO case: speed control from 20 to 25 m/s, step by step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs
% Define vehicle and controller properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("dt7dof"); % the 2021 test car: 1600 kg; per wheel, [FL; RL; RR; FR]

controller.look_ahead_distance = 20; % look-ahead distance [meters]
controller.steering_Pgain = 0.05; % gain, rad of steering per m of path error (W154)
controller.velocity_Pgain = 200; % P gain for steering control

load(fullfile(pwd,'Data','reference_traversal.mat'),'reference_traversal');
inputTrajectory = [reference_traversal.X,reference_traversal.Y,...
    reference_traversal.Yaw,reference_traversal.Station];
vdParam.fieldsTrajectory.east = 1;
vdParam.fieldsTrajectory.north = 2;
vdParam.fieldsTrajectory.yaw = 3;
vdParam.fieldsTrajectory.station = 4;
vdParam.searchDistance = 4; % [meters]
vdParam.trajectorySize = size(inputTrajectory);

% Define initial conditions
% Parameters and initial conditions for matlab model
U = 20; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0; % yaw rate [rad/s]
omega = U*ones(4,1)/vehicle.Re; % angular velocity of wheel [rad/s]
east = 0; north = 0; heading = 0; % initial pose
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9, 0.9, 0.9, 0.9];
desired_U = 25; % desired longitudinal velocity [m/s]

% Define load transfer conditions
type_of_transfer = 'both';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
% Define items used to determine how long to run sim
TotalTime = 15; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_time = nan(N_timeSteps,1);
matlab_States = nan(N_timeSteps,9); matlab_pose = nan(N_timeSteps,3);
matlab_alpha = nan(N_timeSteps,4); matlab_kappa = nan(N_timeSteps,4);
matlab_Fz = nan(N_timeSteps,4); matlab_Mz = nan(N_timeSteps,4);
matlab_Fx = nan(N_timeSteps,4); matlab_Fy = nan(N_timeSteps,4);

previous_acceleration = [0; 0]; % ax, ay of the step before (load transfer): none yet
input_states = [U;V;r;omega;east;north;heading]; % initial conditions
counter = 1;
for t = 0:deltaT:TotalTime
    matlab_time(counter) = t;
    matlab_States(counter,1:7) = input_states(1:7)';
    matlab_pose(counter,:)     = input_states(8:10)';

    % Controller: Steering
    pose = matlab_pose(counter,:)';
    target_lookAhead_pose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose,...
        reference_traversal,controller);
    steering_angle = [0; 0; 0; 0];
    wheel_torque   = fcn_VD_dt7dofVelocityController(U,desired_U,controller);

    % Estimate Slips for time 't'
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);
    matlab_alpha(counter,:) = slip_angle';
    matlab_kappa(counter,:) = wheel_slip';

    % 7-DoF Vehicle Model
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

    % Estimate Normal Forces for time 't'
    if 1==counter
        normal_force = fcn_VD_wheelsNormalForces([0;0],vehicle,road_properties,...
            type_of_transfer);
    else
        normal_force = fcn_VD_wheelsNormalForces(matlab_States(counter-1,8:9)',vehicle,...
            road_properties,type_of_transfer);
    end
    matlab_Fz(counter,:) = normal_force';

    % Estimate Tire forces for time 't'
    tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
        friction_coefficient',vehicle);
    matlab_Fx(counter,:) = tire_force(:,1)';
    matlab_Fy(counter,:) = tire_force(:,2)';

    % Aligning Moment
    aligning_moment = fcn_VD_tireBrushAligningMoments(slip_angle,normal_force,...
        friction_coefficient',vehicle,wheel_slip);
    matlab_Mz(counter,:) = aligning_moment';

    counter = counter+1;
end

% Plots to check MATLAB simulation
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

fcn_VD_plotTrajectory(matlab_pose(:,[1,2]));
fcn_VD_plotTimeYaw(matlab_time,matlab_pose(:,3));

% The speed rises to the one asked for, and does not pass it
assert(all(isfinite(matlab_States), 'all'));
assert(abs(matlab_States(end,1) - desired_U) < 0.5);
assert(max(matlab_States(:,1)) < desired_U + 0.1);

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
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: heading 90 degrees: the car moves along +Y
figNum = 20001;
titleString = sprintf('TEST case: heading 90 deg');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
U = 20;
y = [U; 0; 0; U/vehicle.Re*ones(4,1); 5; 7; pi/2];
dydt = fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(max(abs(dydt(8:10) - [0; U; 0])) < 1E-9);

%% TEST case: same answer as calling the building blocks one by one
figNum = 20002;
titleString = sprintf('TEST case: same as the building blocks');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
steeringAngle = [0.03; 0; 0; 0.03]; % [FL; RL; RR; FR] (README C5)
wheelTorque = [0; 80; 80; 0];
friction = [0.9; 0.8; 0.8; 0.9];
dydt = fcn_VD_dt7dofModelForController(0, y, steeringAngle, wheelTorque, vehicle, road, friction, 'both', [0; 0]);

% By hand, with no load transfer yet (the remembered acceleration starts at zero)
slipAngle = fcn_VD_wheelsSlipAngles(y(1), y(2), y(3), steeringAngle, vehicle);
wheelSlip = fcn_VD_wheelsSlipRatios(y(1), y(2), y(3), y(4:7), steeringAngle, vehicle);
normalForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);
tireForce = fcn_VD_tireBrushForces(slipAngle, wheelSlip, normalForce, friction, vehicle);
acceleration = fcn_VD_wheelsBodyAcceleration(tireForce, wheelTorque, steeringAngle, vehicle, road);
expected = [fcn_VD_wheelsStateEquation(0, y(1:7), acceleration); ...
	y(1)*cos(y(10)) - y(2)*sin(y(10)); y(1)*sin(y(10)) + y(2)*cos(y(10)); y(3)];
assert(max(abs(dydt - expected)) < 1E-9);

%% TEST case: the old way, without previous_acceleration: works as before, and warns
% (the memory in two global variables, saved on the first call of a step only)
figNum = 20003;
titleString = sprintf('TEST case: load-transfer memory');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

global flag_update global_acceleration %#ok<GVMIS>
[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
fcn_INTERNAL_resetModel('fcn_VD_dt7dofModelForController');
lastwarn('');
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
fcn_VD_dt7dofModelForController(0, y, [0.03; 0.03; 0; 0], [0; 0; 80; 80], vehicle, road, 0.9*ones(4,1), 'both');
[~, warningID] = lastwarn;
assert(strcmp(warningID, 'VDClass:deprecatedCall'));
assert(flag_update==false);                      % turned off after the first call
assert(isequal(size(global_acceleration), [7 1]));
assert(any(global_acceleration~=0));             % this step's acceleration was saved
savedAcceleration = global_acceleration;
fcn_VD_dt7dofModelForController(0, 2*y, [0.1; 0.1; 0; 0], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both');
assert(isequal(global_acceleration, savedAcceleration));   % later calls in the step leave it alone
clear global flag_update global_acceleration

%% TEST case: no memory: a run before does not change this one (W135)
figNum = 20005;
fprintf(1,'Figure %.0f: TEST case: no memory between calls\n',figNum);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0.3; 0.1; 67; 66; 68; 67.5; 1; 2; 0.2];
[firstRates, firstAcceleration] = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
otherRates = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [3; 5]);   % as after a hard turn
againRates = fcn_VD_dt7dofModelForController(0, y, 0.02*[1; 0; 0; 1], zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
assert(isequal(firstRates, againRates));
assert(isequal(size(firstAcceleration), [7 1]));
assert(~isequal(firstRates, otherRates));   % the last step's acceleration does move load
% ... and that load transfer is fcn_VD_wheelsNormalForces': nothing else changes
assert(isequal(firstRates(8:10), otherRates(8:10)));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
y = [20; 0; 0; 66*ones(4,1); 0; 0; 0];
badCalls = { ...
	@() fcn_VD_dt7dofModelForController(0, y(1:7), zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(0, y, zeros(2,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(-1, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]); ...
	@() fcn_VD_dt7dofModelForController(0, y, zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1))};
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

% (none: the function has no FigNum yet; see TO-DO)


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
	% Seven states instead of ten errors
	[vehicle, road] = fcn_INTERNAL_vehicleAndRoad();
	fcn_VD_dt7dofModelForController(0, zeros(7,1), zeros(4,1), zeros(4,1), vehicle, road, 0.9*ones(4,1), 'both', [0; 0]);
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

%% fcn_INTERNAL_vehicleAndRoad
function [vehicle, road] = fcn_INTERNAL_vehicleAndRoad()
% An OLD-style vehicle and a flat road, with every field the 7-DoF
% building blocks read (values are typical of a mid-size car)
vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, ...
	'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, 'Ca', 60000, 'Cx', 70000, ...
	'contact_patch_length', 0.15, 'friction_ratio', 1);
road = struct('bank_angle', 0, 'grade', 0);
end % Ends fcn_INTERNAL_vehicleAndRoad

%% fcn_INTERNAL_resetModel
function fcn_INTERNAL_resetModel(modelName)
% Forgets the model's remembered acceleration (its persistent variable) and
% starts a new step with zero acceleration remembered (its two globals)
global flag_update global_acceleration %#ok<GVMIS>
clear(modelName);
flag_update = true;
global_acceleration = zeros(7,1);
end % Ends fcn_INTERNAL_resetModel
