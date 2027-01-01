%% script_test_fcn_VD_st5dofModel.m
% This script tests MATLAB function 'fcn_VD_st5dofModel'

% REVISION HISTORY:
%
% 2021_08_13 by Satya Prasad, szm888@psu.edu
% - First write of function
%
% 2025_12_29 by Sean Brennan, sbrennan@psu.edu
% - Updated header formatting and comments
% - Updated tab stops
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * The %% headings after "Prepare the workspace" are now plain
%   %   comments, so the calculation is one section: each %%
%   %   section used variables from the one before, and some
%   %   headings sat inside the for loop, so the sections failed
%   %   when run alone (fcn_DebugTools_testRepoForRelease runs them
%   %   one at a time). No code changed. VDCore W065.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * Each time step calls fcn_VD_simulateRungeKutta for one step
%   %   instead of fcn_VD_RungeKutta (W005, Q110). Same results: largest
%   %   difference 2E-13 in the states, 1E-12 m in the pose (rounding),
%   %   checked by running the script before and after
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * The car comes from fcn_VD_fillTestCar2021, with normal tire
%   %   stiffnesses (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * The last step's acceleration is passed to the model, not kept in
%   %   global variables (W135)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2025_12_29 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Set up the workspace
close all; % close all the plots
setenv('MATLABFLAG_VD_WARN_CHECKINPUTSTOFUNCTIONS','1');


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
% Figures start with 1 (1XXXXXX: DEMO cases)

%% DEMO case: a lane change, one Runge-Kutta step at a time
% Inputs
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
% Define vehicle properties
% The structure that holds the car's physical values
clear vehicle
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]

% Define initial conditions
% Parameters and initial conditions for matlab model
U = 25; % longitudinal velocity of vehicle [m/s]
V = 0; % lateral velocity [m/s]
r = 0; % yaw rate [rad/s]
omega = U*ones(2,1)/vehicle.Re; % angular velocity of wheel [rad/s]
east = 0; north = 0; heading = 0; % initial pose
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
friction_coefficient = [0.9; 0.9];

% Define load transfer conditions
type_of_transfer = 'longitudinal';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
% Items used to define steering input
steering_amplitude = 2*pi/180; % 2 degrees of steering amplitude for input sinewave
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements
wheel_torque = [0; 5]; % wheel torque [Nm]

% Define items used to determine how long to run sim
TotalTime = 1.5*Period; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_time = nan(N_timeSteps,1);
matlab_States = nan(N_timeSteps,7); matlab_pose = nan(N_timeSteps,3);
matlab_alpha = nan(N_timeSteps,2); matlab_kappa = nan(N_timeSteps,2);
matlab_Fz = nan(N_timeSteps,2);
matlab_Fx = nan(N_timeSteps,2); matlab_Fy = nan(N_timeSteps,2);

previous_acceleration = [0; 0]; % ax, ay of the step before (load transfer): none yet
input_states = [U;V;r;omega;east;north;heading]; % initial conditions
counter = 1;
for t = 0:deltaT:TotalTime
    matlab_time(counter) = t;
    matlab_States(counter,1:5) = input_states(1:5)';
    matlab_pose(counter,:)     = input_states(6:8)';

    % Estimate Steering Input for time 't'
    delta_f = (1-1*(0<t-Period))*steering_amplitude*sin((2*pi/Period)*t); % front steering angle [rad]
    steering_angle = [delta_f; 0];

    % Estimate Slips for time 't'
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);
    matlab_alpha(counter,:) = slip_angle';
    matlab_kappa(counter,:) = wheel_slip';

    % Call to 7-DoF Vehicle Model
    % One Runge-Kutta step, from t to t+deltaT, with the column-wise solver
    % (W005). This for loop does the time stepping, as in
    % fcn_VD_st2dofClosedLoopRK4
    model_rates = @(t,y,~) fcn_VD_st5dofModel(t,y,...
        steering_amplitude,Period,wheel_torque,...
        vehicle,road_properties,friction_coefficient,type_of_transfer,[],previous_acceleration);
    stepStates = fcn_VD_simulateRungeKutta(model_rates,input_states,[t; t+deltaT],FigNum=-1);
    [~, acceleration] = model_rates(t,input_states); % at the step's start
    y = stepStates(end,:)';
    U = y(1); V = y(2); r = y(3); omega = y(4:5);
    input_states = y; clear y;
    matlab_States(counter,6:7) = acceleration(1:2)';
    previous_acceleration = acceleration(1:2);

    % Estimate Normal Forces for time 't'
    if 1==counter
        normal_force = fcn_VD_wheelsNormalForces([0;0],vehicle,road_properties,...
            type_of_transfer);
    else
        normal_force = fcn_VD_wheelsNormalForces(matlab_States(counter-1,6:7)',vehicle,...
            road_properties,type_of_transfer);
    end
    matlab_Fz(counter,:) = normal_force';

    % Estimate Tire forces for time 't'
    tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
        friction_coefficient,vehicle);
    matlab_Fx(counter,:) = tire_force(:,1)';
    matlab_Fy(counter,:) = tire_force(:,2)';

    counter = counter+1;
end

% Plot results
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
fcn_VD_plotTimeWheelSpeed(matlab_time,matlab_States(:,(4:5)));

fcn_VD_plotTimeLongitudinalVelocity(matlab_time,matlab_States(:,1));
fcn_VD_plotTimeLateralVelocity(matlab_time,matlab_States(:,2));
fcn_VD_plotTimeYawRate(matlab_time,matlab_States(:,3));
fcn_VD_plotTimeLongitudinalAcceleration(matlab_time,matlab_States(:,6));
fcn_VD_plotTimeLateralAcceleration(matlab_time,matlab_States(:,7));

fcn_VD_plotTrajectory(matlab_pose(:,[1,2]));
fcn_VD_plotTimeYaw(matlab_time,matlab_pose(:,3));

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
% Figures start with 2 (2XXXXXX: TEST cases)
% (none yet)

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
% Figures start with 8 (8XXXXXX: FAST cases)
% (none yet)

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
% (none yet)

%% Fail conditions
if 1==0
    % (none yet)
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none)
