% script_test_fcn_VD_wheelsSlipRatios.m
% tests fcn_VD_wheelsSlipRatios.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtWheelSlip
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheelSlip
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheelSlip
%   % * Real cases (VDClass W001): free rolling, braking and driving by
%   %   hand, locked wheel, limits at +/-1, wheel moving backward, steered
%   %   wheels, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheelSlips
%   % * Renamed from script_test_fcn_VD_dtWheelSlip (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheelSlips
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsSlipRatios
%   % * From script_test_fcn_VD_dt7dofWheelSlips, with the cases of
%   %   script_test_fcn_VD_st5dofWheelSlips added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsSlipRatios
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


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

%% DEMO case: wheel slip while driving straight, braking the front wheels and driving the rear
figNum = 10001;
titleString = sprintf('DEMO case: braking front, driving rear');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
U = 20;
freeRolling = U/vehicle.Re;                       % rad/s
wheelSpeeds = freeRolling*[0.9; 1.05; 1.05; 0.9]; % [FL RL RR FR]: front slower, rear faster
wheelSlip = fcn_VD_wheelsSlipRatios(U, 0, 0, wheelSpeeds, zeros(4,1), vehicle);

% Check variable types and sizes
assert(isnumeric(wheelSlip));
assert(isequal(size(wheelSlip), [4 1]));

% Check variable values: slip = (Re*omega - v)/v
assert(max(abs(wheelSlip - [-0.1; 0.05; 0.05; -0.1])) < 1E-12);


%% DEMO case: a time history of a single-track car (two wheels)


% Inputs
% Define vehicle properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]

% Define inputs to the vehicle model
U = 24.59; % longitudinal velocity [m/s]
V = 0.0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
omega = 0.98*U/vehicle.Re*ones(2,1); % angular velocity of wheel [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim
TotalTime = 5; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_kappa = nan(N_timeSteps,2);
matlab_time = nan(N_timeSteps,1);

counter = 1;
for t = 0:deltaT:TotalTime
    matlab_time(counter) = t;

    % Inputs
    delta_f = (1-1*(0<t-Period))*steering_amplitude*sin((2*pi/Period)*t); % front steering angle
    steering_angle = [delta_f; 0];

    Vx = abs(U*sin((0.5*pi/Period)*t + pi/2));
    Vy = V*sin((pi/Period)*t);
    yaw_rate = r*sin((2*pi/Period)*t);

    % Slips
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(Vx,Vy,yaw_rate,omega,steering_angle,vehicle);
    matlab_kappa(counter,:) = wheel_slip';

    counter = counter+1;
end

% Plot results
fcn_VD_plotTimeWheelSlip(matlab_time,matlab_kappa);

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

%% TEST case: free rolling wheels have no slip, even while yawing
figNum = 20001;
titleString = sprintf('TEST case: free rolling');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
U = 15; V = 0; r = 0.1;
wheelVelocity = fcn_VD_wheelsVelocities(U, V, r, 4, vehicle);   % no steering: speed along each wheel is its x speed
wheelSlip = fcn_VD_wheelsSlipRatios(U, V, r, wheelVelocity(:,1)/vehicle.Re, zeros(4,1), vehicle);
assert(max(abs(wheelSlip)) < 1E-12);

%% TEST case: a locked wheel slips -1; a spinning wheel is limited to +1
figNum = 20002;
titleString = sprintf('TEST case: locked and spinning wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
U = 20;
wheelSlip = fcn_VD_wheelsSlipRatios(U, 0, 0, [0; 5*U/vehicle.Re; 5*U/vehicle.Re; 0], zeros(4,1), vehicle);   % front locked, rear spinning
assert(isequal(wheelSlip, [-1; 1; 1; -1]));

%% TEST case: steered wheels use the speed along the wheel
figNum = 20003;
titleString = sprintf('TEST case: steered wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
U = 20; steering = 0.2;
% Driving straight with the front wheels steered: speed along them is U*cos(steering)
alongWheel = U*cos(steering);
wheelSlip = fcn_VD_wheelsSlipRatios(U, 0, 0, [alongWheel; U; U; alongWheel]/vehicle.Re, [steering; 0; 0; steering], vehicle);   % [FL RL RR FR]
assert(max(abs(wheelSlip)) < 1E-12);

%% TEST case: a wheel moving backward along itself has zero slip
figNum = 20004;
titleString = sprintf('TEST case: wheels moving backward');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
% Spinning in place to the left (U = 0, r = 1): the left wheels move
% backward at 0.8 m/s (slip set to 0); the right wheels move forward at
% 0.8 m/s with the wheels not turning (slip -1)
wheelSlip = fcn_VD_wheelsSlipRatios(0, 0, 1, zeros(4,1), zeros(4,1), vehicle);
assert(isequal(wheelSlip, [0; 0; -1; -1]));   % [FL RL RR FR]: left 0, right -1
% A stopped car with a spinning wheel: limited to +1 (the zero speed is
% replaced by eps to avoid dividing by zero)
wheelSlip = fcn_VD_wheelsSlipRatios(0, 0, 0, [10; 0; 0; 0], zeros(4,1), vehicle);
assert(wheelSlip(1)==1);

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3);
badCalls = { ...
	@() fcn_VD_wheelsSlipRatios(-1, 0, 0, ones(4,1), zeros(4,1), vehicle); ...
	@() fcn_VD_wheelsSlipRatios(20, 0, 0, ones(3,1), zeros(4,1), vehicle); ...
	@() fcn_VD_wheelsSlipRatios(20, 0, 0, ones(4,1), zeros(2,1), vehicle); ...
	@() fcn_VD_wheelsSlipRatios(20, 0, 0, ones(4,1), zeros(4,1))};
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



%% FAST case: fast mode gives the same answer as the checked call
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5, 'Re', 0.3, 'Iw', 1.2, ...
	'Ca', 45000, 'Cx', 90000, 'contact_patch_length', 0.18, 'friction_ratio', 1);
theseInputs = {20, 0.3, 0.2, [60; 66; 67; 61], [0.05; 0; 0; 0.05], vehicle};
assert(isequal(fcn_VD_wheelsSlipRatios(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsSlipRatios(theseInputs{:})));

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
	% Three wheel speeds for four wheels errors
	fcn_VD_wheelsSlipRatios(20, 0, 0, ones(3,1), zeros(4,1), struct('a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3));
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
