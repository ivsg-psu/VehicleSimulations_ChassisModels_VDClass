% script_test_fcn_VD_wheelsSlipAngles.m
% tests fcn_VD_wheelsSlipAngles.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtSlipAngle
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtSlipAngle
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtSlipAngle
%   % * Real cases (VDClass W001): by hand from the wheel velocities,
%   %   straight driving, steering only, sideways sliding, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofSlipAngles
%   % * Renamed from script_test_fcn_VD_dtSlipAngle (W043, D066)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsSlipAngles
%   % * From script_test_fcn_VD_dt7dofSlipAngles, with the cases of
%   %   script_test_fcn_VD_st5dofSlipAngles added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsSlipAngles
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

%% DEMO case: slip angles of a cornering car
figNum = 10001;
titleString = sprintf('DEMO case: slip angles while cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
U = 20; V = 0.3; r = 0.2;
steeringAngles = [0.05; 0.05; 0; 0];
slipAngles = fcn_VD_wheelsSlipAngles(U, V, r, steeringAngles, vehicle);

% Check variable types and sizes
assert(isnumeric(slipAngles));
assert(isequal(size(slipAngles), [4 1]));

% Check variable values: the direction each wheel moves, minus where it points
wheelVelocity = fcn_VD_wheelsVelocities(U, V, r, 4, vehicle);
assert(max(abs(slipAngles - (atan(wheelVelocity(:,2)./wheelVelocity(:,1)) - steeringAngles))) < 1E-12);


%% DEMO case: a time history of a single-track car (two wheels)

% Inputs
% Define vehicle properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]

% Define inputs to the vehicle model
U = 24.59; % longitudinal velocity [m/s]
V = 0.0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim
TotalTime = 5; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_alpha = nan(N_timeSteps,2);
matlab_time  = nan(N_timeSteps,1);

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
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(Vx,Vy,yaw_rate,steering_angle,vehicle);
    matlab_alpha(counter,:) = slip_angle';

    counter = counter+1;
end

% Plot results
fcn_VD_plotTimeSlipAngle(matlab_time,matlab_alpha);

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

%% TEST case: driving straight with no steering: no slip
figNum = 20001;
titleString = sprintf('TEST case: straight');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
assert(isequal(fcn_VD_wheelsSlipAngles(20, 0, 0, zeros(4,1), vehicle), zeros(4,1)));

%% TEST case: steering while still moving straight: slip = -steering
figNum = 20002;
titleString = sprintf('TEST case: steering only');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
steeringAngles = [0.1; 0.08; 0; 0];
assert(max(abs(fcn_VD_wheelsSlipAngles(20, 0, 0, steeringAngles, vehicle) + steeringAngles)) < 1E-15);

%% TEST case: sliding sideways with no yaw: every wheel slips atan(V/U)
figNum = 20003;
titleString = sprintf('TEST case: sideways sliding');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
assert(max(abs(fcn_VD_wheelsSlipAngles(10, 1, 0, zeros(4,1), vehicle) - atan(0.1))) < 1E-15);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('a', 1.2, 'b', 1.4, 'd', 1.6);
badCalls = { ...
	@() fcn_VD_wheelsSlipAngles(-1, 0, 0, zeros(4,1), vehicle); ...
	@() fcn_VD_wheelsSlipAngles(20, 0, 0, zeros(3,1), vehicle); ...
	@() fcn_VD_wheelsSlipAngles(20, 0, 0, zeros(4,1))};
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
theseInputs = {20, 0.3, 0.2, [0.05; 0; 0; 0.05], vehicle};
assert(isequal(fcn_VD_wheelsSlipAngles(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsSlipAngles(theseInputs{:})));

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
	% Two steering angles for four wheels errors
	fcn_VD_wheelsSlipAngles(20, 0, 0, zeros(2,1), struct('a', 1.2, 'b', 1.4, 'd', 1.6));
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
