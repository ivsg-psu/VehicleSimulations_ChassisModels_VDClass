% script_test_fcn_VD_tireBrushForces.m
% tests fcn_VD_tireBrushForces.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtTireForceBrush
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtTireForceBrush
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtTireForceBrush
%   % * Real cases (VDClass W001): no slip, linear range (F = -Ca*alpha,
%   %   F = Cx*s), signs (ISO), full sliding at mu*Fz, never above mu*Fz,
%   %   bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofTireForcesBrush
%   % * Renamed from script_test_fcn_VD_dtTireForceBrush (W043, D066)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushForces
%   % * From script_test_fcn_VD_dt7dofTireForcesBrush, with the cases of
%   %   script_test_fcn_VD_st5dofTireForcesBrush added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushForces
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

%% DEMO case: tire forces while cornering and braking
figNum = 10001;
titleString = sprintf('DEMO case: cornering and braking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);   % cornering and longitudinal stiffness, N/rad and N
slipAngles = [2; 2; 1; 1]*pi/180;
wheelSlips = [-0.02; -0.02; 0; 0];
normalForces = [4500; 4500; 3500; 3500];
friction = 0.9*ones(4,1);
tireForce = fcn_VD_tireBrushForces(slipAngles, wheelSlips, normalForces, friction, vehicle);

% Check variable types and sizes: rows FL RL RR FR, columns [Fx Fy]
assert(isnumeric(tireForce));
assert(isequal(size(tireForce), [4 2]));

% Check variable values: braking gives negative Fx at the front; a
% positive slip angle gives a negative (rightward) Fy (ISO); no force is
% bigger than friction allows
assert(all(tireForce(1:2,1) < 0) && all(tireForce(3:4,1)==0));
assert(all(tireForce(:,2) < 0));
assert(all(sqrt(sum(tireForce.^2, 2)) <= friction.*normalForces + 1E-9));


%% DEMO case: a time history of a single-track car (two wheels)


% Inputs
% Define vehicle properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]

% Define load transfer conditions
type_of_transfer = 'longitudinal';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
U = 24.59; % longitudinal velocity [m/s]
V = 0; % lateral velocity [m/s]
r = 0.5; % yaw rate [rad/s]
omega = 0.98*U/vehicle.Re*ones(2,1); % angular velocity of wheel [rad/s]
steering_amplitude = 2*pi/180; % front steering angle [rad]
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
acceleration = [2, 0.5]; % acceleration
friction_coefficient = [0.9; 0.9];
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim
TotalTime = 5; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_Fx = nan(N_timeSteps,2); matlab_Fy = nan(N_timeSteps,2);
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

    ax = acceleration(1)*sin(pi/Period*t);
    ay = acceleration(2)*sin(pi/Period*t);

    % Slips
    % Slip Angle/Lateral Slip
    slip_angle = fcn_VD_wheelsSlipAngles(Vx,Vy,yaw_rate,steering_angle,vehicle);
    % Wheel Slip/Longitudinal Slip
    wheel_slip = fcn_VD_wheelsSlipRatios(Vx,Vy,yaw_rate,omega,steering_angle,vehicle);

    % Normal Forces
    normal_force = fcn_VD_wheelsNormalForces([ax;ay],vehicle,road_properties,...
        type_of_transfer);

    % Tire Forces
    tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
        friction_coefficient,vehicle);
    matlab_Fx(counter,:) = tire_force(:,1)';
    matlab_Fy(counter,:) = tire_force(:,2)';

    counter = counter+1;
end

% Plot results
fcn_VD_plotTimeLongitudinalTireForce(matlab_time,matlab_Fx);
fcn_VD_plotTimeLateralTireForce(matlab_time,matlab_Fy);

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

%% TEST case: no slip, no force
figNum = 20001;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
tireForce = fcn_VD_tireBrushForces(zeros(4,1), zeros(4,1), 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(max(abs(tireForce), [], 'all') < 1E-9);

%% TEST case: tiny slips: linear range, F = -Ca*alpha and F = Cx*s
figNum = 20002;
titleString = sprintf('TEST case: linear range');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
smallSlip = 1E-5;
tireForce = fcn_VD_tireBrushForces(smallSlip*[1; 0; 1; 0], smallSlip*[0; 1; 0; 1], 4000*ones(4,1), 0.9*ones(4,1), vehicle);
assert(max(abs(tireForce([1 3],2) - (-vehicle.Ca*smallSlip))) < 1E-3*vehicle.Ca*smallSlip);
assert(max(abs(tireForce([2 4],1) - vehicle.Cx*smallSlip/(1 + smallSlip))) < 1E-3*vehicle.Cx*smallSlip);

%% TEST case: full sliding: the force is exactly mu*Fz, along the slip
figNum = 20003;
titleString = sprintf('TEST case: full sliding');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
normalForces = 4000*ones(4,1);
friction = [0.3; 0.5; 0.9; 1.0];
tireForce = fcn_VD_tireBrushForces(0.5*ones(4,1), zeros(4,1), normalForces, friction, vehicle);
assert(max(abs(sqrt(sum(tireForce.^2, 2)) - friction.*normalForces)) < 1E-6);
assert(max(abs(tireForce(:,1))) < 1E-9);   % pure cornering slip: no Fx

%% TEST case: over a grid of slips the force never exceeds mu*Fz
figNum = 20004;
titleString = sprintf('TEST case: friction limit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
largestRatio = 0;
for slipAngle = linspace(-0.3, 0.3, 13)
	for wheelSlip = linspace(-0.5, 0.5, 11)
		tireForce = fcn_VD_tireBrushForces(slipAngle*ones(4,1), wheelSlip*ones(4,1), 4000*ones(4,1), 0.8*ones(4,1), vehicle);
		largestRatio = max(largestRatio, max(sqrt(sum(tireForce.^2, 2))/(0.8*4000)));
	end
end
fprintf(1,'   largest |F|/(mu*Fz): %.6f\n', largestRatio);
assert(largestRatio <= 1 + 1E-9);

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'Cx', 80000);
badCalls = { ...
	@() fcn_VD_tireBrushForces(zeros(2,1), zeros(4,1), ones(4,1), ones(4,1), vehicle); ...
	@() fcn_VD_tireBrushForces(zeros(4,1), zeros(4,1), ones(3,1), ones(4,1), vehicle); ...
	@() fcn_VD_tireBrushForces(zeros(4,1), zeros(4,1), ones(4,1), ones(4,1))};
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
theseInputs = {[0.05; 0.02], [-0.05; 0], [4000; 3500], [0.7; 0.4], vehicle};
assert(isequal(fcn_VD_tireBrushForces(theseInputs{:}, 'FigNum', -1), fcn_VD_tireBrushForces(theseInputs{:})));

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
	% Two slip angles for four wheels errors
	fcn_VD_tireBrushForces(zeros(2,1), zeros(4,1), ones(4,1), ones(4,1), struct('Ca', 60000, 'Cx', 80000));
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
