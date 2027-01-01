% script_test_fcn_VD_wheelsBodyAcceleration.m
% tests fcn_VD_wheelsBodyAcceleration.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofForceEquation
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofForceEquation
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofForceEquation
%   % * Real cases (VDClass W001): same as the single-track
%   %   fcn_VD_st5dofForceEquation when left and right match, braking one
%   %   side yaws the car toward it, bank and grade, wheel spin, bad inputs.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofForceEquation
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsBodyAcceleration
%   % * From script_test_fcn_VD_dt7dofForceEquation, with the cases of
%   %   script_test_fcn_VD_st5dofForceEquation added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsBodyAcceleration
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

%% DEMO case: matching left and right wheels give the single-track answer
figNum = 10001;
titleString = sprintf('DEMO case: same as the single-track model');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0.02, 'grade', 0.01);
axleForces = [200 3000; 100 2500];                 % front, rear axle [Fx Fy]
axleTorques = [100; 20];
axleSteering = [0.05; 0];
axleOfWheel = [1 2 2 1];                           % wheels [FL RL RR FR] (README C5): front, rear, rear, front
wheelForces = axleForces(axleOfWheel,:)/2;         % each axle's force split between its two wheels
wheelTorques = axleTorques(axleOfWheel)/2;
acceleration = fcn_VD_wheelsBodyAcceleration(wheelForces, wheelTorques, axleSteering(axleOfWheel), vehicle, road);

% Check variable types and sizes: [ax; ay; yaw accel; FL RL RR FR wheel spin accel]
assert(isnumeric(acceleration));
assert(isequal(size(acceleration), [7 1]));

% Check variable values against the single-track model
singleTrack = fcn_VD_wheelsBodyAcceleration(axleForces, axleTorques, axleSteering, vehicle, road);
assert(max(abs(acceleration(1:3) - singleTrack(1:3))) < 1E-12);
% (Each wheel carries half the axle's torque and force: same spin acceleration
% if its inertia is half. Here Iw is per wheel, so compare by hand.)
assert(max(abs(acceleration(4:7) - (wheelTorques - vehicle.Re*wheelForces(:,1))/vehicle.Iw)) < 1E-12);


%% DEMO case: accelerations of a cornering vehicle on a flat road (two wheels)
figNum = 10051;
titleString = sprintf('DEMO case: cornering on a flat road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
wheelForces = [200 3000; 100 2500];   % rows front/rear; columns [along the wheel, sideways], N
wheelTorques = [100; 20];             % N-m
steeringAngles = [0.05; 0];           % rad
acceleration = fcn_VD_wheelsBodyAcceleration(wheelForces, wheelTorques, steeringAngles, vehicle, road);

% Check variable types and sizes: [ax; ay; yaw accel; front and rear wheel spin accel]
assert(isnumeric(acceleration));
assert(isequal(size(acceleration), [5 1]));

% Check variable values, by hand
bodyForces = fcn_VD_wheelsForcesToBody(wheelForces, steeringAngles);
assert(abs(acceleration(1) - sum(bodyForces(:,1))/1500) < 1E-12);
assert(abs(acceleration(2) - sum(bodyForces(:,2))/1500) < 1E-12);
assert(abs(acceleration(3) - (1.2*bodyForces(1,2) - 1.4*bodyForces(2,2))/2500) < 1E-12);
assert(max(abs(acceleration(4:5) - ([100; 20] - 0.3*[200; 100])/1.2)) < 1E-12);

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

%% TEST case: no forces on a flat road: no acceleration
figNum = 20001;
titleString = sprintf('TEST case: no forces');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
assert(isequal(fcn_VD_wheelsBodyAcceleration(zeros(4,2), zeros(4,1), zeros(4,1), vehicle, road), zeros(7,1)));

%% TEST case: braking only the left wheels yaws the car to the left
figNum = 20002;
titleString = sprintf('TEST case: one-sided braking');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
brakeForce = 1000;
acceleration = fcn_VD_wheelsBodyAcceleration([-brakeForce 0; -brakeForce 0; 0 0; 0 0], zeros(4,1), zeros(4,1), vehicle, road);   % FL and RL braked
assert(abs(acceleration(1) - (-2*brakeForce/vehicle.m)) < 1E-12);
assert(abs(acceleration(3) - (2*brakeForce*vehicle.d/2/vehicle.Izz)) < 1E-12);
assert(acceleration(3) > 0);

%% TEST case: bank and grade
figNum = 20003;
titleString = sprintf('TEST case: bank and grade');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2);
g = 9.81;
acceleration = fcn_VD_wheelsBodyAcceleration(zeros(4,2), zeros(4,1), zeros(4,1), vehicle, struct('bank_angle', 0.1, 'grade', 0.05));
assert(abs(acceleration(1) - (-g*cos(0.1)*sin(0.05))) < 1E-12);
assert(abs(acceleration(2) - g*sin(0.1)) < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
badCalls = { ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(2,2), zeros(4,1), zeros(4,1), vehicle, road); ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(4,2), zeros(2,1), zeros(4,1), vehicle, road); ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(4,2), zeros(4,1), zeros(4,1), vehicle)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: no forces on a flat road: no acceleration (two wheels)
figNum = 20051;
titleString = sprintf('TEST case: no forces, flat road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
assert(isequal(fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0], [0; 0], vehicle, road), zeros(5,1)));

%% TEST case: bank and grade add gravity's components (two wheels)
figNum = 20052;
titleString = sprintf('TEST case: bank and grade');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
g = 9.81;
acceleration = fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0], [0; 0], vehicle, struct('bank_angle', 0.1, 'grade', 0));
assert(abs(acceleration(1)) < 1E-12);
assert(abs(acceleration(2) - g*sin(0.1)) < 1E-12);
acceleration = fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0], [0; 0], vehicle, struct('bank_angle', 0, 'grade', 0.05));
assert(abs(acceleration(1) - (-g*sin(0.05))) < 1E-12);   % uphill slows the vehicle
assert(abs(acceleration(2)) < 1E-12);

%% TEST case: a wheel with torque and no road force spins up at T/Iw (two wheels)
figNum = 20053;
titleString = sprintf('TEST case: wheel spin-up');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
acceleration = fcn_VD_wheelsBodyAcceleration(zeros(2,2), [60; 0], [0; 0], vehicle, road);
assert(abs(acceleration(4) - 60/1.2) < 1E-12);
assert(acceleration(5)==0);
% A road force that balances the torque (T = Re*Fx): no spin-up
acceleration = fcn_VD_wheelsBodyAcceleration([200 0; 0 0], [60; 0], [0; 0], vehicle, road);
assert(abs(acceleration(4)) < 1E-12);

%% TEST case: steering turns the front force; the wheel's spin uses the force along the wheel (two wheels)
figNum = 20054;
titleString = sprintf('TEST case: steered front force');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
% A pure sideways front tire force, steered 90 degrees, pushes the car backward
acceleration = fcn_VD_wheelsBodyAcceleration([0 1500; 0 0], [0; 0], [pi/2; 0], vehicle, road);
assert(abs(acceleration(1) - (-1)) < 1E-12);
assert(abs(acceleration(2)) < 1E-12);
assert(abs(acceleration(3)) < 1E-12);
assert(isequal(acceleration(4:5), [0; 0]));

%% TEST case: bad inputs stop with an error (two wheels)
figNum = 20055;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'Re', 0.3, 'Iw', 1.2);
road = struct('bank_angle', 0, 'grade', 0);
badCalls = { ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(3,2), [0; 0], [0; 0], vehicle, road); ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0; 0], [0; 0], vehicle, road); ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0], [0; 0; 0], vehicle, road); ...
	@() fcn_VD_wheelsBodyAcceleration(zeros(2,2), [0; 0], [0; 0], vehicle)};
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
theseInputs = {[1 2; 3 4; 5 6; 7 8]*100, [10; 20; 30; 40], [0.05; 0; 0; 0.05], vehicle, struct('grade', 0.02, 'bank_angle', 0.03)};
assert(isequal(fcn_VD_wheelsBodyAcceleration(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsBodyAcceleration(theseInputs{:})));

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
	% Two rows of forces for four wheels errors
	fcn_VD_wheelsBodyAcceleration(zeros(2,2), zeros(4,1), zeros(4,1), ...
		struct('m', 1500, 'Izz', 2500, 'a', 1.2, 'b', 1.4, 'd', 1.6, 'Re', 0.3, 'Iw', 1.2), struct('bank_angle', 0, 'grade', 0));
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
