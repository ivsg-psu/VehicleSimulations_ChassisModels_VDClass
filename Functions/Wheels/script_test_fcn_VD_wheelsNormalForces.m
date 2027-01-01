% script_test_fcn_VD_wheelsNormalForces.m
% tests fcn_VD_wheelsNormalForces.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtNormalForce
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtNormalForce
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtNormalForce
%   % * Real cases (VDClass W001): static split by hand, load transfer
%   %   keeps the total and balances the pitch and roll moments, the
%   %   three transfer types, bank and grade, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofNormalForces
%   % * Renamed from script_test_fcn_VD_dtNormalForce (W043, D066)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofNormalForces
%   % * Wheels in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsNormalForces
%   % * From script_test_fcn_VD_dt7dofNormalForces, with the cases of
%   %   script_test_fcn_VD_st5dofNormalForces added (W171, W172): one function,
%   %   tested for two and for four wheels
%   % * A fast-mode case
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsNormalForces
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

%% DEMO case: wheel loads of a car standing on a flat road
figNum = 10001;
titleString = sprintf('DEMO case: static wheel loads');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
g = 9.81;
normalForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);

% Check variable types and sizes: rows FL RL RR FR
assert(isnumeric(normalForce));
assert(isequal(size(normalForce), [4 1]));

% Check variable values: the front axle carries m*g*b/L, split evenly
assert(max(abs(normalForce - 0.5*1500*g*[1.4; 1.2; 1.2; 1.4]/2.6)) < 1E-9);   % [FL; RL; RR; FR] (README C5)
assert(abs(sum(normalForce) - 1500*g) < 1E-9);


%% DEMO case: a time history of a single-track car (two wheels)


% Inputs
% Define vehicle properties
% The structure that holds the car's physical values
vehicle = fcn_VD_fillTestCar2021("st5dof"); % the 2021 test car: 1600 kg; per axle, [front; rear]

% Define load transfer conditions
type_of_transfer = 'longitudinal';
% type_of_transfer = 'default';

% Define inputs to the vehicle model
road_properties.grade = 0; road_properties.bank_angle = 0; % road properties
acceleration = [2, 0.5]; % acceleration
Period = 3; % Units are seconds. A typical lane change is about 3 to 4 seconds based on experimental highway measurements

% Define items used to determine how long to run sim
TotalTime = 5; % This is how long the simulation will run.
deltaT = 0.01;
N_timeSteps = floor(TotalTime/deltaT)+1; % This is the number of time steps we should have

% Main code
% Run the simulation in MATLAB
% variables to store outputs of Matlab simulation
matlab_Fz = nan(N_timeSteps,2);
matlab_time = nan(N_timeSteps,1);

counter = 1;
for t = 0:deltaT:TotalTime
matlab_time(counter) = t;

% Inputs
ax = acceleration(1)*sin(pi/Period*t);
ay = acceleration(2)*sin(pi/Period*t);

% Normal Forces
normal_force = fcn_VD_wheelsNormalForces([ax;ay],vehicle,road_properties,...
                type_of_transfer);
matlab_Fz(counter,:) = normal_force';

counter = counter+1;
end

% Plot results
fcn_VD_plotTimeNormalForce(matlab_time,matlab_Fz);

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

%% TEST case: braking moves load forward; the total stays m*g; pitch moment balances
figNum = 20001;
titleString = sprintf('TEST case: longitudinal load transfer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
staticForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);
ax = -5;   % braking, m/s^2
brakingForce = fcn_VD_wheelsNormalForces([ax; 0], vehicle, road, 'longitudinal', NumberOfWheels=4);
assert(abs(sum(brakingForce) - sum(staticForce)) < 1E-9);
front = [1 4]; rear = [2 3];   % wheels [FL RL RR FR] (README C5)
assert(all(brakingForce(front) > staticForce(front)) && all(brakingForce(rear) < staticForce(rear)));
% Load moved to the front axle: (front gain)*L = -m*ax*h
assert(abs(sum(brakingForce(front) - staticForce(front))*vehicle.L - (-vehicle.m*ax*vehicle.h_cg)) < 1E-9);

%% TEST case: a left turn moves load to the right wheels; roll moment balances
figNum = 20002;
titleString = sprintf('TEST case: lateral load transfer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
staticForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);
ay = 4;    % to the left, m/s^2
turningForce = fcn_VD_wheelsNormalForces([0; ay], vehicle, road, 'both', NumberOfWheels=4);
assert(abs(sum(turningForce) - sum(staticForce)) < 1E-9);
change = turningForce - staticForce;
left = [1 2]; right = [3 4];   % wheels [FL RL RR FR] (README C5)
assert(all(change(left) < 0) && all(change(right) > 0));
% (right minus left loads) * d/2 = m*ay*h
assert(abs((sum(change(right)) - sum(change(left)))*vehicle.d/2 - vehicle.m*ay*vehicle.h_cg) < 1E-9);

%% TEST case: transfer types: 'longitudinal' ignores ay; 'none' and 'default' give no transfer
figNum = 20003;
titleString = sprintf('TEST case: type of transfer');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
staticForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 'both', NumberOfWheels=4);
assert(max(abs(fcn_VD_wheelsNormalForces([0; 4], vehicle, road, 'longitudinal', NumberOfWheels=4) - staticForce)) < 1E-9);
assert(max(abs(fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'default', NumberOfWheels=4) - staticForce)) < 1E-9);
assert(max(abs(fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'BOTH', NumberOfWheels=4) - fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'both', NumberOfWheels=4))) < 1E-12);

%% TEST case: on a bank or a grade the total is the part of the weight into the road
figNum = 20004;
titleString = sprintf('TEST case: bank and grade');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
g = 9.81;
bankForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, struct('bank_angle', 0.1, 'grade', 0), 'default', NumberOfWheels=4);
assert(abs(sum(bankForce) - 1500*g*cos(0.1)) < 1E-9);
gradeForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, struct('bank_angle', 0, 'grade', 0.1), 'default', NumberOfWheels=4);
assert(abs(sum(gradeForce) - 1500*g*cos(0.1)) < 1E-9);
% Uphill (positive grade, as in fcn_VD_wheelsBodyAcceleration) moves load to the rear
flatForce = fcn_VD_wheelsNormalForces([0; 0], vehicle, struct('bank_angle', 0, 'grade', 0), 'default', NumberOfWheels=4);
assert(gradeForce(2)/gradeForce(1) > flatForce(2)/flatForce(1));   % rear left (2) over front left (1)

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
badCalls = { ...
	@() fcn_VD_wheelsNormalForces([0; 0; 0], vehicle, road, 'both', NumberOfWheels=4); ...
	@() fcn_VD_wheelsNormalForces([0; 0], vehicle, road, 3); ...
	@() fcn_VD_wheelsNormalForces([0; 0], vehicle, road)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end


%% TEST case: a wrong transfer name stops with an error, in fast mode too (B021)
figNum = 20051;
titleString = sprintf('TEST case: wrong transfer names');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5);
road = struct('bank_angle', 0, 'grade', 0);
badNames = {'sideways', 4; 'both', 2; '', 4};   % the name, the number of wheels
for ith_name = 1:size(badNames,1)
	errorID = '';
	try
		fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, badNames{ith_name,1}, NumberOfWheels=badNames{ith_name,2}, FigNum=-1);
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, 'fcn_VD_wheelsNormalForces:loadTransfer'), 'The name "%s" was not refused.', badNames{ith_name,1});
end

%% TEST case: two wheels carry what the four carry, axle by axle
figNum = 20052;
titleString = sprintf('TEST case: axle loads, two and four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

road = struct('bank_angle', 0.05, 'grade', 0.03);
twoWheels = fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'longitudinal', NumberOfWheels=2);
fourWheels = fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'both', NumberOfWheels=4);
assert(max(abs(twoWheels - [fourWheels(1) + fourWheels(4); fourWheels(2) + fourWheels(3)])) < 1E-9);
% Without NumberOfWheels, the vehicle says how many
vehicle.Model = "st5dof";
assert(isequal(fcn_VD_wheelsNormalForces([-5; 4], vehicle, road, 'longitudinal'), twoWheels));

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
theseInputs = {[-3; 1], vehicle, struct('grade', 0.02, 'bank_angle', 0.03), 'both', 'NumberOfWheels', 4};
assert(isequal(fcn_VD_wheelsNormalForces(theseInputs{:}, 'FigNum', -1), fcn_VD_wheelsNormalForces(theseInputs{:})));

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
	% A number instead of the transfer type errors
	fcn_VD_wheelsNormalForces([0; 0], struct('m', 1500, 'a', 1.2, 'b', 1.4, 'L', 2.6, 'd', 1.6, 'h_cg', 0.5), ...
		struct('bank_angle', 0, 'grade', 0), 3);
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
