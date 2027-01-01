% script_test_fcn_VD_brushVehicleDerivatives.m
% tests fcn_VD_brushVehicleDerivatives.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleDerivatives
%   % * First write (W173, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_brushVehicleDerivatives
%   % * Case 20004: slip as a state (W202, D383)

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

%% DEMO case: the same braking car with two and with four wheels
figNum = 10001;
titleString = sprintf('DEMO case: the same braking car with two and with four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
road = struct('grade', 0, 'bank_angle', 0);
% One car, straight ahead at 25 m/s, 2000 N-m of braking on the front axle
car2 = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
car4 = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
spin = 24.5/car2.Re(1);   % a little slower than rolling freely (rad/s)
rates2 = fcn_VD_brushVehicleDerivatives([25; 0; 0; spin; spin; 0; 0; 0], [0 -2000 0], car2, [0; 0], [0.75; 0.75], road, ...
	'longitudinal', fcn_VD_wheelsLayout(2, car2));
rates4 = fcn_VD_brushVehicleDerivatives([25; 0; 0; spin*ones(4,1); 0; 0; 0], [0 -1000 0 0 -1000], car4, [0; 0], 0.75*ones(4,1), road, ...
	'both', fcn_VD_wheelsLayout(4, car4));
assert(isequal(size(rates2), [8 1]) && isequal(size(rates4), [10 1]));
assert(rates2(1) < 0);
assert(abs(rates2(1) - rates4(1)) < 1E-9*abs(rates2(1)));   % the same deceleration
assert(abs(rates4(2)) < 1E-9 && abs(rates4(3)) < 1E-9);     % and no turning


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

%% TEST case: the two models are this function with their own layout
figNum = 20001;
titleString = sprintf('TEST case: the two models are this function with their own layout');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
road = struct('grade', 0.02, 'bank_angle', 0.03);
for N = [2 4]
	modelNames = {'st5dof', 'dt7dof'}; modelName = modelNames{N/2};
	car = fcn_VD_brushModelParameters(vehicleParameters, Model=modelName, FigNum=-1);
	car.TireRelaxationLength = 0.3;
	states = [22; 0.4; 0.25; 21/car.Re(1)*ones(N,1); 10; 5; 0.3];
	frontDoor = str2func(['fcn_VD_' modelName 'Derivatives']);
	for relaxed = [false true]
		if relaxed, states = [states; 800*ones(N,1)]; end %#ok<AGROW>
		arguments5 = {states, [0.03, -300*ones(1,N)], car, [-2; 3], 0.7*ones(N,1), road, 'longitudinal'};
		shared = cell(1,5); direct = cell(1,5); fast = cell(1,5);
		[shared{:}] = fcn_VD_brushVehicleDerivatives(arguments5{:}, fcn_VD_wheelsLayout(N, car));
		[direct{:}] = frontDoor(arguments5{:});
		[fast{:}] = frontDoor(arguments5{:}, -1);
		assert(isequal(shared, direct) && isequal(shared, fast));
	end
end

%% TEST case: bad inputs stop with an error
figNum = 20002;
titleString = sprintf('TEST case: bad inputs stop with an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
car = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
layout2 = fcn_VD_wheelsLayout(2, car); states = [20; 0; 0; 60; 60; 0; 0; 0]; road = struct('grade', 0, 'bank_angle', 0);
badCalls = { ...
	'states', {states(1:7), [0 0 0], car, [0; 0], 0.7, road, 'none', layout2}; ...
	'inputs', {states, [0 0], car, [0; 0], 0.7, road, 'none', layout2}; ...
	'relaxation', {[states; 0; 0], [0 0 0], car, [0; 0], 0.7, road, 'none', layout2}; ...
	'loadTransfer', {states, [0 0 0], car, [0; 0], 0.7, road, 'both', layout2}; ...
	'loadTransfer', {states, [0 0 0], car, [0; 0], 0.7, road, 'sideways', layout2}; ...
	'road', {states, [0 0 0], car, [0; 0], 0.7, struct('grade', 0), 'none', layout2}; ...
	'wheelLayout', {states, [0 0 0], car, [0; 0], 0.7, road, 'none', struct('X', [1; -1])}};
for ith_call = 1:size(badCalls,1)
	errorID = '';
	try
		fcn_VD_brushVehicleDerivatives(badCalls{ith_call,2}{:});
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, ['fcn_VD_brushVehicleDerivatives:' badCalls{ith_call,1}]), 'Bad call %d gave "%s".', ith_call, errorID);
end


%% TEST case: an axle that lifts off gives no tire force, with two wheels too
figNum = 20003;
titleString = sprintf('TEST case: a load below zero is held at zero');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
car = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
road = struct('grade', 0, 'bank_angle', 0);
liftDeceleration = 9.81*car.a/car.h_cg;   % the rear axle carries nothing at this braking (about 2 g)
states = [20; 0.5; 0.1; 60; 60; 0; 0; 0];
for share = [0.9 1.1]
	[~, ~, tireForce] = fcn_VD_st5dofDerivatives(states, [0 0 0], car, [-share*liftDeceleration; 0], [0.75; 0.75], road, 'longitudinal');
	assert(any(tireForce(1,:) ~= 0));                      % the front axle always pushes
	assert(any(tireForce(2,:) ~= 0) == (share < 1));       % the rear one only while it is on the ground
end

%% TEST case: slip as a state: settled, it gives the forces of slip from the speeds (TireSlipStates)
figNum = 20004;
titleString = sprintf('TEST case: slip as a state: settled, it gives the forces of slip from the speeds (TireSlipStates)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
wheelLayout = fcn_VD_wheelsLayout(4, vehicle, FigNum=-1);
vehicle.TireSlipStates = fcn_VD_tireSlipStates("defaults", vehicle, vehicle.m*9.81/4*ones(4,1));
vehicle.TireSlipStates.Locked = false(4,1); vehicle.TireSlipStates.SpinDirection = ones(4,1);
road = struct('grade', 0.02, 'bank_angle', 0.01);
rng(1);
numberSettled = 0;
for ith_try = 1:50
	speed = 2 + 28*rand;
	states = [speed; 0.05*speed*randn; 0.1*randn; speed./vehicle.Re(:).*(1 + 0.1*randn(4,1)); 0; 0; 0.3];
	inputs = [0.05*randn, 100*rand(1,4)];
	[usual, ~, usualForce] = fcn_VD_brushVehicleDerivatives(states, inputs, vehicle, [0.5; 1], 0.8, road, 'both', wheelLayout, -1);
	% The stretches a gripping tire settles to: its speeds across and along
	% the road over the tread's speed
	steering = inputs(1)*wheelLayout.Front;
	velocityX = states(1) - wheelLayout.Y*states(3); velocityY = states(2) + wheelLayout.X*states(3);
	forwardSpeed = velocityX.*cos(steering) + velocityY.*sin(steering); sidewaysSpeed = velocityY.*cos(steering) - velocityX.*sin(steering);
	treadSpeed = vehicle.Re(:).*states(4:7);
	settled = [1 - forwardSpeed./treadSpeed; sidewaysSpeed./treadSpeed];
	[withStates, ~, newForce] = fcn_VD_brushVehicleDerivatives([states; settled], inputs, vehicle, [0.5; 1], 0.8, road, 'both', wheelLayout, -1);
	% (a sliding tire settles elsewhere; those wheels are left out)
	isSettled = all(abs(reshape(withStates(11:18), 4, 2)) < 1E-9, 2);
	assert(all(vecnorm(newForce(isSettled,:) - usualForce(isSettled,:), 2, 2) < 1E-6));
	if all(isSettled)
		assert(max(abs(withStates(1:10) - usual)) < 1E-6);
	end
	numberSettled = numberSettled + sum(isSettled);
end
assert(numberSettled > 100);   % of 200 wheels

% Slip states without their settings stop with an error
errorID = '';
try
	fcn_VD_brushVehicleDerivatives([states; settled], inputs, rmfield(vehicle, 'TireSlipStates'), [0.5; 1], 0.8, road, 'both', wheelLayout);
catch thisError
	errorID = thisError.identifier;
end
assert(strcmp(errorID, 'fcn_VD_brushVehicleDerivatives:slipStates'));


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



%% (the cases above compare fast mode with the checked calls)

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
	% (none)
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
