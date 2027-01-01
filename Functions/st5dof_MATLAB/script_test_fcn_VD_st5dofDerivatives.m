% script_test_fcn_VD_st5dofDerivatives.m
% tests fcn_VD_st5dofDerivatives.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_st5dofDerivatives
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofDerivatives
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofDerivatives
%   % * New case for the third output, tireForce (W107)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: the Prius at 55 mph, steering 1 degree, braking lightly
figNum = 10001;
titleString = sprintf('DEMO case: one derivative, Prius at 55 mph');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
U = 55*0.44704;
states = [U; 0; 0; U./vehicle.Re; 0; 0; 0];       % rolling freely, straight
road = struct('grade', 0, 'bank_angle', 0);
[dStatesDt, acceleration] = fcn_VD_st5dofDerivatives(states, [1*pi/180, -300, -150], vehicle, [0; 0], [0.75; 0.75], road, 'longitudinal');

% Check variable types
assert(isnumeric(dStatesDt));
assert(isnumeric(acceleration));

% Check variable sizes
assert(isequal(size(dStatesDt), [8 1]));
assert(isequal(size(acceleration), [5 1]));

% Check variable values: steering left starts a left yaw; the brake
% torque slows the wheels; position moves forward at U
assert(dStatesDt(3) > 0);
assert(all(dStatesDt(4:5) < 0));
assert(abs(dStatesDt(6) - U) < 1E-12);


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

%% TEST case: the same derivative as the old fcn_VD_st5dofModel
figNum = 20001;
titleString = sprintf('TEST case: same as fcn_VD_st5dofModel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The old model reads its steering from a built-in sine and its
% load-transfer memory from globals; give it the same values, with drag
% and rolling resistance off (the old model has neither).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
vehicle.AeroDragFactor = 0;
vehicle.RollingResistanceCoefficient = 0;
road = struct('grade', 0.02, 'bank_angle', 0.01);
global flag_update global_acceleration %#ok<GVMIS>
randomStream = RandStream('mt19937ar','Seed',1);
worstDifference = 0;
for ith_case = 1:50
	U = 5 + 30*rand(randomStream);
	states = [U; 0.5*randn(randomStream); 0.2*randn(randomStream); (U./vehicle.Re).*(1 + 0.05*randn(randomStream,2,1)); randn(randomStream,3,1)];
	steeringAmplitude = 0.05*randn(randomStream); period = 3; thisTime = 0.7;
	torques = 500*randn(randomStream,2,1); mu = [0.9; 0.8];
	delayedAcceleration = randn(randomStream,5,1);
	global_acceleration = delayedAcceleration; flag_update = true;
	clear fcn_VD_st5dofModel;   % its persistent load-transfer memory starts fresh
	oldDerivative = fcn_VD_st5dofModel(thisTime, states, steeringAmplitude, period, torques, vehicle, road, mu, 'longitudinal', -1);
	delta = steeringAmplitude*sin((2*pi/period)*thisTime);
	newDerivative = fcn_VD_st5dofDerivatives(states, [delta torques'], vehicle, delayedAcceleration(1:2), mu, road, 'longitudinal', -1);
	worstDifference = max(worstDifference, max(abs(oldDerivative - newDerivative)./max(1, abs(oldDerivative))));
end
clear global flag_update global_acceleration
fprintf(1,'   worst relative difference from the old model: %.2g\n', worstDifference);
assert(worstDifference < 1E-12);

%% TEST case: drag and rolling resistance subtract exactly their force
figNum = 20002;
titleString = sprintf('TEST case: drag and rolling resistance');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
noDrag = vehicle; noDrag.AeroDragFactor = 0; noDrag.RollingResistanceCoefficient = 0;
U = 30;
states = [U; 0; 0; U./vehicle.Re; 0; 0; 0];
road = struct('grade', 0, 'bank_angle', 0);
[~, accelerationWith] = fcn_VD_st5dofDerivatives(states, [0 0 0], vehicle, [0; 0], [0.75; 0.75], road, 'none');
[~, accelerationWithout] = fcn_VD_st5dofDerivatives(states, [0 0 0], noDrag, [0; 0], [0.75; 0.75], road, 'none');
expectedDifference = -(vehicle.AeroDragFactor*U^2 + vehicle.RollingResistanceCoefficient*vehicle.m*9.81)/vehicle.m;
assert(abs((accelerationWith(1) - accelerationWithout(1)) - expectedDifference) < 1E-12);

%% TEST case: locked wheels slide at mu g (no NaN)
figNum = 20003;
titleString = sprintf('TEST case: locked wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Both wheels stopped while the car moves at 20 m/s, flat road, no load
% transfer, no drag: the tires slide, and the car slows at about mu g.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
states = [20; 0; 0; 0; 0; 0; 0; 0];
road = struct('grade', 0, 'bank_angle', 0);
[dStatesDt, acceleration] = fcn_VD_st5dofDerivatives(states, [0 -2000 -1000], vehicle, [0; 0], [0.75; 0.75], road, 'none');
assert(all(isfinite(dStatesDt)));
fprintf(1,'   locked-wheel deceleration %.4f g\n', -acceleration(1)/9.81);
assert(abs(-acceleration(1)/9.81 - 0.75) < 0.01);

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
road = struct('grade', 0, 'bank_angle', 0);
goodStates = [20; 0; 0; 60; 60; 0; 0; 0];
badCalls = { ...
	@() fcn_VD_st5dofDerivatives(goodStates', [0 0 0], vehicle, [0; 0], 0.75, road, 'none'); ...      % row states
	@() fcn_VD_st5dofDerivatives(goodStates, [0 0], vehicle, [0; 0], 0.75, road, 'none'); ...         % two inputs
	@() fcn_VD_st5dofDerivatives(goodStates, [0 0 0], vehicleParameters, [0; 0], 0.75, road, 'none'); ... % standard structure, not mapped
	@() fcn_VD_st5dofDerivatives(goodStates, [0 0 0], vehicle, [0; 0], 0.75, struct('grade',0), 'none')};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: the tire forces given out are the ones the derivatives used
figNum = 20005;
titleString = sprintf('TEST case: tireForce output agrees with the accelerations');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Sliding sideways with no steering: each wheel's frame is the body's, so
% ay = (sum of the lateral tire forces)/m and dr/dt = (a Fy_front - b
% Fy_rear)/Izz exactly (no bank, no grade)
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
road = struct('grade', 0, 'bank_angle', 0);
states = [20; 0.8; 0.1; 20./vehicle.Re; 0; 0; 0];
[~, acceleration, tireForce] = fcn_VD_st5dofDerivatives(states, [0 0 0], vehicle, [0; 0], [0.75; 0.75], road, 'none');
assert(isequal(size(tireForce), [2 2]));
assert(abs(acceleration(2) - sum(tireForce(:,2))/vehicle.m) < 1E-9);
assert(abs(acceleration(3) - (vehicle.a*tireForce(1,2) - vehicle.b*tireForce(2,2))/vehicle.Izz) < 1E-9);
assert(all(tireForce(:,2) < 0));   % sliding left, the tires push right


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

%% Basic fast mode - NO FIGURE, FAST MODE, same answer
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters);
road = struct('grade', 0, 'bank_angle', 0);
states = [20; 0.1; 0.05; 63; 63; 0; 0; 0];
normalAnswer = fcn_VD_st5dofDerivatives(states, [0.02 100 0], vehicle, [0; 0], 0.75, road, 'longitudinal');
fastAnswer = fcn_VD_st5dofDerivatives(states, [0.02 100 0], vehicle, [0; 0], 0.75, road, 'longitudinal', -1);
assert(isequal(normalAnswer, fastAnswer));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 1000;
tic;
for ith_test = 1:Niterations
	dStatesDt = fcn_VD_st5dofDerivatives(states, [0.02 100 0], vehicle, [0; 0], 0.75, road, 'longitudinal');
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	dStatesDt = fcn_VD_st5dofDerivatives(states, [0.02 100 0], vehicle, [0; 0], 0.75, road, 'longitudinal', -1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% The standard structure must first go through fcn_VD_brushModelParameters
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	fcn_VD_st5dofDerivatives([20; 0; 0; 60; 60; 0; 0; 0], [0 0 0], vehicleParameters, [0; 0], 0.75, struct('grade',0,'bank_angle',0), 'none');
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
