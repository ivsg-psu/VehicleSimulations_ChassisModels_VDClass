% script_test_fcn_VD_dt7dofDerivatives.m
% tests fcn_VD_dt7dofDerivatives.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dt7dofDerivatives
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
%   % * First write (W036). Each section makes its own inputs, so it
%   %   passes when run alone.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
%   % * New case for the third output, tireForce (W107)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
%   % * TEST 20007: 8-value inputs, a steering angle per wheel (W018)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
%   % * Per-wheel values in README C5's order FL RL RR FR (W018 stage 3)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
%   % * Gives fcn_VD_dt7dofModel its last acceleration as an input (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofDerivatives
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
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
U = 55*0.44704;
states = [U; 0; 0; U./vehicle.Re; 0; 0; 0];       % rolling freely, straight
road = struct('grade', 0, 'bank_angle', 0);
% Inputs: steering (rad), then the torque of each wheel [FL RL RR FR], N-m
[dStatesDt, acceleration] = fcn_VD_dt7dofDerivatives(states, [1*pi/180, -150, -75, -75, -150], vehicle, [0; 0], 0.75, road, 'both');

% Check variable types
assert(isnumeric(dStatesDt));
assert(isnumeric(acceleration));

% Check variable sizes
assert(isequal(size(dStatesDt), [10 1]));
assert(isequal(size(acceleration), [7 1]));

% Check variable values: steering left starts a left yaw; the brake
% torque slows the wheels; position moves forward at U
assert(dStatesDt(3) > 0);
assert(all(dStatesDt(4:7) < 0));
assert(abs(dStatesDt(8) - U) < 1E-12);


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

%% TEST case: the same derivative as the old fcn_VD_dt7dofModel
figNum = 20001;
titleString = sprintf('TEST case: same as fcn_VD_dt7dofModel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The old model reads its steering from a built-in sine; give it the same
% values and the same last acceleration (for load transfer), with drag
% and rolling resistance off (the old model has neither). Every wheel
% keeps a positive load here, so the new lift-off limit does not act.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
vehicle.AeroDragFactor = 0;
vehicle.RollingResistanceCoefficient = 0;
road = struct('grade', 0.02, 'bank_angle', 0.01);
randomStream = RandStream('mt19937ar','Seed',1);
worstDifference = 0;
transferTypes = {'both','longitudinal','default'};
for ith_case = 1:60
	U = 5 + 30*rand(randomStream);
	states = [U; 0.5*randn(randomStream); 0.2*randn(randomStream); (U./vehicle.Re).*(1 + 0.05*randn(randomStream,4,1)); randn(randomStream,3,1)];
	steeringAmplitude = 0.05*randn(randomStream); period = 3; thisTime = 0.7;
	torques = 300*randn(randomStream,4,1); mu = [0.9; 0.85; 0.8; 0.75];
	delayedAcceleration = 2*randn(randomStream,7,1);
	thisTransfer = transferTypes{mod(ith_case,3)+1};
	oldDerivative = fcn_VD_dt7dofModel(thisTime, states, steeringAmplitude, period, torques, vehicle, road, mu, thisTransfer, delayedAcceleration(1:2));
	delta = steeringAmplitude*sin((2*pi/period)*thisTime);
	newDerivative = fcn_VD_dt7dofDerivatives(states, [delta torques'], vehicle, delayedAcceleration(1:2), mu, road, thisTransfer, -1);
	worstDifference = max(worstDifference, max(abs(oldDerivative - newDerivative)./max(1, abs(oldDerivative))));
end
fprintf(1,'   worst relative difference from the old model: %.2g\n', worstDifference);
assert(worstDifference < 1E-12);

%% TEST case: with no yaw rate, the double track equals the single track
figNum = 20002;
titleString = sprintf('TEST case: matches st5dof when left and right are equal');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% With r = 0 both wheels of an axle see the same velocity, so with equal
% torques left and right, the four-wheel model must give the same body
% motion as the single-track model (whose axle values are the sums).
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
doubleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
road = struct('grade', 0.01, 'bank_angle', 0);
U = 25; V = 0.4; omegaFront = 1.02*U/singleTrack.Re(1); omegaRear = 0.97*U/singleTrack.Re(2);
delta = 0.02; torqueFront = -400; torqueRear = -200;
stDerivative = fcn_VD_st5dofDerivatives([U; V; 0; omegaFront; omegaRear; 0; 0; 0.3], [delta torqueFront torqueRear], ...
	singleTrack, [-2; 0], 0.75, road, 'longitudinal');
% Wheels [FL RL RR FR]: front wheels are slots 1 and 4, rear 2 and 3
dtDerivative = fcn_VD_dt7dofDerivatives([U; V; 0; omegaFront; omegaRear; omegaRear; omegaFront; 0; 0; 0.3], ...
	[delta torqueFront/2 torqueRear/2 torqueRear/2 torqueFront/2], doubleTrack, [-2; 0], 0.75, road, 'longitudinal');
stCompare = stDerivative([1 2 3 4 5 6 7 8]);
dtCompare = dtDerivative([1 2 3 4 5 8 9 10]);   % omegaFL (front), omegaRL (rear)
fprintf(1,'   largest difference from st5dof: %.2g\n', max(abs(stCompare - dtCompare)));
assert(max(abs(stCompare - dtCompare)./max(1,abs(stCompare))) < 1E-12);
assert(abs(dtDerivative(4) - dtDerivative(7)) < 1E-9 && abs(dtDerivative(5) - dtDerivative(6)) < 1E-9);

%% TEST case: locked wheels slide at mu g (no NaN)
figNum = 20003;
titleString = sprintf('TEST case: locked wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
vehicle.AeroDragFactor = 0; vehicle.RollingResistanceCoefficient = 0;
states = [20; 0; 0; 0; 0; 0; 0; 0; 0; 0];
road = struct('grade', 0, 'bank_angle', 0);
[dStatesDt, acceleration] = fcn_VD_dt7dofDerivatives(states, [0 -1000 -500 -500 -1000], vehicle, [0; 0], 0.75, road, 'none');   % [FL RL RR FR]
assert(all(isfinite(dStatesDt)));
fprintf(1,'   locked-wheel deceleration %.4f g\n', -acceleration(1)/9.81);
assert(abs(-acceleration(1)/9.81 - 0.75) < 0.01);

%% TEST case: a lifted wheel makes no force (no NaN)
figNum = 20004;
titleString = sprintf('TEST case: wheel lift');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A lateral acceleration of 3 g (impossible, but it tests the limit)
% moves more than all the load off the left wheels.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
U = 20;
states = [U; 0; 0.3; U./vehicle.Re; 0; 0; 0];
road = struct('grade', 0, 'bank_angle', 0);
[dStatesDt, acceleration] = fcn_VD_dt7dofDerivatives(states, [0.05 0 0 0 0], vehicle, [0; 3*9.81], 0.75, road, 'both');
assert(all(isfinite(dStatesDt)));
% The left wheels (FL and RL, slots 1 and 2) carry nothing, so no tire
% force spins them up or down
assert(all(abs(acceleration([4 5])) < 1E-9));

%% TEST case: bad inputs stop with an error
figNum = 20005;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
road = struct('grade', 0, 'bank_angle', 0);
goodStates = [20; 0; 0; 60; 60; 60; 60; 0; 0; 0];
badCalls = { ...
	@() fcn_VD_dt7dofDerivatives(goodStates', [0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'none'); ...      % row states
	@() fcn_VD_dt7dofDerivatives(goodStates, [0 0 0], vehicle, [0; 0], 0.75, road, 'none'); ...          % three inputs
	@() fcn_VD_dt7dofDerivatives(goodStates, [0 0 0 0 0], vehicleParameters, [0; 0], 0.75, road, 'none'); ... % standard structure
	@() fcn_VD_dt7dofDerivatives(goodStates, [0 0 0 0 0], singleTrack, [0; 0], 0.75, road, 'none'); ...  % per-axle structure
	@() fcn_VD_dt7dofDerivatives(goodStates, [0 0 0 0 0], vehicle, [0; 0], 0.75, struct('grade',0), 'none')};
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
figNum = 20006;
titleString = sprintf('TEST case: tireForce output agrees with the accelerations');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Sliding sideways with no steering: each wheel's frame is the body's, so
% ay = (sum of the lateral tire forces)/m exactly (no bank, no grade); the
% rows are README C5's order, [FL; RL; RR; FR]
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
road = struct('grade', 0, 'bank_angle', 0);
states = [20; 0.8; 0.1; (20./vehicle.Re(:)).*ones(4,1); 0; 0; 0];
[~, acceleration, tireForce] = fcn_VD_dt7dofDerivatives(states, [0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'none');
assert(isequal(size(tireForce), [4 2]));
assert(abs(acceleration(2) - sum(tireForce(:,2))/vehicle.m) < 1E-9);
assert(all(tireForce(:,2) < 0));   % sliding left, the tires push right
% Braking only the front left wheel: its row, the first, pulls backward most
[~, ~, tireForce] = fcn_VD_dt7dofDerivatives([20; 0; 0; 0.9*(20./vehicle.Re(:)).*[1; 1.111; 1.111; 1.111]; 0; 0; 0], ...
	[0 -500 0 0 0], vehicle, [0; 0], 0.75, road, 'none');
[~, mostBackward] = min(tireForce(:,1));
assert(mostBackward == 1);

%% TEST case: a steering angle per wheel (8-value inputs)
figNum = 20007;
titleString = sprintf('TEST case: 8-value inputs, a steering angle for each wheel (W018, D220)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The front wheels at one angle, the rear at none, in 8 values, is the
% 5-value input bit for bit
states = [20; 0.3; 0.05; (20./vehicle.Re(:)).*ones(4,1); 0; 0; 0];
derivativeFive = fcn_VD_dt7dofDerivatives(states, [0.02 10 20 30 40], vehicle, [0; 0], 0.75, road, 'none');
derivativeEight = fcn_VD_dt7dofDerivatives(states, [0.02 0 0 0.02 10 20 30 40], vehicle, [0; 0], 0.75, road, 'none');   % front wheels FL, FR: slots 1 and 4
assert(isequal(derivativeFive, derivativeEight));
% Steering the rear wheels left turns the car right (negative yaw
% acceleration), as fcn_VD_dt7dofCheckWheelOrder uses
rolling = [20; 0; 0; (20./vehicle.Re(:)).*ones(4,1); 0; 0; 0];
[~, acceleration] = fcn_VD_dt7dofDerivatives(rolling, [0 0.01 0.01 0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'none');   % rear wheels RL, RR: slots 2 and 3
assert(acceleration(2) > 0 && acceleration(3) < 0);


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

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
road = struct('grade', 0, 'bank_angle', 0);
dStatesDt = fcn_VD_dt7dofDerivatives([20; 0; 0; 60; 60; 60; 60; 0; 0; 0], [0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'both', -1);
assert(isequal(size(dStatesDt), [10 1]));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof");
road = struct('grade', 0, 'bank_angle', 0);
states = [20; 0; 0; 60; 60; 60; 60; 0; 0; 0];
Niterations = 1000;
tic;
for ith_test = 1:Niterations
	dStatesDt = fcn_VD_dt7dofDerivatives(states, [0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'both');
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	dStatesDt = fcn_VD_dt7dofDerivatives(states, [0 0 0 0 0], vehicle, [0; 0], 0.75, road, 'both', -1);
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
	% A per-axle (st5dof) structure errors
	load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
	singleTrack = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof");
	fcn_VD_dt7dofDerivatives([20; 0; 0; 60; 60; 60; 60; 0; 0; 0], [0 0 0 0 0], singleTrack, [0; 0], 0.75, struct('grade',0,'bank_angle',0), 'none');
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
