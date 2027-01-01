% script_test_fcn_VD_tireBrushFrictionFromMoment.m
% tests fcn_VD_tireBrushFrictionFromMoment.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireBrushFrictionFromMoment
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushFrictionFromMoment
%   % * First write (W142, Q325 A)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushFrictionFromMoment
%   % * Comment only: these odd tires are kept on purpose (W154)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushFrictionFromMoment
%   % * The cases of the tests of fcn_VD_st5dofEstimateFrictionCoefficient
%   %   and fcn_VD_dt7dofEstimateFrictionCoefficient added (W171); those
%   %   two are now in Archive
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrushFrictionFromMoment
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
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: read the friction under a braking, cornering tire
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: two tires, braking and cornering\n',figNum);

% These tires are odd on purpose, stiffer sideways than lengthwise (Cx/Ca
% = 0.68; normal ones are about 2): the closed formula goes wrong most on
% such tires. They are not the 2021 test car's (fcn_VD_fillTestCar2021)
% The moments two tires would show on roads of friction 0.9 and 0.5
vehicle = struct('Ca', 95000, 'Cx', 65000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles   = [0.035; -0.02];   % rad
wheelSlips   = [-0.02; -0.01];   % negative: braking
normalForces = [4000; 3500];     % N
trueFriction = [0.9; 0.5];
aligningMoments = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, vehicle, wheelSlips);

% Inputs: slip angles [rad], normal forces [N], aligning moments [N-m],
% wheel slips, the tires' parameters; the figure
frictionCoefficients = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoments, wheelSlips, vehicle, FigNum=figNum);

assert(isequal(size(frictionCoefficients), [2 1]));
assert(max(abs(frictionCoefficients - trueFriction)) < 1E-9);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));
close all


%% DEMO case: recover the friction coefficient from the aligning moment (two wheels)
figNum = 10051;
titleString = sprintf('DEMO case: friction coefficient from aligning moment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Brush tire: cornering stiffness N/rad, contact patch length m, and the
% ratio of sliding to static friction
vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [2; 1.5]*pi/180;       % front, rear
normalForces = [4500; 3500];        % N
trueFriction = [0.8; 0.8];

% The aligning moment the brush model gives (its 4-wheel version, with the
% front and rear values repeated), then the estimate from it
aligningMoment4 = fcn_VD_tireBrushAligningMoments(slipAngles([1 1 2 2]), normalForces([1 1 2 2]), trueFriction([1 1 2 2]), vehicle);
aligningMoment = aligningMoment4([1 3]);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], vehicle);

% Check variable types and sizes
assert(isnumeric(frictionCoefficient));
assert(isequal(size(frictionCoefficient), [2 1]));

% Check variable values: the round trip gives back the friction
fprintf(1,'   estimated friction: %.6f, %.6f\n', frictionCoefficient);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

%% DEMO case: recover four friction coefficients from the aligning moments (four wheels)
figNum = 10101;
titleString = sprintf('DEMO case: friction from aligning moment, four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [2; 1.8; 1.5; 1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];   % e.g. a split-friction road
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, vehicle);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], vehicle);

% Check variable types and sizes
assert(isnumeric(frictionCoefficient));
assert(isequal(size(frictionCoefficient), [4 1]));

% Check variable values: the round trip gives back the friction
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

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

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: gives back every friction, over many slips, for three tires
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: round trip over a grid\n',figNum);
% Every case still grips somewhere (psi < 1). Two answers may only happen
% with Cx < Ca, and only with a moment of the opposite sign to the usual
normalForce = 4000;
for stiffnessRatio = [0.68 1 2.25]   % Cx/Ca: the 2021 test car, equal, the Prius front
	vehicle = struct('Ca', 95000, 'Cx', 95000*stiffnessRatio, 'contact_patch_length', 0.15, 'friction_ratio', 1);
	[slipAngles, wheelSlips, trueFriction] = ndgrid([-0.1 -0.03 -0.01 0.005 0.02 0.05 0.12], [-0.2 -0.05 -0.02 -0.01 0 0.01 0.04 0.1], [0.2 0.5 0.9 1.1]);
	slipAngles = slipAngles(:); wheelSlips = wheelSlips(:); trueFriction = trueFriction(:);
	moments = zeros(size(slipAngles));
	for ith_pair = 1:2:numel(slipAngles)
		rows = ith_pair:ith_pair+1;
		moments(rows) = fcn_VD_tireBrushAligningMoments(slipAngles(rows), normalForce*[1;1], trueFriction(rows), vehicle, wheelSlips(rows));
	end
	[estimates, flagTwo] = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForce*ones(size(slipAngles)), moments, wheelSlips, vehicle);
	flagSlides = moments==0;
	flagOne = ~flagSlides & ~flagTwo;
	fprintf(1,'   Cx/Ca %.2f: %d gripping cases with one answer (worst error %.1e), %d with two, %d sliding\n', stiffnessRatio, ...
		sum(flagOne), max(abs(estimates(flagOne) - trueFriction(flagOne))), sum(flagTwo), sum(flagSlides));
	assert(sum(flagOne) > 20);
	assert(max(abs(estimates(flagOne) - trueFriction(flagOne))) < 1E-6);
	assert(~any(flagTwo & moments.*sign(slipAngles) > 0));
	assert(stiffnessRatio < 1 || ~any(flagTwo));
	% Two answers: the one given is the smaller, so never above the truth
	assert(all(estimates(flagTwo) <= trueFriction(flagTwo) + 1E-6));
	% Sliding everywhere: the answer is the largest friction that allows it
	assert(all(estimates(flagSlides) >= trueFriction(flagSlides) - 1E-9));
end

%% TEST case: nothing to read gives NaN
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: straight ahead, and an impossible moment\n',figNum);
vehicle = struct('Ca', 95000, 'Cx', 65000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
% Tire 1 brakes straight ahead; tire 2 shows 1000 N-m, more than any road could give it
estimates = fcn_VD_tireBrushFrictionFromMoment([0; 0.02], [4000; 4000], [0; 1000], [-0.02; -0.02], vehicle);
assert(all(isnan(estimates)));

%% TEST case: bad inputs stop with clear errors
figNum = 20003;
fprintf(1,'Figure %.0f: TEST case: error messages\n',figNum);
vehicle = struct('Ca', 95000, 'Cx', 65000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	'fcn_VD_tireBrushFrictionFromMoment:sizes', @() fcn_VD_tireBrushFrictionFromMoment([0;0], 1, 1, 0, vehicle); ...
	'fcn_VD_tireBrushFrictionFromMoment:vehicle', @() fcn_VD_tireBrushFrictionFromMoment(0, 1, 1, 0, rmfield(vehicle,'Cx'))};
for ith_call = 1:size(badCalls,1)
	errorID = '';
	try
		badCalls{ith_call,2}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, badCalls{ith_call,1}));
end


%% TEST case: round trip over a range of surfaces, slip angles and both turn directions (two wheels)
figNum = 20051;
titleString = sprintf('TEST case: round trip, many cases');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
normalForces = [4500; 3500];
worstMiss = 0;
for trueMu = [0.3 0.5 0.8 1.0]
	for slipDegrees = [-3 -1 0.5 1 2 3]
		slipAngles = slipDegrees*[1; 0.8]*pi/180;
		% Only cases below saturation (where the brush model's moment is not zero)
		if any(3*trueMu*normalForces/vehicle.Ca <= abs(tan(slipAngles)))
			continue;
		end
		aligningMoment4 = fcn_VD_tireBrushAligningMoments(slipAngles([1 1 2 2]), normalForces([1 1 2 2]), trueMu*ones(4,1), vehicle);
		frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment4([1 3]), [], vehicle);
		worstMiss = max(worstMiss, max(abs(frictionCoefficient - trueMu)));
	end
end
fprintf(1,'   largest round-trip miss: %.2g\n', worstMiss);
assert(worstMiss < 1E-6);

%% TEST case: driving straight (no slip angle) gives NaN, as the header says (two wheels)
figNum = 20052;
titleString = sprintf('TEST case: straight driving');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment([0; 0], [4500; 3500], [0; 0], [], vehicle);
assert(all(isnan(frictionCoefficient)));

%% TEST case: bad inputs stop with an error (two wheels)
figNum = 20053;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	@() fcn_VD_tireBrushFrictionFromMoment([0.01; 0.01; 0], [4500; 3500], [1; 1], [], vehicle); ...
	@() fcn_VD_tireBrushFrictionFromMoment([0.01; 0.01], [4500; 3500; 1], [1; 1], [], vehicle); ...
	@() fcn_VD_tireBrushFrictionFromMoment([0.01; 0.01], [4500; 3500], [1; 1; 1], [], vehicle); ...
	@() fcn_VD_tireBrushFrictionFromMoment([0.01; 0.01], [4500; 3500], [1; 1])};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: a vehicle from the parameter file (one patch length per axle) (two wheels)
figNum = 20054;
titleString = sprintf('TEST case: round trip with a vehicle from fcn_VD_brushModelParameters (B006)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The builder gives one contact-patch length and stiffness per axle (B006:
% the formula used to multiply as if the patch length were one number)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="st5dof", FigNum=-1);
assert(numel(builtVehicle.contact_patch_length) == 2);
slipAngles = [2; -1.5]*pi/180;
normalForces = [8500; 6800];
trueFriction = [0.8; 0.6];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, builtVehicle);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], builtVehicle);
assert(isequal(size(frictionCoefficient), [2 1]));
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

%% TEST case: with braking and driving slip, given to the estimator (W142) (two wheels)
figNum = 20055;
titleString = sprintf('TEST case: round trip with wheel slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="st5dof", FigNum=-1);
slipAngles = [2; -1.5]*pi/180;
normalForces = [8500; 6800];
trueFriction = [0.8; 0.6];
wheelSlips = [-0.02; 0.01];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, builtVehicle, wheelSlips);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, wheelSlips, builtVehicle);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);
% Not told of the wheel slip, it reads wrong: why the input matters
unaware = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], builtVehicle);
assert(max(abs(unaware - trueFriction)) > 0.05);

%% TEST case: same answer as the single-track version, two wheels at a time (four wheels)
figNum = 20101;
titleString = sprintf('TEST case: same as fcn_VD_tireBrushFrictionFromMoment');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [-2; 1.8; 1.5; -1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, 0.75*ones(4,1), vehicle);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], vehicle);
singleTrack = [fcn_VD_tireBrushFrictionFromMoment(slipAngles([1 3]), normalForces([1 3]), aligningMoment([1 3]), [], vehicle); ...
	fcn_VD_tireBrushFrictionFromMoment(slipAngles([2 4]), normalForces([2 4]), aligningMoment([2 4]), [], vehicle)];
assert(max(abs(frictionCoefficient([1 3 2 4]) - singleTrack)) < 1E-12);

%% TEST case: driving straight (no slip angle) gives NaN (four wheels)
figNum = 20102;
titleString = sprintf('TEST case: straight driving');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
assert(all(isnan(fcn_VD_tireBrushFrictionFromMoment(zeros(4,1), 4000*ones(4,1), zeros(4,1), [], vehicle))));

%% TEST case: bad inputs stop with an error (four wheels)
figNum = 20103;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	@() fcn_VD_tireBrushFrictionFromMoment(zeros(2,1), ones(4,1), ones(4,1), [], vehicle); ...
	@() fcn_VD_tireBrushFrictionFromMoment(zeros(4,1), ones(4,1), ones(2,1), [], vehicle); ...
	@() fcn_VD_tireBrushFrictionFromMoment(zeros(4,1), ones(4,1), ones(4,1))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: negative slip angles give back the friction too (B001 fixed) (four wheels)
figNum = 20104;
titleString = sprintf('TEST case: round trip at negative slip (B001)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Turning the other way: same friction, and a moment of the opposite sign
vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = -[2; 1.8; 1.5; 1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, vehicle);
assert(all(aligningMoment < 0));
assert(max(abs(aligningMoment + fcn_VD_tireBrushAligningMoments(-slipAngles, normalForces, trueFriction, vehicle))) < 1E-9);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], vehicle);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

%% TEST case: a vehicle from the parameter file (one patch length per wheel) (four wheels)
figNum = 20105;
titleString = sprintf('TEST case: round trip with a vehicle from fcn_VD_brushModelParameters (B006)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The builder gives one contact-patch length and stiffness per wheel
% (B006: the formula used to multiply as if the patch length were one number)
loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="dt7dof", FigNum=-1);
assert(numel(builtVehicle.contact_patch_length) == 4);
slipAngles = [2; -1.8; 1.5; -1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, builtVehicle);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], builtVehicle);
assert(isequal(size(frictionCoefficient), [4 1]));
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

%% TEST case: with braking and driving slip, given to the estimator (W142) (four wheels)
figNum = 20106;
titleString = sprintf('TEST case: round trip with wheel slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="dt7dof", FigNum=-1);
slipAngles = [2; -1.8; 1.5; -1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];
wheelSlips = [-0.02; -0.01; 0.015; -0.03];
aligningMoment = fcn_VD_tireBrushAligningMoments(slipAngles, normalForces, trueFriction, builtVehicle, wheelSlips);
frictionCoefficient = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, wheelSlips, builtVehicle);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);
% Not told of the wheel slip, it reads wrong: why the input matters
unaware = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoment, [], builtVehicle);
assert(max(abs(unaware - trueFriction)) > 0.05);

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8
% Figures start with 8 (8XXXXXX: FAST cases)

%% Basic fast mode: the same answer, no plot
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
vehicle = struct('Ca', 95000, 'Cx', 65000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
assert(isequal(fcn_VD_tireBrushFrictionFromMoment(0.02, 4000, 15, -0.01, vehicle, FigNum=-1), ...
	fcn_VD_tireBrushFrictionFromMoment(0.02, 4000, 15, -0.01, vehicle)));
assert(isempty(findall(groot,'Type','figure','Number',figNum)));

%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

%% BUG

%% Fail conditions
if 1==0
	% No Cx: the wheel slip's effect cannot be computed
	fcn_VD_tireBrushFrictionFromMoment(0.02, 4000, 15, -0.01, struct('Ca', 95000));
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

% (none)
