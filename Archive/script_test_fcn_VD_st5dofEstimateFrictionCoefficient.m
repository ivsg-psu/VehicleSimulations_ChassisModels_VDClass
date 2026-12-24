% script_test_fcn_VD_st5dofEstimateFrictionCoefficient.m
% tests fcn_VD_st5dofEstimateFrictionCoefficient.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_stEstimateFrictionCoefficient
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stEstimateFrictionCoefficient
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_stEstimateFrictionCoefficient
%   % * Real cases (VDClass W001): round trip through the brush model's
%   %   aligning moment (fcn_VD_dtAligningMomentBrush), straight driving
%   %   gives NaN, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofEstimateFrictionCoefficient
%   % * Renamed from script_test_fcn_VD_stEstimateFrictionCoefficient (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofEstimateFrictionCoefficient
%   % * TEST case 20004: round trip with a vehicle made by
%   %   fcn_VD_brushModelParameters, one patch length per axle (B006)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_st5dofEstimateFrictionCoefficient
%   % * New case 20005: braking and driving slip (W142)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The function reads an OLD-style vehicle structure (fields Ca,
%   contact_patch_length, friction_ratio); the cases below build it by
%   hand (W006, W017).
% - No FigNum (old positional form): FAST cases wait for W007.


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

%% DEMO case: recover the friction coefficient from the aligning moment
figNum = 10001;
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
aligningMoment4 = fcn_VD_dt7dofAligningMomentsBrush(slipAngles([1 1 2 2]), normalForces([1 1 2 2]), trueFriction([1 1 2 2]), vehicle);
aligningMoment = aligningMoment4([1 3]);
frictionCoefficient = fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, vehicle);

% Check variable types and sizes
assert(isnumeric(frictionCoefficient));
assert(isequal(size(frictionCoefficient), [2 1]));

% Check variable values: the round trip gives back the friction
fprintf(1,'   estimated friction: %.6f, %.6f\n', frictionCoefficient);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: round trip over a range of surfaces, slip angles and both turn directions
figNum = 20001;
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
		aligningMoment4 = fcn_VD_dt7dofAligningMomentsBrush(slipAngles([1 1 2 2]), normalForces([1 1 2 2]), trueMu*ones(4,1), vehicle);
		frictionCoefficient = fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment4([1 3]), vehicle);
		worstMiss = max(worstMiss, max(abs(frictionCoefficient - trueMu)));
	end
end
fprintf(1,'   largest round-trip miss: %.2g\n', worstMiss);
assert(worstMiss < 1E-6);

%% TEST case: driving straight (no slip angle) gives NaN, as the header says
figNum = 20002;
titleString = sprintf('TEST case: straight driving');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
frictionCoefficient = fcn_VD_st5dofEstimateFrictionCoefficient([0; 0], [4500; 3500], [0; 0], vehicle);
assert(all(isnan(frictionCoefficient)));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	@() fcn_VD_st5dofEstimateFrictionCoefficient([0.01; 0.01; 0], [4500; 3500], [1; 1], vehicle); ...
	@() fcn_VD_st5dofEstimateFrictionCoefficient([0.01; 0.01], [4500; 3500; 1], [1; 1], vehicle); ...
	@() fcn_VD_st5dofEstimateFrictionCoefficient([0.01; 0.01], [4500; 3500], [1; 1; 1], vehicle); ...
	@() fcn_VD_st5dofEstimateFrictionCoefficient([0.01; 0.01], [4500; 3500], [1; 1])};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: a vehicle from the parameter file (one patch length per axle)
figNum = 20004;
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
aligningMoment = fcn_VD_st5dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, builtVehicle);
frictionCoefficient = fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle);
assert(isequal(size(frictionCoefficient), [2 1]));
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);


%% TEST case: with braking and driving slip, given to the estimator (W142)
figNum = 20005;
titleString = sprintf('TEST case: round trip with wheel slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="st5dof", FigNum=-1);
slipAngles = [2; -1.5]*pi/180;
normalForces = [8500; 6800];
trueFriction = [0.8; 0.6];
wheelSlips = [-0.02; 0.01];
aligningMoment = fcn_VD_st5dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, builtVehicle, wheelSlips);
frictionCoefficient = fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle, wheelSlips);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);
% Not told of the wheel slip, it reads wrong: why the input matters
unaware = fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle);
assert(max(abs(unaware - trueFriction)) > 0.05);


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

% (none: the function has no FigNum yet; see TO-DO)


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
	% Three slip angles for two wheels errors
	fcn_VD_st5dofEstimateFrictionCoefficient([0.01; 0.01; 0], [4500; 3500], [1; 1], ...
		struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1));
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
