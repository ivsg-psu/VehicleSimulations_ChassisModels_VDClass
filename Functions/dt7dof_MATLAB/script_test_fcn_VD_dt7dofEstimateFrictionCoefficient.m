% script_test_fcn_VD_dt7dofEstimateFrictionCoefficient.m
% tests fcn_VD_dt7dofEstimateFrictionCoefficient.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_estimateFrictionCoefficient
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_estimateFrictionCoefficient
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_estimateFrictionCoefficient
%   % * Real cases (VDClass W001): round trip through
%   %   fcn_VD_dtAligningMomentBrush, same answer as the single-track
%   %   fcn_VD_stEstimateFrictionCoefficient, straight driving gives NaN,
%   %   bad inputs.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_estimateFrictionCoefficient
%   % * TEST case 20004: round trip at negative slip angles (B001 fix, D055).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * Renamed from script_test_fcn_VD_estimateFrictionCoefficient (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * TEST case 20005: round trip with a vehicle made by
%   %   fcn_VD_brushModelParameters, one patch length per wheel (B006)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofEstimateFrictionCoefficient
%   % * New case 20006: braking and driving slip (W142)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The name has no "dt" although it is the 4-wheel version (its
%   single-track twin is fcn_VD_st5dofEstimateFrictionCoefficient): rename
%   with W017 (list callers first).
% - OLD-style vehicle structure, built by hand here (W006, W017). No
%   FigNum: FAST cases wait for W007.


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

%% DEMO case: recover four friction coefficients from the aligning moments
figNum = 10001;
titleString = sprintf('DEMO case: friction from aligning moment, four wheels');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [2; 1.8; 1.5; 1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];   % e.g. a split-friction road
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, vehicle);
frictionCoefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, vehicle);

% Check variable types and sizes
assert(isnumeric(frictionCoefficient));
assert(isequal(size(frictionCoefficient), [4 1]));

% Check variable values: the round trip gives back the friction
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

%% TEST case: same answer as the single-track version, two wheels at a time
figNum = 20001;
titleString = sprintf('TEST case: same as fcn_VD_st5dofEstimateFrictionCoefficient');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = [-2; 1.8; 1.5; -1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, 0.75*ones(4,1), vehicle);
frictionCoefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, vehicle);
singleTrack = [fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles([1 3]), normalForces([1 3]), aligningMoment([1 3]), vehicle); ...
	fcn_VD_st5dofEstimateFrictionCoefficient(slipAngles([2 4]), normalForces([2 4]), aligningMoment([2 4]), vehicle)];
assert(max(abs(frictionCoefficient([1 3 2 4]) - singleTrack)) < 1E-12);

%% TEST case: driving straight (no slip angle) gives NaN
figNum = 20002;
titleString = sprintf('TEST case: straight driving');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
assert(all(isnan(fcn_VD_dt7dofEstimateFrictionCoefficient(zeros(4,1), 4000*ones(4,1), zeros(4,1), vehicle))));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
badCalls = { ...
	@() fcn_VD_dt7dofEstimateFrictionCoefficient(zeros(2,1), ones(4,1), ones(4,1), vehicle); ...
	@() fcn_VD_dt7dofEstimateFrictionCoefficient(zeros(4,1), ones(4,1), ones(2,1), vehicle); ...
	@() fcn_VD_dt7dofEstimateFrictionCoefficient(zeros(4,1), ones(4,1), ones(4,1))};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
end

%% TEST case: negative slip angles give back the friction too (B001 fixed)
figNum = 20004;
titleString = sprintf('TEST case: round trip at negative slip (B001)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Turning the other way: same friction, and a moment of the opposite sign
vehicle = struct('Ca', 60000, 'contact_patch_length', 0.15, 'friction_ratio', 1);
slipAngles = -[2; 1.8; 1.5; 1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, vehicle);
assert(all(aligningMoment < 0));
assert(max(abs(aligningMoment + fcn_VD_dt7dofAligningMomentsBrush(-slipAngles, normalForces, trueFriction, vehicle))) < 1E-9);
frictionCoefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, vehicle);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);

%% TEST case: a vehicle from the parameter file (one patch length per wheel)
figNum = 20005;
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
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, builtVehicle);
frictionCoefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle);
assert(isequal(size(frictionCoefficient), [4 1]));
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);


%% TEST case: with braking and driving slip, given to the estimator (W142)
figNum = 20006;
titleString = sprintf('TEST case: round trip with wheel slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loadedVehicle = load(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
builtVehicle = fcn_VD_brushModelParameters(loadedVehicle.vehicleParameters, Model="dt7dof", FigNum=-1);
slipAngles = [2; -1.8; 1.5; -1.4]*pi/180;
normalForces = [4500; 4400; 3500; 3600];
trueFriction = [0.8; 0.7; 0.6; 0.9];
wheelSlips = [-0.02; -0.01; 0.015; -0.03];
aligningMoment = fcn_VD_dt7dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, builtVehicle, wheelSlips);
frictionCoefficient = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle, wheelSlips);
assert(max(abs(frictionCoefficient - trueFriction)) < 1E-6);
% Not told of the wheel slip, it reads wrong: why the input matters
unaware = fcn_VD_dt7dofEstimateFrictionCoefficient(slipAngles, normalForces, aligningMoment, builtVehicle);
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
	% Two slip angles for four wheels errors
	fcn_VD_dt7dofEstimateFrictionCoefficient(zeros(2,1), ones(4,1), ones(4,1), ...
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
