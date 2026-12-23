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
aligningMoments = fcn_VD_st5dofAligningMomentsBrush(slipAngles, normalForces, trueFriction, vehicle, wheelSlips);

% Inputs: slip angles [rad], normal forces [N], aligning moments [N-m],
% wheel slips, the tires' parameters; the figure
frictionCoefficients = fcn_VD_tireBrushFrictionFromMoment(slipAngles, normalForces, aligningMoments, wheelSlips, vehicle, FigNum=figNum);

assert(isequal(size(frictionCoefficients), [2 1]));
assert(max(abs(frictionCoefficients - trueFriction)) < 1E-9);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));
close all


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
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
		moments(rows) = fcn_VD_st5dofAligningMomentsBrush(slipAngles(rows), normalForce*[1;1], trueFriction(rows), vehicle, wheelSlips(rows));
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
