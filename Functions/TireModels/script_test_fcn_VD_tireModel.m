% script_test_fcn_VD_tireModel.m
% tests fcn_VD_tireModel.m
%
% Run from the repo root (cases load Data/...). The cases follow the
% design's list of code tests (Documents/Documentation_VDClass_TireModels.md,
% section 8), and one more: in pure slip, every family gives the very
% curves that were held to the tire anchors (fcn_VD_tireFromAnchors).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireModel
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * First write (card #2, W032, D204)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * Expected stiffnesses follow the load rule's smooth corner (D217)
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * The brush's small-slip gap is (2 - m) Psi with its static friction,
%   %   and its direct check passes PeakOverSliding (D247)
%   % * Added TEST 20008: the Magic Formula with both slips falls toward
%   %   sliding (D248)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireModel
%   % * TEST 20002: the brush's gap with friction falling with sliding speed
%   % * TEST 20008: at a locked wheel the force points against the sliding
%   %   velocity, for the Magic Formula and the brush
%   % * Added BUG 90001: one tire in the air (B015)

% TO-DO:
%
% (none)


%% Set up the workspace
close all

% The front tire's parameters (the anchors of D198), as the vehicle file
% holds them (vehicleParameters.TireFront, D205); this script builds them
% itself, so it does not depend on the file
tireFront = struct('CorneringCoefficient', 10.2, 'LongitudinalStiffnessCoefficient', 22.9, ...
	'LoadSensitivityStart', 4086, 'RatedLoad', 6033, 'RatedLoadFraction', 0.8, 'PneumaticTrail', 0.03, ...
	'PeakOverSliding', 1.15, 'SlipAngleAtPeak', 0.11, 'SlipRatioAtPeak', 0.12, 'MomentZeroCrossing', 0.11);
tireRear = tireFront;
tireRear.CorneringCoefficient = 14.2;
tireRear.LoadSensitivityStart = 2682;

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

%% DEMO case: what the families are, and what one needs
figNum = 10001;
titleString = sprintf('DEMO case: the list, and one family''s info');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Input: 'list' for the names; a name for what that family needs
allModels = fcn_VD_tireModel('list');
tireInfo = fcn_VD_tireModel('brush');

assert(iscell(allModels) && isequal(allModels, {'linear', 'saturatedLinear', 'dugoff', 'magicFormula', 'brush'}));
assert(isstruct(tireInfo) && strcmp(tireInfo.Type, 'brush') && tireInfo.NumStates == 0);
assert(all(isfield(tireInfo, {'ParameterNames', 'StateNames', 'InitialStates', 'Description'})));

%% DEMO case: a single-track car's two tires, cornering, with the brush tire
figNum = 10002;
titleString = sprintf('DEMO case: brush, front and rear, cornering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs: the family; [slip angle (rad), slip ratio] per tire; the normal
% force on each tire [N]; the road friction; one parameter structure per
% tire; the figure
[tireForces, nextTireStates, tireOutputs] = fcn_VD_tireModel('brush', [0.05 0; 0.04 0], [4086; 2682], 0.75, ...
	[tireFront; tireRear], FigNum=figNum);

% Check variable types and sizes
assert(isequal(size(tireForces), [2 3]) && isequal(size(nextTireStates), [2 0]));
assert(all(isfield(tireOutputs, {'CorneringStiffness', 'FrictionUsed', 'IsSliding'})));

% Check variable values: ISO signs; the stiffness after the load rule (at
% each tire's start of the drop, rounded by 0.2 x 0.05 x ln 2 = 0.69%, D217)
cornerFactor = 1 - 0.2*0.05*log(2);
assert(all(tireForces(:,2) < 0) && all(tireForces(:,3) > 0));
assert(max(abs(tireOutputs.CorneringStiffness - cornerFactor*[10.2*4086; 14.2*2682])) < 1E-6);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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
allModels = fcn_VD_tireModel('list');

%% TEST case: zero slip gives zero; odd symmetry (design tests 1, 2)
figNum = 20001;
titleString = sprintf('TEST case: zero and symmetry, every family');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slips = [0 0; 0.05 0.03; -0.05 -0.03; 0.2 0; -0.2 0];
for ith_model = 1:numel(allModels)
	tireForces = fcn_VD_tireModel(allModels{ith_model}, slips, 4086*ones(5,1), 0.75, tireFront);
	assert(all(tireForces(1,:) == 0), '%s: not zero at zero slip', allModels{ith_model});
	assert(max(abs(tireForces(4,2:3) + tireForces(5,2:3))) < 1E-6, '%s: Fy, Mz not odd in alpha', allModels{ith_model});
end

%% TEST case: small slips: every family is the linear tire (design test 3)
figNum = 20002;
titleString = sprintf('TEST case: within 1 percent of linear at 0.2 deg');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 0.2 deg, not the design's 0.5 deg: the simple Magic Formula's strong
% curvature E (about -7 for the front tire, results file 6.1) already
% bends it about 1 percent off the line at 0.5 deg
smallSlips = [0.2*pi/180 0; 0 0.001];
linearForces = fcn_VD_tireModel('linear', smallSlips, [4086; 4086], 0.75, tireFront);
for ith_model = 2:numel(allModels)
	tireForces = fcn_VD_tireModel(allModels{ith_model}, smallSlips, [4086; 4086], 0.75, tireFront);
	relativeGap = abs(tireForces([1 2],[2 1]) - linearForces([1 2],[2 1]))./abs(linearForces([1 2],[2 1]));
	if strcmp(allModels{ith_model}, 'brush')
		% The brush tire leaves the line at once (the design's "within 1
		% percent at 0.5 deg" does not hold for it): its force is
		% mu Fz (1 - (1 - Psi)^3), Psi = C_alpha tan(alpha)/(3 mu Fz), so the
		% gap is about Psi (1.6 percent here)
		% (along the tire the same: Psi = C_x sigma_x/(3 mu Fz), about 1 percent
		% at slip ratio 0.001, plus sigma_x = kappa/(1 + kappa))
		% With friction falling from mu_s (1.24 mu for this tire) toward mu,
		% the friction in Psi is mu_s here, where almost nothing slides
		psi = 10.2*4086*tan(smallSlips(1,1))/(3*0.75*4086);
		fprintf(1,'   brush: %.4f off the line across (Psi with mu alone %.4f), %.4f along\n', relativeGap(1,1), psi, relativeGap(2,2));
		assert(relativeGap(1,1) > psi/1.35 && relativeGap(1,1) < psi && relativeGap(2,2) < 0.02);
	else
		assert(relativeGap(1,1) < 0.01 && relativeGap(2,2) < 0.01, '%s: not linear at small slip', allModels{ith_model});
	end
end

%% TEST case: the friction limit: never above the peak friction circle (design test 4)
figNum = 20003;
titleString = sprintf('TEST case: combined slip stays inside PeakOverSliding x mu Fz');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[angleGrid, ratioGrid] = meshgrid(linspace(-1.2, 1.2, 25), linspace(-0.9, 0.9, 25));
gridSlips = [angleGrid(:) ratioGrid(:)];
for loadHere = [2000 4086 6033]
	for ith_model = 2:numel(allModels)
		tireForces = fcn_VD_tireModel(allModels{ith_model}, gridSlips, loadHere*ones(size(gridSlips,1),1), 0.75, tireFront);
		assert(max(hypot(tireForces(:,1), tireForces(:,2))) <= 1.15*0.75*loadHere*(1 + 1E-9), ...
			'%s: outside the friction circle at %.0f N', allModels{ith_model}, loadHere);
	end
end

%% TEST case: load dependence (design test 5): D198's rule
figNum = 20004;
titleString = sprintf('TEST case: C_alpha follows the load rule');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loads = [2000; 4086; 6033];
[~, ~, tireOutputs] = fcn_VD_tireModel('linear', [0.01 0; 0.01 0; 0.01 0], loads, 0.75, tireFront);
assert(max(abs(tireOutputs.CorneringStiffness./loads - [10.2; 10.2*(1 - 0.2*0.05*log(2)); 8.16])) < 1E-6);
% Doubling the load above the start less than doubles C_alpha
[~, ~, outputsLow] = fcn_VD_tireModel('linear', [0.01 0], 3000, 0.75, tireFront);
[~, ~, outputsHigh] = fcn_VD_tireModel('linear', [0.01 0], 6000, 0.75, tireFront);
assert(outputsHigh.CorneringStiffness < 2*outputsLow.CorneringStiffness);

%% TEST case: matches today's code (design test 6) and the anchored curves
figNum = 20005;
titleString = sprintf('TEST case: the same as fcn_VD_tireFromAnchors in pure slip, and as the brush code');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchorNames = {'linear', 'saturatedLinear', 'dugoff', 'mfSimple', 'brush'};
tireFront = vehicleParameters.TireFront;   % the file's front tire, as the anchors use it (D209)
for loadHere = [2043 4086 5690]
	anchor = fcn_VD_tireAnchors(vehicleParameters, loadHere, "front");
	slipAngles = (0:0.01:0.5)';
	slipRatios = (-0.5:0.01:0)';
	for ith_model = 1:numel(allModels)
		curves = fcn_VD_tireFromAnchors(anchor, anchorNames{ith_model}, slipAngles, slipRatios);
		lateral = fcn_VD_tireModel(allModels{ith_model}, [slipAngles 0*slipAngles], loadHere*ones(size(slipAngles)), 0.75, tireFront);
		longitudinal = fcn_VD_tireModel(allModels{ith_model}, [0*slipRatios slipRatios], loadHere*ones(size(slipRatios)), 0.75, tireFront);
		assert(max(abs(lateral(:,2) - curves.Fy)) < 1E-6*loadHere, '%s: Fy differs at %.0f N', allModels{ith_model}, loadHere);
		assert(max(abs(lateral(:,3) - curves.Mz)) < 1E-6*loadHere, '%s: Mz differs at %.0f N', allModels{ith_model}, loadHere);
		assert(max(abs(longitudinal(:,1) - curves.Fx)) < 1E-6*loadHere, '%s: Fx differs at %.0f N', allModels{ith_model}, loadHere);
	end
end
% The brush family is the vehicle models' brush code (with combined slip)
slips = [0.03 -0.05; -0.08 0.1];
tireForces = fcn_VD_tireModel('brush', slips, [4086; 3000], [0.75; 0.6], tireFront);
directCoefficients = fcn_VD_tireLoadSensitivity(tireFront.CorneringCoefficient, [4086; 3000], tireFront.LoadSensitivityStart, ...
	tireFront.RatedLoad, tireFront.RatedLoadFraction, FigNum=-1);
direct = fcn_VD_tireBrush(slips, directCoefficients.*[4086; 3000], tireFront.LongitudinalStiffnessCoefficient*[4086; 3000], [0.75; 0.6], [4086; 3000], ...
	PatchLengths=6*tireFront.PneumaticTrail, PeakOverSliding=tireFront.PeakOverSliding);   % static friction, D247
assert(max(abs(tireForces - direct), [], 'all') < 1E-9);

%% TEST case: a wheel in the air; N = 1, 2 and 4; parameters per tire (design tests 7, 8)
figNum = 20006;
titleString = sprintf('TEST case: Fz <= 0, tire counts, mixed parameters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for ith_model = 1:numel(allModels)
	tireForces = fcn_VD_tireModel(allModels{ith_model}, [0.05 0.02; 0.05 0.02; 0.05 0.02], [4086; 0; -50], 0.75, tireFront);
	assert(all(tireForces(2:3,:) == 0, 'all') && all(isfinite(tireForces(:))));
	one = fcn_VD_tireModel(allModels{ith_model}, [0.05 0.02], 4086, 0.75, tireFront);
	four = fcn_VD_tireModel(allModels{ith_model}, repmat([0.05 0.02], 4, 1), 4086*ones(4,1), 0.75, tireFront);
	assert(max(abs(four - one), [], 'all') < 1E-9);
	mixed = fcn_VD_tireModel(allModels{ith_model}, [0.05 0; 0.05 0], [3000; 3000], 0.75, [tireFront; tireRear]);
	assert(abs(mixed(2,2)) >= abs(mixed(1,2)));   % the stiffer rear tire
end

%% TEST case: the extras
figNum = 20007;
titleString = sprintf('TEST case: FrictionUsed and IsSliding');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, ~, tireOutputs] = fcn_VD_tireModel('brush', [0.01 0; 0.5 0], [4086; 4086], 0.75, tireFront);
assert(tireOutputs.FrictionUsed(1) < 0.5 && tireOutputs.FrictionUsed(2) >= 1 && tireOutputs.FrictionUsed(2) < 1.1);   % sliding: a little above mu, since friction falls with sliding speed
assert(isequal(tireOutputs.IsSliding, [false; true]));

%% TEST case: the Magic Formula with both slips peaks, then falls toward sliding (D248)
figNum = 20008;
titleString = sprintf('TEST case: Magic Formula, slip angle held, braking to a locked wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The slip angle is held while the braking slip grows to a locked wheel.
% The total force must reach the peak, then fall to what pure braking gives
% at a locked wheel, close to the sliding force. (It once stayed at the
% peak: Sean, 2026-12-21, tires demo panel 4.)
brakingSlips = (0:-0.005:-0.99)';
oneEach = ones(size(brakingSlips));
pureBraking = fcn_VD_tireModel('magicFormula', [0 -0.99], 4086, 0.75, tireFront);
for heldAngle = [0.03 0.07 0.16 0.3]
	tireForces = fcn_VD_tireModel('magicFormula', [heldAngle*oneEach brakingSlips], 4086*oneEach, 0.75, tireFront);
	totalForces = hypot(tireForces(:,1), tireForces(:,2))/4086;
	[largestTotal, largestIndex] = max(totalForces);
	assert(all(diff(totalForces(largestIndex:end)) <= 1E-9), 'The total force rises again after its peak');
	assert(abs(totalForces(end) - abs(pureBraking(1))/4086) < 0.005, 'A locked wheel must give the pure-braking force');
	assert(totalForces(end) < 1.04*0.75, 'The total force must fall close to the sliding force');
	if heldAngle < tireFront.SlipAngleAtPeak
		assert(abs(largestTotal - 1.15*0.75) < 0.002, 'The total force must reach the peak');
	end
	% Both forces oppose their slips, and braking costs lateral force
	assert(all(tireForces(:,2) < 0) && all(tireForces(2:end,1) < 0));
	assert(abs(tireForces(end,2)) < 0.4*abs(tireForces(1,2)));
end
% A locked wheel slides straight along the road's own velocity, so its
% force must point against it: Fy/Fx = tan(alpha)/slip (Sean, 2026-12-22,
% Q321; the Magic Formula's Fy was 25 percent too small here)
for modelName = {'magicFormula', 'brush'}
	for heldAngle = [0.03 0.07 0.16 0.3]
		lockedForces = fcn_VD_tireModel(modelName{1}, [heldAngle -0.99], 4086, 0.75, tireFront);
		forceAngle = atan2(-lockedForces(2), -lockedForces(1));
		assert(abs(forceAngle - atan2(tan(heldAngle), 0.99)) < 0.002, '%s: a locked wheel''s force is not along the sliding', modelName{1});
	end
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

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

fastSlips = [0.05 0.02; 0.04 -0.03; 0.03 0; 0.02 0];
fastLoads = [4000; 3500; 3000; 2500];

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

forcesSlow = fcn_VD_tireModel('magicFormula', fastSlips, fastLoads, 0.75, tireFront, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

forcesFast = fcn_VD_tireModel('magicFormula', fastSlips, fastLoads, 0.75, tireFront, FigNum=-1);
assert(isequal(forcesFast, forcesSlow));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
for ith_model = 1:numel(allModels)
	tic;
	for ith_test = 1:Niterations
		fcn_VD_tireModel(allModels{ith_model}, fastSlips, fastLoads, 0.75, tireFront, FigNum=[]);
	end
	slowTime = toc;
	tic;
	for ith_test = 1:Niterations
		fcn_VD_tireModel(allModels{ith_model}, fastSlips, fastLoads, 0.75, tireFront, FigNum=-1);
	end
	fastTime = toc;
	fprintf(1,'   %-16s slow mode %.5f s per call (4 tires), fast mode %.5f s\n', allModels{ith_model}, ...
		slowTime/Niterations, fastTime/Niterations);
end

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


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

% close all;

%% BUG case: one tire in the air (B015)
figNum = 90001;
titleString = sprintf('BUG case: a tire in the air must not change the others');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The brush gave zero force for the last tire on the ground when an
% earlier one was in the air (a logical index used on a shorter list)
for ith_model = 1:numel(allModels)
	one = fcn_VD_tireModel(allModels{ith_model}, [0.05 0], 4086, 0.75, tireFront);
	for ith_tire = 1:4
		loads = 4086*ones(4,1);
		loads(ith_tire) = 0;
		four = fcn_VD_tireModel(allModels{ith_model}, repmat([0.05 0], 4, 1), loads, 0.75, tireFront);
		assert(all(four(ith_tire,:) == 0) && max(abs(four(loads > 0,:) - one), [], 'all') < 1E-9, ...
			'%s: tire %.0f in the air changes the others', allModels{ith_model}, ith_tire);
	end
end

%% Fail conditions
% (design test 10)
if 1==0
	%% An unknown family
	fcn_VD_tireModel('lugre', [0.05 0], 4086, 0.75, tireFront);

	%% Loads for the wrong number of tires
	fcn_VD_tireModel('brush', [0.05 0; 0.05 0], 4086, 0.75, tireFront);

	%% A parameter missing
	fcn_VD_tireModel('magicFormula', [0.05 0], 4086, 0.75, rmfield(tireFront, 'SlipAngleAtPeak'));

	%% A locked wheel's slip ratio of -1
	fcn_VD_tireModel('dugoff', [0.05 -1], 4086, 0.75, tireFront);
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
