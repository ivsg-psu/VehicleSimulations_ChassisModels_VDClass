% script_test_fcn_VD_tireFromAnchors.m
% tests fcn_VD_tireFromAnchors.m
%
% Run from the repo root (the data is loaded as Data/...). Which anchors
% each model meets is tested in script_test_fcn_VD_tireMeasureAnchors;
% the cases here check the curves themselves.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireFromAnchors
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireFromAnchors
%   % * First write (card #2, D197, D198)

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

%% DEMO case: the Magic Formula with curvature, fitted to the front tire's anchors
figNum = 10001;
titleString = sprintf('DEMO case: Magic Formula stage 2 from the anchors, front tire, 4086 N');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
slipAngles = (-0.6:0.002:0.6)';
slipRatios = (-0.9:0.002:0.9)';
% Inputs: one tire's anchors; the model's name; the slip angles [rad];
% the slip ratios; the figure to draw in
[curves, parameters] = fcn_VD_tireFromAnchors(anchor, "mfSimple", slipAngles, slipRatios, FigNum=figNum);

% Check variable types and sizes
assert(isstruct(curves) && isstruct(parameters));
assert(isequal(size(curves.Fy), size(slipAngles)) && isequal(size(curves.Mz), size(slipAngles)));
assert(isequal(size(curves.Fx), size(slipRatios)));

% Check variable values: the peak is 1.15 x 0.75 x Fz, ISO signs
assert(abs(max(-curves.Fy) - anchor.PeakForce) < 1E-6*anchor.PeakForce);
[~, index005] = min(abs(slipAngles - 0.05));
assert(curves.Fy(index005) < 0 && curves.Mz(index005) > 0);
assert(parameters.Lateral.E < 1);

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: every model: sizes, zero at zero slip, ISO signs, the slope
figNum = 20001;
titleString = sprintf('TEST case: all models, the basics');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
modelNames = fcn_VD_tireFromAnchors([], "list");
assert(isstring(modelNames) && numel(modelNames) == 12);
slipAngles = [-0.1; -1E-6; 0; 1E-6; 0.1];
slipRatios = [-0.1; -1E-6; 0; 1E-6; 0.1];
for ith_model = 1:numel(modelNames)
	thisModel = modelNames(ith_model);
	curves = fcn_VD_tireFromAnchors(anchor, thisModel, slipAngles, slipRatios);
	assert(isequal(size(curves.Fy), [5 1]));
	assert(curves.Fy(3) == 0);
	assert(curves.Fy(5) < 0 && curves.Fy(1) > 0);                      % ISO: Fy = -C_alpha alpha
	assert(abs(curves.Fy(1) + curves.Fy(5)) < 1E-9*anchor.NormalForce);  % odd in the slip angle
	smallSlope = -curves.Fy(4)/1E-6;
	% mf1989Fitted holds ONE coefficient set for every load, so its slope
	% is a fit (within 10 percent here); the published sets keep their own
	% stiffness (not checked here); the others are given the slope exactly
	if thisModel == "mf1989Fitted"
		assert(abs(smallSlope/anchor.CorneringStiffness - 1) < 0.10);
	elseif ~endsWith(thisModel, "Published")
		assert(abs(smallSlope/anchor.CorneringStiffness - 1) < 1E-4);
	end
	if ~isempty(curves.Fx)
		% The published MF 5.2 set has a horizontal shift: not zero at zero
		if thisModel ~= "mf52Published"
			assert(curves.Fx(3) == 0);
		end
		assert(curves.Fx(5) > 0 && curves.Fx(1) < 0);   % traction positive
	end
	if ~isempty(curves.Mz)
		assert(curves.Mz(3) == 0 && curves.Mz(4) > 0);                       % ISO: Mz positive
	end
end

%% TEST case: the brush model here is the repo's brush tire
figNum = 20002;
titleString = sprintf('TEST case: brush against fcn_VD_st5dofTireForcesBrush called directly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curves = fcn_VD_tireFromAnchors(anchor, "brush", [0.03; 0.3], [-0.05; -0.5]);
vehicle = struct('Ca', anchor.CorneringStiffness*[1; 1], 'Cx', anchor.LongitudinalStiffness*[1; 1]);
directLateral = fcn_VD_st5dofTireForcesBrush([0.03; 0.3], [0; 0], anchor.NormalForce*[1; 1], 0.75*[1; 1], vehicle);
directLongitudinal = fcn_VD_st5dofTireForcesBrush([0; 0], [-0.05; -0.5], anchor.NormalForce*[1; 1], 0.75*[1; 1], vehicle);
assert(max(abs(curves.Fy - directLateral(:,2))) < 1E-9);
assert(max(abs(curves.Fx - directLongitudinal(:,1))) < 1E-9);
% Its trail at zero slip is a/3 = (6 t / 2)/3 = t
curves = fcn_VD_tireFromAnchors(anchor, "brush", [0; 1E-6], 0);
assert(abs(-curves.Mz(2)/curves.Fy(2) - anchor.PneumaticTrail) < 1E-6);

%% TEST case: stage 3 with zero shifts is stage 2; the stages share the slope and peak
figNum = 20003;
titleString = sprintf('TEST case: Magic Formula stages from the same anchors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = (0:0.001:0.6)';
slipRatios = (-0.9:0.001:0)';
curvesStage2 = fcn_VD_tireFromAnchors(anchor, "mfSimple", slipAngles, slipRatios);
curvesStage3 = fcn_VD_tireFromAnchors(anchor, "mfShifts", slipAngles, slipRatios);
assert(isequal(curvesStage2.Fy, curvesStage3.Fy) && isequal(curvesStage2.Fx, curvesStage3.Fx) && isequal(curvesStage2.Mz, curvesStage3.Mz));
for stageName = ["mfSine", "mfShape", "mfSimple"]
	curves = fcn_VD_tireFromAnchors(anchor, stageName, slipAngles, slipRatios);
	assert(abs(max(-curves.Fy) - anchor.PeakForce) < 1E-3*anchor.PeakForce);   % the same peak
end
% The aligning moment crosses zero at the anchor's angle (stages 1 to 3)
[~, crossingIndex] = min(abs(slipAngles - anchor.MomentZeroCrossing));
assert(abs(curvesStage2.Mz(crossingIndex)) < 1E-9*anchor.NormalForce);

%% TEST case: the 1989 load form follows the load sensitivity across loads
figNum = 20004;
titleString = sprintf('TEST case: mf1989, one coefficient set, three loads');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loads = [2043; 4086; 6033];
anchors = fcn_VD_tireAnchors(vehicleParameters, loads, "front");
for ith_load = 1:numel(loads)
	[curves, parameters] = fcn_VD_tireFromAnchors(anchors(ith_load), "mf1989Fitted", [0; 1E-6], 0);
	measuredCoefficient = -curves.Fy(2)/1E-6/loads(ith_load);
	fprintf(1,'   %.0f N: cornering coefficient %.2f (anchor %.2f)\n', loads(ith_load), measuredCoefficient, anchors(ith_load).CorneringCoefficient);
	assert(abs(measuredCoefficient/anchors(ith_load).CorneringCoefficient - 1) < 0.10);
	assert(numel(parameters.LoadCoefficients) == 9);
end

%% TEST case: the published Magic Formula sets: only the peak is moved (lambda_mu)
figNum = 20005;
titleString = sprintf('TEST case: mf52Published and mf1989Published keep their stiffness, take the anchor peak');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
slipAngles = (0:0.0005:0.6)';
slipRatios = (-0.6:0.0005:0)';
for modelName = ["mf52Published", "mf1989Published"]
	[curves, parameters] = fcn_VD_tireFromAnchors(anchor, modelName, slipAngles, slipRatios);
	assert(abs(max(-curves.Fy) - anchor.PeakForce) < 1E-3*anchor.PeakForce);
	assert(abs(max(-curves.Fx) - anchor.PeakForce) < 1E-3*anchor.PeakForce);
	% The slope at zero is the set's own B C D (per degree in the 1989
	% form), not the anchor's: lambda_mu does not change it
	setStiffness = abs(parameters.Lateral.B*parameters.Lateral.C*parameters.Lateral.D);
	if modelName == "mf1989Published"
		setStiffness = setStiffness*180/pi;
	end
	measuredStiffness = -(curves.Fy(2) - curves.Fy(1))/0.0005;
	assert(abs(measuredStiffness/setStiffness - 1) < 0.01);
	fprintf(1,'   %s: lambda_mu lateral %.3f, longitudinal %.3f; C_alpha/Fz %.2f\n', modelName, ...
		parameters.LambdaMuLateral, parameters.LambdaMuLongitudinal, -(curves.Fy(2) - curves.Fy(1))/0.0005/anchor.NormalForce);
end

%% TEST case: steady-state LuGre: the anchor slope; a Stribeck peak only at a finite speed
figNum = 20006;
titleString = sprintf('TEST case: lugreSteadyState against the brush tire');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [0; 1E-6; (0.001:0.001:1.2)'];
lugreNoStribeck = fcn_VD_tireFromAnchors(anchor, "lugreSteadyState", slipAngles, 0, Speed=Inf);
lugreStribeck = fcn_VD_tireFromAnchors(anchor, "lugreSteadyState", slipAngles, 0, Speed=20);
brush = fcn_VD_tireFromAnchors(anchor, "brush", slipAngles, 0);
% The same slope as the brush tire at zero
assert(abs(-lugreNoStribeck.Fy(2)/1E-6/anchor.CorneringStiffness - 1) < 1E-4);
% Without Stribeck: rising all the way, never above sliding
assert(all(diff(-lugreNoStribeck.Fy) >= 0) && max(-lugreNoStribeck.Fy) < anchor.SlidingForce);
% With Stribeck: never below the curve without it (g >= the sliding
% friction); whether it peaks above the sliding force depends on the
% speed (the Stribeck friction has decayed by the time the patch slides,
% at highway speed): printed, for the results file
assert(all(-lugreStribeck.Fy >= -lugreNoStribeck.Fy - 1E-9));
for speed = [1 5 20]
	lugreAtSpeed = fcn_VD_tireFromAnchors(anchor, "lugreSteadyState", slipAngles, 0, Speed=speed);
	[peakValue, peakIndex] = max(-lugreAtSpeed.Fy);
	fprintf(1,'   LuGre at %2.0f m/s: largest force %.3f of Fz at %.3f rad (sliding %.3f, peak anchor %.3f)\n', ...
		speed, peakValue/anchor.NormalForce, slipAngles(peakIndex), anchor.FrictionSliding, anchor.FrictionPeak);
end
% Not the same curve as the brush tire: where the brush tire has just
% fully slid (tan(alpha) = 3 mu Fz / C_alpha), LuGre without Stribeck is
% at about 0.83 of mu Fz
[~, fullSlideIndex] = min(abs(tan(slipAngles) - 3*anchor.SlidingForce/anchor.CorneringStiffness));
fractionLuGre = -lugreNoStribeck.Fy(fullSlideIndex)/anchor.SlidingForce;
fractionBrush = -brush.Fy(fullSlideIndex)/anchor.SlidingForce;
fprintf(1,'   at the brush tire''s full slide: brush %.3f, LuGre %.3f of mu Fz\n', fractionBrush, fractionLuGre);
assert(fractionBrush > 0.999 && abs(fractionLuGre - (1 - (1 - exp(-6))/6)) < 0.01);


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

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

curvesSlow = fcn_VD_tireFromAnchors(anchor, "dugoff", (0:0.01:0.3)', (-0.3:0.01:0)', FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

curvesFast = fcn_VD_tireFromAnchors(anchor, "dugoff", (0:0.01:0.3)', (-0.3:0.01:0)', FigNum=-1);
assert(isequal(curvesFast, curvesSlow));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireFromAnchors(anchor, "dugoff", (0:0.01:0.3)', (-0.3:0.01:0)', FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireFromAnchors(anchor, "dugoff", (0:0.01:0.3)', (-0.3:0.01:0)', FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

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

%% BUG

%% Fail conditions
if 1==0
	%% A model the function does not know
	fcn_VD_tireFromAnchors(anchor, "lugre", 0.1, 0);

	%% Two anchors at once
	fcn_VD_tireFromAnchors(fcn_VD_tireAnchors(vehicleParameters, [3000; 4000], "front"), "linear", 0.1, 0);

	%% A slip angle of 90 degrees
	fcn_VD_tireFromAnchors(anchor, "linear", pi/2, 0);

	%% A locked wheel's slip ratio of -1
	fcn_VD_tireFromAnchors(anchor, "linear", 0.1, -1);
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
