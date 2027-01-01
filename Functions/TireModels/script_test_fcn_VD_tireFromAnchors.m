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
%   % * Sean's final scope (D203): the five models only; fixed trails
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireFromAnchors
%   % * The brush check calls the vehicle code with the static friction
%   %   of D247 (Svendenius 2007, eq. 4.11)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireFromAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireFromAnchors
%   % * TEST 20002: the brush against fcn_VD_tireBrush, whose friction now
%   %   falls with sliding speed (Svendenius 2003, eq. 4.14)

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

%% TEST case: every model: sizes, zero at zero slip, ISO signs, the slope
figNum = 20001;
titleString = sprintf('TEST case: all models, the basics');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
modelNames = fcn_VD_tireFromAnchors([], "list");
assert(isequal(modelNames, ["linear", "saturatedLinear", "dugoff", "mfSimple", "brush"]));   % D203
slipAngles = [-0.1; -1E-6; 0; 1E-6; 0.1];
slipRatios = [-0.1; -1E-6; 0; 1E-6; 0.1];
for ith_model = 1:numel(modelNames)
	thisModel = modelNames(ith_model);
	curves = fcn_VD_tireFromAnchors(anchor, thisModel, slipAngles, slipRatios);
	assert(isequal(size(curves.Fy), [5 1]) && isequal(size(curves.Mz), [5 1]) && isequal(size(curves.Fx), [5 1]));
	assert(curves.Fy(3) == 0);
	assert(curves.Fy(5) < 0 && curves.Fy(1) > 0);                      % ISO: Fy = -C_alpha alpha
	assert(abs(curves.Fy(1) + curves.Fy(5)) < 1E-9*anchor.NormalForce);  % odd in the slip angle
	smallSlope = -curves.Fy(4)/1E-6;
	assert(abs(smallSlope/anchor.CorneringStiffness - 1) < 1E-4);      % every model gets the slope
	assert(curves.Fx(3) == 0 && curves.Fx(5) > 0 && curves.Fx(1) < 0);   % traction positive
	assert(curves.Mz(3) == 0 && curves.Mz(4) > 0);                       % ISO: Mz positive
end

%% TEST case: the brush model here is the repo's brush tire
figNum = 20002;
titleString = sprintf('TEST case: brush against fcn_VD_tireBrush called directly');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curves = fcn_VD_tireFromAnchors(anchor, "brush", [0.03; 0.3], [-0.05; -0.5]);
direct = fcn_VD_tireBrush([0.03 0; 0.3 0; 0 -0.05; 0 -0.5], anchor.CorneringStiffness, anchor.LongitudinalStiffness, ...
	anchor.FrictionSliding, anchor.NormalForce*ones(4,1), PeakOverSliding=anchor.FrictionPeak/anchor.FrictionSliding);
assert(max(abs(curves.Fy - direct(1:2,2))) < 1E-9);
assert(max(abs(curves.Fx - direct(3:4,1))) < 1E-9);
% Its trail at zero slip is a/3 = (6 t / 2)/3 = t
curves = fcn_VD_tireFromAnchors(anchor, "brush", [0; 1E-6], 0);
assert(abs(-curves.Mz(2)/curves.Fy(2) - anchor.PneumaticTrail) < 1E-6);

%% TEST case: the simple Magic Formula: the anchor peak, and the moment crosses zero at the anchor
figNum = 20003;
titleString = sprintf('TEST case: mfSimple peak, peak slip and moment zero crossing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = (0:0.001:0.6)';
slipRatios = (-0.9:0.001:0)';
[curves, parameters] = fcn_VD_tireFromAnchors(anchor, "mfSimple", slipAngles, slipRatios);
[peakValue, peakIndex] = max(-curves.Fy);
assert(abs(peakValue - anchor.PeakForce) < 1E-3*anchor.PeakForce);
assert(abs(slipAngles(peakIndex) - anchor.SlipAngleAtPeak) <= 0.001);
assert(parameters.Lateral.E < 1 && parameters.Longitudinal.E < 1);
[~, crossingIndex] = min(abs(slipAngles - anchor.MomentZeroCrossing));
assert(abs(curves.Mz(crossingIndex)) < 1E-9*anchor.NormalForce);
fprintf(1,'   E lateral %.2f, longitudinal %.2f\n', parameters.Lateral.E, parameters.Longitudinal.E);

%% TEST case: saturated linear and Dugoff: a fixed trail, so the moment never crosses zero (D203)
figNum = 20004;
titleString = sprintf('TEST case: fixed trails');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for modelName = ["saturatedLinear", "dugoff"]
	curves = fcn_VD_tireFromAnchors(anchor, modelName, slipAngles(2:end), slipRatios);
	assert(max(abs(curves.Mz + anchor.PneumaticTrail*curves.Fy)) < 1E-9*anchor.NormalForce);
	assert(all(curves.Mz > 0));
end
% Saturated linear clips at the PEAK force (D201 (a))
curves = fcn_VD_tireFromAnchors(anchor, "saturatedLinear", slipAngles, slipRatios);
assert(abs(max(-curves.Fy) - anchor.PeakForce) < 1E-9*anchor.PeakForce);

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
