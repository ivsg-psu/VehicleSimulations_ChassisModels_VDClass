% script_test_fcn_VD_tireMagicFormula.m
% tests fcn_VD_tireMagicFormula.m
%
% Its DEMO case is also a figure of the tire-model comparison
% (Documents/Documentation_VDClass_TireCurves.md): the Magic Formula's
% stages, matched to the brush tire's slope and peak, for the Prius's
% front axle.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireMagicFormula
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormula
%   % * First write (W077)
%   % * The brush moment's trail is a/3 with a half the patch length
%   %   (B008 fix, D119)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormula
%   % * TO-DO on the load stages closed: their functions are retired to
%   %   Archive (W086)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormula
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireMagicFormula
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

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: the stages, matched to the brush tire, Prius front axle
figNum = 10001;
titleString = sprintf('DEMO case: Magic Formula stages 0 to 3, matched to the brush tire (Prius front axle, friction 1.0)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

frictionCoefficient = 1.0;
[tireCurves, matchInfo] = fcn_INTERNAL_stageCurvesAndBrush(frictionCoefficient);
plotHandles = fcn_VD_plotTireCurves(tireCurves, FrictionPeak=frictionCoefficient, ...
	FrictionSliding=matchInfo.SlidingLateral, Title=titleString, FigNum=figNum);

% Make sure the plot opened up, with every curve on it
assert(isequal(get(gcf,'Number'),figNum));
assert(numel(plotHandles.Lines) == numel(tireCurves));

% The matching (D = friction x load, B*C*D = stiffness) holds: near zero
% slip every stage from 1 on has the brush tire's slope, and the peak of
% Fy/Fz is the friction coefficient
brushCurve = tireCurves(end);
smallSlip = abs(brushCurve.SlipAngle) > 0 & abs(brushCurve.SlipAngle) <= 0.005;
for ith_stage = 2:3   % stages 1 and 2 (stage 3's shifts move the curve off zero)
	stageCurve = tireCurves(ith_stage);
	assert(max(abs(stageCurve.FyOverFz(smallSlip)./brushCurve.FyOverFz(smallSlip) - 1)) < 0.05);
end
% The peak itself comes at arctan(B X) = pi/(2C), about 0.33 rad here, past
% the plotted sweep (the brush tire is fully sliding by 0.29 rad), so it
% is checked on a wider sweep
wideAngles = (0:0.0005:1.5)';
assert(abs(max(fcn_VD_tireMagicFormula(wideAngles, matchInfo.Lateral, Stage=1)) - frictionCoefficient) < 1E-6);
fprintf(1,'   stage 1 lateral peak at %.3f rad; brush full sliding at %.3f rad\n', ...
	tan(pi/(2*matchInfo.Lateral.C))/matchInfo.Lateral.B, ...
	atan(3*frictionCoefficient/(matchInfo.Lateral.B*matchInfo.Lateral.C*matchInfo.Lateral.D)));
% ISO signs: positive slip angle, negative Fy, positive Mz near zero
positiveSlip = brushCurve.SlipAngle > 0 & brushCurve.SlipAngle < 0.02;
for ith_stage = 1:3
	assert(all(tireCurves(ith_stage).FyOverFz(positiveSlip) < 0));
	assert(all(tireCurves(ith_stage).MzOverFzPatch(positiveSlip) > 0));
end
fprintf(1,'   lateral: B %.2f, C %.2f, D %.2f; moment: B %.2f, C %.2f, D %.3f; longitudinal: B %.2f, C %.2f, D %.2f\n', ...
	matchInfo.Lateral.B, matchInfo.Lateral.C, matchInfo.Lateral.D, ...
	matchInfo.Moment.B, matchInfo.Moment.C, matchInfo.Moment.D, ...
	matchInfo.Longitudinal.B, matchInfo.Longitudinal.C, matchInfo.Longitudinal.D);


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

%% TEST case: each stage gives the one before when its new terms are zero
figNum = 20001;
titleString = sprintf('TEST case: stage reductions');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipValues = (-1:0.01:1)';
coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', 0, 'Sh', 0, 'Sv', 0);
stage1 = fcn_VD_tireMagicFormula(slipValues, coefficients, Stage=1);
stage2 = fcn_VD_tireMagicFormula(slipValues, coefficients, Stage=2);
stage3 = fcn_VD_tireMagicFormula(slipValues, coefficients, Stage=3);
assert(max(abs(stage2 - stage1)) < 1E-12);   % E = 0
assert(max(abs(stage3 - stage2)) < 1E-12);   % Sh = Sv = 0
% Missing E, Sh, Sv count as zero
shortCoefficients = struct('B', 8, 'C', 1.5, 'D', 2);
assert(max(abs(fcn_VD_tireMagicFormula(slipValues, shortCoefficients) - stage1)) < 1E-12);
assert(isempty(findall(groot, 'Type', 'figure')));   % no FigNum, no plot

%% TEST case: slope at zero slip is B*D (stage 0) and B*C*D (stages 1 to 3)
figNum = 20002;
titleString = sprintf('TEST case: slope at zero slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', -1.5);
tinySlip = [-1E-7; 1E-7];
for thisStage = 0:3
	tinyValues = fcn_VD_tireMagicFormula(tinySlip, coefficients, Stage=thisStage);
	slopeAtZero = diff(tinyValues)/diff(tinySlip);
	expectedSlope = coefficients.B*coefficients.D;
	if thisStage >= 1
		expectedSlope = coefficients.B*coefficients.C*coefficients.D;
	end
	assert(abs(slopeAtZero/expectedSlope - 1) < 1E-6);
end

%% TEST case: peak D, and the sliding value D sin(C pi/2) at large slip
figNum = 20003;
titleString = sprintf('TEST case: peak and sliding value');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wideSlip = (0:0.001:50)';
for thisC = [1.3 1.65 2.4]
	coefficients = struct('B', 8, 'C', thisC, 'D', 2);
	curveValues = fcn_VD_tireMagicFormula(wideSlip, coefficients, Stage=1);
	assert(abs(max(curveValues) - coefficients.D) < 1E-4);
	% arctan(B X) reaches pi/2 only slowly: at X = 50 it is within 0.0025 rad
	assert(abs(curveValues(end) - coefficients.D*sin(thisC*pi/2)) < 0.02);
end
% Stage 0 is a plain sine: it comes back down to zero at X = pi/B
coefficients = struct('B', 8, 'D', 2);
assert(abs(fcn_VD_tireMagicFormula(pi/8, coefficients, Stage=0)) < 1E-12);

%% TEST case: the curvature E keeps the slope at zero and the peak value
figNum = 20004;
titleString = sprintf('TEST case: curvature E');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wideSlip = (0:0.0005:5)';
peakSlips = zeros(3,1);
allE = [-1 0 0.5];
for ith_E = 1:3
	coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', allE(ith_E));
	curveValues = fcn_VD_tireMagicFormula(wideSlip, coefficients, Stage=2);
	[peakValue, peakIndex] = max(curveValues);
	assert(abs(peakValue - coefficients.D) < 1E-4);
	peakSlips(ith_E) = wideSlip(peakIndex);
end
% E < 0 makes Phi larger than X, so the peak comes at a smaller slip;
% E > 0 moves it to a larger slip
assert(peakSlips(1) < peakSlips(2) && peakSlips(2) < peakSlips(3));

%% TEST case: odd without shifts; the shifts move the curve
figNum = 20005;
titleString = sprintf('TEST case: symmetry and shifts');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipValues = (-1:0.01:1)';
coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', -0.5);
curveValues = fcn_VD_tireMagicFormula(slipValues, coefficients, Stage=3);
assert(max(abs(curveValues + flipud(curveValues))) < 1E-12);
coefficients.Sh = 0.02;
coefficients.Sv = 0.1;
assert(abs(fcn_VD_tireMagicFormula(-0.02, coefficients, Stage=3) - 0.1) < 1E-12);
unshifted = fcn_VD_tireMagicFormula(slipValues, rmfield(coefficients, {'Sh','Sv'}), Stage=3);
shifted = fcn_VD_tireMagicFormula(slipValues - 0.02, coefficients, Stage=3);
assert(max(abs(shifted - 0.1 - unshifted)) < 1E-12);

%% TEST case: a plot when FigNum is given
figNum = 20006;
titleString = sprintf('TEST case: plot');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', -0.5);
for thisStage = 0:3
	fcn_VD_tireMagicFormula((-1:0.01:1)', coefficients, Stage=thisStage, FigNum=figNum);
end
assert(isequal(get(gcf,'Number'),figNum));
assert(numel(findobj(gcf, 'Type', 'Line')) == 4);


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

%% Basic fast mode - FigNum=-1 gives the same values and draws nothing
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
slipValues = (-1:0.01:1)';
coefficients = struct('B', 8, 'C', 1.5, 'D', 2, 'E', -0.5, 'Sh', 0.01, 'Sv', 0.05);
normalValues = fcn_VD_tireMagicFormula(slipValues, coefficients);
fastValues = fcn_VD_tireMagicFormula(slipValues, coefficients, FigNum=-1);
assert(isequal(normalValues, fastValues));
assert(isempty(findall(groot, 'Type', 'figure')));

%% Compare speeds of normal mode and fast mode
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
Niterations = 200;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireMagicFormula(slipValues, coefficients);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireMagicFormula(slipValues, coefficients, FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Normal mode: %.6f s per call; fast mode: %.6f s per call\n', slowTime/Niterations, fastTime/Niterations);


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
	% A stage that does not exist
	fcn_VD_tireMagicFormula((0:0.1:1)', struct('B', 8, 'C', 1.5, 'D', 2), Stage=4);

	% C missing for stage 1
	fcn_VD_tireMagicFormula((0:0.1:1)', struct('B', 8, 'D', 2), Stage=1);

	% E of 1 or more
	fcn_VD_tireMagicFormula((0:0.1:1)', struct('B', 8, 'C', 1.5, 'D', 2, 'E', 1));

	% Slip as a row
	fcn_VD_tireMagicFormula(0:0.1:1, struct('B', 8, 'C', 1.5, 'D', 2));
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

%% fcn_INTERNAL_stageCurvesAndBrush
function [tireCurves, matchInfo] = fcn_INTERNAL_stageCurvesAndBrush(frictionCoefficient)
% The Magic Formula's stages 0 to 3 for the Prius front axle, matched to
% the brush tire (fcn_VD_brushModelParameters, st5dof: per axle), then
% the brush tire itself for comparison. The matching (Lesson 26):
%   D = friction coefficient (the curves are divided by the load), and
%   B*C*D = the brush model's stiffness over the load,
% so stages 1 to 3 have the brush tire's slope at zero slip and its peak.
% C is the typical value from Lesson 26 (Fy 1.30, Fx 1.65, Mz 2.40).
% Stage 2 adds E = -1 (lateral and longitudinal) and E = -0.5 (moment);
% stage 3 adds small shifts. These are illustrations, not fitted values.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleBrush = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;   % [front; rear], N
frontLoad = axleLoads(1);
patchLength = vehicleBrush.contact_patch_length(1);   % the full length, for the moment panel (D112)
halfPatchLength = patchLength/2;                       % brush theory's a (B008)
mu = frictionCoefficient*[1; 1];

% The sweeps (as in script_test_fcn_VD_plotTireCurves)
slipAngles = (-0.3:0.0025:0.3)';
slipPercent = [(-100:1:-1)'; 0; (1:1:99)'];
kappa = slipPercent/100;
traction = slipPercent > 0;
kappa(traction) = (slipPercent(traction)/100)./(1 - slipPercent(traction)/100);

% The brush tire
numberOfAngles = numel(slipAngles);
brushFy = zeros(numberOfAngles,1);
brushMz = zeros(numberOfAngles,1);
for ith_angle = 1:numberOfAngles
	tireForces = fcn_VD_tireBrushForces(slipAngles(ith_angle)*[1; 1], [0; 0], axleLoads, mu, vehicleBrush);
	brushFy(ith_angle) = tireForces(1,2);
	moments = fcn_VD_tireBrushAligningMoments(slipAngles(ith_angle)*[1; 1], axleLoads, mu, vehicleBrush);
	brushMz(ith_angle) = moments(1);
end
numberOfSlips = numel(kappa);
brushFx = zeros(numberOfSlips,1);
for ith_slip = 1:numberOfSlips
	tireForces = fcn_VD_tireBrushForces([0; 0], kappa(ith_slip)*[1; 1], axleLoads, mu, vehicleBrush);
	brushFx(ith_slip) = tireForces(1,1);
end
brushMzOverFzPatch = brushMz/(frontLoad*patchLength);

% The matched coefficients. The moment's peak and slope come from the
% brush curve itself (its trail at zero slip, a/3 with a the half length).
lateralC = 1.30;
lateral = struct('C', lateralC, 'D', frictionCoefficient, 'B', (vehicleBrush.Ca(1)/frontLoad)/(lateralC*frictionCoefficient));
longitudinalC = 1.65;
longitudinal = struct('C', longitudinalC, 'D', frictionCoefficient, 'B', (vehicleBrush.Cx(1)/frontLoad)/(longitudinalC*frictionCoefficient));
momentC = 2.40;
momentPeak = max(brushMzOverFzPatch);
momentSlope = (vehicleBrush.Ca(1)/frontLoad)*(halfPatchLength/3)/patchLength;
moment = struct('C', momentC, 'D', momentPeak, 'B', momentSlope/(momentC*momentPeak));

% Stage 0 uses B*D for its slope: same slope, so its B is C times larger
stageNames = {'Stage 0: D sin(BX), out to its first zero','Stage 1: + shape C', 'Stage 2: + curvature E', 'Stage 3: + shifts Sh, Sv'};
lineStyles = {':', '-.', '--', '-'};
tireCurves = struct('Name', {}, 'SlipAngle', {}, 'FyOverFz', {}, 'MzOverFzPatch', {}, 'SlipPercent', {}, 'FxOverFz', {}, 'LineStyle', {});
for thisStage = 0:3
	[lateralNow, longitudinalNow, momentNow] = deal(lateral, longitudinal, moment);
	if thisStage == 0
		lateralNow.B = lateral.B*lateral.C;
		longitudinalNow.B = longitudinal.B*longitudinal.C;
		momentNow.B = moment.B*moment.C;
	end
	if thisStage >= 2
		lateralNow.E = -1;
		longitudinalNow.E = -1;
		momentNow.E = -0.5;
	end
	if thisStage == 3
		lateralNow.Sh = 0.003;      lateralNow.Sv = 0.02;
		longitudinalNow.Sh = 0;     longitudinalNow.Sv = -0.01;   % about a rolling resistance
		momentNow.Sh = 0.003;       momentNow.Sv = 0.002;
	end
	ith_curve = thisStage + 1;
	tireCurves(ith_curve).Name = stageNames{ith_curve};
	tireCurves(ith_curve).SlipAngle = slipAngles;
	% ISO signs: Fy = -Y(alpha), Mz = +Y(alpha), Fx = +Y(kappa)
	tireCurves(ith_curve).FyOverFz = -fcn_VD_tireMagicFormula(slipAngles, lateralNow, Stage=thisStage);
	tireCurves(ith_curve).MzOverFzPatch = fcn_VD_tireMagicFormula(slipAngles, momentNow, Stage=thisStage);
	tireCurves(ith_curve).SlipPercent = slipPercent;
	tireCurves(ith_curve).FxOverFz = fcn_VD_tireMagicFormula(kappa, longitudinalNow, Stage=thisStage);
	tireCurves(ith_curve).LineStyle = lineStyles{ith_curve};
	if thisStage == 0
		% The plain sine is drawn only out to its first return to zero
		% (|B X| <= pi): past that it oscillates and hides the other curves
		% (traction slip reaches kappa = 99 on the middle panel)
		tireCurves(ith_curve).FyOverFz(abs(lateralNow.B*slipAngles) > pi) = NaN;
		tireCurves(ith_curve).MzOverFzPatch(abs(momentNow.B*slipAngles) > pi) = NaN;
		tireCurves(ith_curve).FxOverFz(abs(longitudinalNow.B*kappa) > pi) = NaN;
	end
end
ith_curve = 5;
tireCurves(ith_curve).Name = sprintf('Brush (st5dof, dt7dof), friction %.1f', frictionCoefficient);
tireCurves(ith_curve).SlipAngle = slipAngles;
tireCurves(ith_curve).FyOverFz = brushFy/frontLoad;
tireCurves(ith_curve).MzOverFzPatch = brushMzOverFzPatch;
tireCurves(ith_curve).SlipPercent = slipPercent;
tireCurves(ith_curve).FxOverFz = brushFx/frontLoad;
tireCurves(ith_curve).LineStyle = '-';

matchInfo.Lateral = lateral;
matchInfo.Longitudinal = longitudinal;
matchInfo.Moment = moment;
matchInfo.SlidingLateral = frictionCoefficient*sin(lateralC*pi/2);
end % Ends fcn_INTERNAL_stageCurvesAndBrush
