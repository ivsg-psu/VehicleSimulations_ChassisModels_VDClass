% script_test_fcn_VD_plotTireCurves.m
% tests fcn_VD_plotTireCurves.m
%
% Its DEMO case is also the first content of the tire-model comparison
% (Documents/Documentation_VDClass_TireCurves.md): the linear, brush and
% saturated linear tires, for the Prius's front axle.

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotTireCurves
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireCurves
%   % * First write (W076)
%   % * Moment panel as Mz/(Fz x patch length); field MzOverFzPatch
%   %   (D112); a check that it is free of units
%   % * Checks of the brush trail (L/6) and peak (0.1055 mu Fz a), with
%   %   a half the patch length, after the B008 fix (D119)
%   % * The saturated linear tire added as a third curve (W083)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireCurves
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireCurves
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireCurves
%   % * Solid lines only, told apart by color and width (L037, W147)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_plotTireCurves
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% TO-DO:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu
% - Add each new tire model's curves to the DEMO case as it is built
%   (Magic Formula and its intermediate forms first).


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

%% DEMO case: the linear, brush and saturated linear tires, Prius front axle, dry road
figNum = 10001;
titleString = sprintf('DEMO case: linear, brush and saturated linear tires, Prius front axle, friction 1.0');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

frictionCoefficient = 1.0;
[tireCurves, curveInfo] = fcn_INTERNAL_linearAndBrushCurves(frictionCoefficient);
plotHandles = fcn_VD_plotTireCurves(tireCurves, FrictionPeak=frictionCoefficient, ...
	Title=titleString, FigNum=figNum);

% Make sure the plot opened up, with three panels and both curves on each
assert(isequal(get(gcf,'Number'),figNum));
assert(all(isgraphics([plotHandles.AxesLateral plotHandles.AxesLongitudinal plotHandles.AxesMoment])));
assert(numel(plotHandles.Lines) == 3);
assert(all(isgraphics([plotHandles.Lines.Lateral plotHandles.Lines.Longitudinal plotHandles.Lines.Moment])));

% The physics the plot must show (ISO, D105):
linearCurve = tireCurves(1);
brushCurve = tireCurves(2);
smallSlip = abs(brushCurve.SlipAngle) > 0 & abs(brushCurve.SlipAngle) <= 0.005;
% 1. Positive slip angle: negative lateral force, positive aligning moment
positiveSlip = brushCurve.SlipAngle > 0 & brushCurve.SlipAngle < 0.05;
assert(all(brushCurve.FyOverFz(positiveSlip) < 0));
assert(all(brushCurve.MzOverFzPatch(positiveSlip) > 0));
assert(all(linearCurve.MzOverFzPatch(smallSlip & linearCurve.SlipAngle > 0) > 0));
% 2. Both are odd in the slip angle (the slip angles are symmetric)
assert(max(abs(brushCurve.FyOverFz + flipud(brushCurve.FyOverFz))) < 1E-12);
assert(max(abs(brushCurve.MzOverFzPatch + flipud(brushCurve.MzOverFzPatch))) < 1E-12);
% 3. Near zero slip, brush and linear agree (same stiffness, same trail)
assert(max(abs(brushCurve.FyOverFz(smallSlip)./linearCurve.FyOverFz(smallSlip) - 1)) < 0.01);
assert(max(abs(brushCurve.MzOverFzPatch(smallSlip)./linearCurve.MzOverFzPatch(smallSlip) - 1)) < 0.03);
% 3a. The moment panel is free of units (D112): near zero slip its slope
% is the cornering coefficient times trail/(patch length). Brush theory's
% trail is a/3 with a the half length (B008, D119), so trail/(patch
% length) = 1/6, whatever the tire size
momentSlope = brushCurve.MzOverFzPatch(smallSlip)./tan(brushCurve.SlipAngle(smallSlip));
assert(max(abs(momentSlope/(curveInfo.CorneringCoefficient/6) - 1)) < 0.03);
assert(abs(curveInfo.TrailAtZeroSlip/curveInfo.ContactPatchLength - 1/6) < 1E-12);
% 3b. Brush theory's peak moment: 0.1055*mu*Fz*a (at a quarter of full
% sliding), so 0.1055*mu/2 on this panel
assert(abs(max(brushCurve.MzOverFzPatch) - 0.1055*frictionCoefficient/2) < 0.002);
% 3c. The saturated linear tire (W083) is the linear tire below the
% friction limit, and exactly the limit beyond it; its moment is the
% fixed trail times its force, so it levels off at mu/6 and never falls
saturatedCurve = tireCurves(3);
linearLateral = -curveInfo.CorneringCoefficient*saturatedCurve.SlipAngle;
belowLimit = abs(linearLateral) < frictionCoefficient;
assert(max(abs(saturatedCurve.FyOverFz(belowLimit) - linearLateral(belowLimit))) < 1E-12);
assert(max(abs(saturatedCurve.FyOverFz(belowLimit) - linearCurve.FyOverFz(belowLimit))) < 0.01);   % the st2dof linear tire too
assert(all(abs(abs(saturatedCurve.FyOverFz(~belowLimit)) - frictionCoefficient) < 1E-12));
assert(abs(max(saturatedCurve.MzOverFzPatch) - frictionCoefficient/6) < 1E-12);
assert(abs(saturatedCurve.MzOverFzPatch(end) - frictionCoefficient/6) < 1E-12);
assert(max(abs(saturatedCurve.FxOverFz)) <= frictionCoefficient + 1E-12);
% 4. The brush force never passes the friction limit, and reaches it
assert(max(abs(brushCurve.FyOverFz)) <= frictionCoefficient + 1E-9);
assert(max(abs(brushCurve.FxOverFz)) <= frictionCoefficient + 1E-9);
assert(abs(max(abs(brushCurve.FyOverFz)) - frictionCoefficient) < 1E-6);
% 5. Braking gives negative Fx, traction positive Fx
assert(all(brushCurve.FxOverFz(brushCurve.SlipPercent < 0) < 0));
assert(all(brushCurve.FxOverFz(brushCurve.SlipPercent > 0) > 0));
fprintf(1,'   front axle load %.0f N; cornering coefficient %.2f per rad; trail at zero slip %.4f m; patch length %.4f m\n', ...
	curveInfo.AxleLoad, curveInfo.CorneringCoefficient, curveInfo.TrailAtZeroSlip, curveInfo.ContactPatchLength);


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

%% TEST case: a lateral-only model draws only on the lateral panel
figNum = 20001;
titleString = sprintf('TEST case: lateral-only curve');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curve = fcn_INTERNAL_lateralOnlyCurve();
plotHandles = fcn_VD_plotTireCurves(curve, FigNum=figNum);
assert(isgraphics(plotHandles.Lines(1).Lateral));
assert(isempty(plotHandles.Lines(1).Longitudinal));
assert(isempty(plotHandles.Lines(1).Moment));
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: peak and sliding friction lines are both drawn when they differ
figNum = 20002;
titleString = sprintf('TEST case: peak and sliding friction lines');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curve = fcn_INTERNAL_lateralOnlyCurve();
plotHandles = fcn_VD_plotTireCurves(curve, FrictionPeak=1.0, FrictionSliding=0.8, FigNum=figNum);
for forceAxes = [plotHandles.AxesLateral plotHandles.AxesLongitudinal]
	% Horizontal lines away from zero: +/- peak (light gray), +/- sliding (dark gray), all solid.
	% findall, not findobj: the lines are hidden from the legend
	% (HandleVisibility off), which also hides them from findobj
	constantLines = findall(forceAxes, 'Type', 'ConstantLine');
	isHorizontal = strcmp(get(constantLines, 'InterceptAxis'), 'y');
	lineValues = cell2mat(get(constantLines, 'Value'));
	lineGrays = cellfun(@(lineColor) lineColor(1), get(constantLines, 'Color'));
	assert(all(strcmp(get(constantLines, 'LineStyle'), '-')));   % no dotted or dashed lines (L037)
	frictionValues = sort(lineValues(isHorizontal & lineValues ~= 0 & lineGrays > 0.5));
	slidingValues = sort(lineValues(isHorizontal & lineValues ~= 0 & lineGrays < 0.5));
	assert(isequal(frictionValues(:)', [-1 1]));
	assert(isequal(slidingValues(:)', [-0.8 0.8]));
end
% Equal peak and sliding: only the peak lines
plotHandles = fcn_VD_plotTireCurves(curve, FrictionPeak=0.9, FrictionSliding=0.9, FigNum=figNum);
assert(numel(findall(plotHandles.AxesLateral, 'Type', 'ConstantLine', 'LineStyle', '-')) == 4);   % +/- peak, and the two zero lines

%% TEST case: the figure is cleared and reused
figNum = 20003;
titleString = sprintf('TEST case: same figure twice');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

curve = fcn_INTERNAL_lateralOnlyCurve();
fcn_VD_plotTireCurves(curve, FigNum=figNum);
plotHandles = fcn_VD_plotTireCurves(curve, FigNum=figNum);
assert(numel(findobj(plotHandles.Figure, 'Type', 'Axes')) == 3);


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

%% Basic fast mode - FigNum=-1 draws nothing
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
curve = fcn_INTERNAL_lateralOnlyCurve();
plotHandles = fcn_VD_plotTireCurves(curve, FigNum=-1);
assert(isempty(plotHandles.Figure));
assert(isempty(findall(groot, 'Type', 'figure')));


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
	% A missing field
	curve = rmfield(fcn_INTERNAL_lateralOnlyCurve(), 'MzOverFzPatch');
	fcn_VD_plotTireCurves(curve);

	% x and y of different lengths
	curve = fcn_INTERNAL_lateralOnlyCurve();
	curve.FyOverFz = curve.FyOverFz(1:end-1);
	fcn_VD_plotTireCurves(curve);

	% Slip beyond 100 percent
	curve = fcn_INTERNAL_lateralOnlyCurve();
	curve.SlipPercent = [-150; 0; 150];
	curve.FxOverFz = [-1; 0; 1];
	fcn_VD_plotTireCurves(curve);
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

%% fcn_INTERNAL_lateralOnlyCurve
function curve = fcn_INTERNAL_lateralOnlyCurve()
% A linear lateral curve only: no longitudinal force, no aligning moment
curve.Name = 'Linear, 10 per rad';
curve.SlipAngle = (-0.2:0.01:0.2)';
curve.FyOverFz = -10*curve.SlipAngle;
curve.MzOverFzPatch = [];
curve.SlipPercent = [];
curve.FxOverFz = [];
end % Ends fcn_INTERNAL_lateralOnlyCurve

%% fcn_INTERNAL_linearAndBrushCurves
function [tireCurves, curveInfo] = fcn_INTERNAL_linearAndBrushCurves(frictionCoefficient)
% The repo's two tire models today, for the Prius's front axle at its
% static load, using the models' own functions:
%   linear: fcn_VD_st2dofTireForcesLinear (lateral). Its longitudinal
%           stiffness and its trail are taken from the brush parameters,
%           so that both models have the same slopes at zero slip.
%   brush:  fcn_VD_tireBrushForces, fcn_VD_tireBrushAligningMoments,
%           with the parameters of fcn_VD_brushModelParameters (st5dof:
%           per axle). Forces divided by the axle load are the same as per
%           wheel.
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
vehicleBrush = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;   % [front; rear], N
frontLoad = axleLoads(1);
mu = frictionCoefficient*[1; 1];

% The sweeps
slipAngles = (-0.45:0.0025:0.45)';                     % rad: past the brush tire's full slide at 8 per rad (tan = 3/8, D209)
slipPercent = [(-100:1:-1)'; 0; (1:1:99)'];            % percent (traction stops at 99: 100 is infinite kappa)
kappa = slipPercent/100;                               % braking: kappa = percent/100
traction = slipPercent > 0;
kappa(traction) = (slipPercent(traction)/100)./(1 - slipPercent(traction)/100);   % traction: kappa = s/(1-s)

% Brush: lateral force and aligning moment (no wheel slip), then
% longitudinal force (no slip angle)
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

% Linear: the st2dof function for Fy; Fx = Cx*kappa; Mz = -trail*Fy, with
% the brush model's trail at zero slip (its moment over its force as the
% slip angle goes to zero): a/3, with a half the patch's full length
% contact_patch_length (Xi1 in fcn_VD_tireBrushAligningMoments; B008)
linearFy = zeros(numberOfAngles,1);
for ith_angle = 1:numberOfAngles
	axleForces = fcn_VD_st2dofTireForcesLinear(slipAngles(ith_angle)*[1 1], vehicleParameters, -1);
	linearFy(ith_angle) = axleForces(1);
end
patchLength = vehicleBrush.contact_patch_length(1);   % the full length
halfPatchLength = patchLength/2;                       % brush theory's a
trailAtZeroSlip = halfPatchLength/3;
linearMz = -trailAtZeroSlip*linearFy;
linearFx = vehicleBrush.Cx(1)*kappa;
% The linear model has no limit: its moment is drawn only while its force
% is still on the plot (1.6 x the friction limit), so it does not set the
% moment panel's scale
linearMz(abs(linearFy) > 1.6*frictionCoefficient*frontLoad) = NaN;

% Saturated linear (W083): the same stiffnesses and trail, cut off at the
% full-skid force mu*Fz. ISO signs: Fy = -Y, Mz = +M, Fx = +Y
[saturatedY, saturatedM] = fcn_VD_tireSaturatedLinear(slipAngles, vehicleBrush.Ca(1), frictionCoefficient*frontLoad, ...
	PneumaticTrail=trailAtZeroSlip);
saturatedFx = fcn_VD_tireSaturatedLinear(kappa, vehicleBrush.Cx(1), frictionCoefficient*frontLoad);

% The moment is divided by the load and by the patch's full length (D112)
tireCurves = struct('Name', {}, 'SlipAngle', {}, 'FyOverFz', {}, 'MzOverFzPatch', {}, 'SlipPercent', {}, 'FxOverFz', {}, 'LineStyle', {});
tireCurves(1).Name = 'Linear (st2dof; Fx and trail from the brush stiffnesses)';
tireCurves(1).SlipAngle = slipAngles;
tireCurves(1).FyOverFz = linearFy/frontLoad;
tireCurves(1).MzOverFzPatch = linearMz/(frontLoad*patchLength);
tireCurves(1).SlipPercent = slipPercent;
tireCurves(1).FxOverFz = linearFx/frontLoad;
tireCurves(1).LineStyle = '--';
tireCurves(2).Name = sprintf('Brush (st5dof, dt7dof), friction %.1f', frictionCoefficient);
tireCurves(2).SlipAngle = slipAngles;
tireCurves(2).FyOverFz = brushFy/frontLoad;
tireCurves(2).MzOverFzPatch = brushMz/(frontLoad*patchLength);
tireCurves(2).SlipPercent = slipPercent;
tireCurves(2).FxOverFz = brushFx/frontLoad;
tireCurves(2).LineStyle = '-';
tireCurves(3).Name = 'Saturated linear (same slopes and trail, cut off at the friction limit)';
tireCurves(3).SlipAngle = slipAngles;
tireCurves(3).FyOverFz = -saturatedY/frontLoad;
tireCurves(3).MzOverFzPatch = saturatedM/(frontLoad*patchLength);
tireCurves(3).SlipPercent = slipPercent;
tireCurves(3).FxOverFz = saturatedFx/frontLoad;
tireCurves(3).LineStyle = ':';

curveInfo.AxleLoad = frontLoad;
curveInfo.CorneringCoefficient = vehicleBrush.Ca(1)/frontLoad;
curveInfo.LongitudinalCoefficient = vehicleBrush.Cx(1)/frontLoad;
curveInfo.TrailAtZeroSlip = trailAtZeroSlip;
curveInfo.ContactPatchLength = patchLength;   % the full length
end % Ends fcn_INTERNAL_linearAndBrushCurves
