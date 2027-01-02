%% script_demo_VD_tires
% Demo: the tire models side by side. A tire turns slip into three things:
% a lateral force, a longitudinal force and an aligning moment. The demo
% shows them for the LINEAR tire (st2dof), then the BRUSH tire (st5dof,
% dt7dof) on a dry and a wet road; then braking while turning on the
% friction circle (the g-g plot), every model of the tire library; then
% where the linear tire is close enough; then the physics anchors every
% model is held to (D197), and the five library models against them: even
% with the same anchors, the models vary, which shows how they differ.
%
% Everything is for ONE front tire of the Prius, at its static load, per
% newton of load (normalized).
%
% How to run: first run script_demo_VD from the repo root (it installs the
% libraries this repo needs and puts its folders on the path), then either
% choose this demo from its menu, or type:
%       script_demo_VD_tires
% To open it at a chosen panel (as its explanation file may ask), set
% demoStartPanel first:
%       demoStartPanel = 5; script_demo_VD_tires
%
% It shows its work as panels in one figure, played by fcn_VD_demoPanels:
% the text at the top narrates each panel, and the buttons along the
% bottom go back and forward, pause, and change speed. It ends when the
% reader presses Close (or q, or Escape) or closes the figure.
% Units: slip angles in rad, wheel slip in percent; forces are per newton of
% load, so they have no unit.
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.2 (2026-12-28)

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tires
%   % * First write (W033): menu item "Tires", one narrative figure (L010)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.0 (Templates v1.6, W109, D157): the results are
%   % computed first, then played as panels by fcn_VD_demoPanels (goal,
%   % setup, linear tire, brush tire dry then wet, braking on the friction
%   % circle, where the linear tire is right, summary); each panel redraws
%   % the scene from scratch, so the reader can step back and forward;
%   % demoStartPanel opens it at a chosen panel. The story strip and
%   % demoPauseSeconds are gone; the narration wraps (D158).

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Angles plotted in radians, the same values in degrees on a second
%   % axis by fcn_VD_plotAddDegreeAxis (card #44, D187, Q220 C); no "Press
%   % the x button" closing line (Q222 A)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Three panels before the summary (W076, D205 (d)): the five tire
%   % models of fcn_VD_tireModel held to the same anchors, one model per
%   % step (D197, D198, D203); their aligning moments; the load rule at
%   % three loads. Parameters from vehicleParameters.TireFront (D205 (b))

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tires
%   % * Follows the anchors of D209: cornering coefficients from the
%   %   file (8 and 11), rated load 5690 N, peak at 0.16 rad
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tires
%   % * The goal panel shows the three things a tire makes from slip
%   %   (Sean's design, Q301, Q304 A): a sketch of each on top
%   %   (fcn_VD_plotTireSlipSketches), the linear tire's normalized lateral
%   %   force, longitudinal force and aligning moment below, with a dot at
%   %   the sketch's slip (Q302 A)
%   % * The story redrawn (D243 to D246, Sean's panel-by-panel review): the
%   %   setup panel folds into the goal; the linear and brush tires in the
%   %   goal's 2x3 style, all three columns, one tire per newton of load;
%   %   the g-g plot alone, one library model per step; then the side by
%   %   side, its green band matched by green points on the friction
%   %   circle; then the anchors alone, each with its meaning, the models
%   %   from step 2 (lateral, longitudinal, moment); the moment panel folds
%   %   into it. Headlines state the panel's claim (assertion style)
%   % * The load-rule panel dropped (Sean, Q314: not a comparison of tire
%   %   models; the TireAnchors doc keeps the load rule)
%   % * A panel of the longitudinal force alone, -100% to +100% slip
%   %   (Sean, 4:36 PM): at large slip the sliding friction sets the force
%   % * Dugoff in its textbook form (D245), the brush tire with a static
%   %   friction so it peaks at the anchor (D247)
%   % * The summary: all five models' lateral, longitudinal and moment
%   %   curves together, 1x3, no anchors (Sean, 4:52 PM)
%   % * The g-g panel brakes to a locked wheel, so the Magic Formula is
%   %   seen falling back toward sliding (D248, Q319 A)
%   % * The summary's closing sentence reworded (Sean, 8:12 PM, D249)

%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tires
%   % * The brush tire's friction falls with sliding speed (Svendenius
%   %   2003, eq. 4.14; Q321 A): its force no longer drops abruptly while
%   %   braking on the g-g plot. The texts follow; the Magic Formula's
%   %   force at a locked wheel now points against the sliding
%   % * Panels 6 and 7: the anchors are first in the legend, and each
%   %   model is added below them (Sean)
%   % * New panel 8, before the summary: how long each model takes, timed
%   %   when the demo starts, on the reader's computer (Sean, W143, Q331 A)

% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Solid lines only, told apart by color and width (L037, W147)

% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Demo script v2.2 (template v1.11, W189): each panel's text starts with its
%   % number as the figure counts it, and the summary names the panels

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
slipAngles = (-0.4:0.002:0.4)';        % rad, the sweep of slip angles
slipRatios = (-0.3:0.002:0.3)';        % the sweep of wheel slip (braking < 0 < traction)
frictionCoefficients = [1.0 0.5];      % dry, then wet, for the brush tire
anchorFriction = 0.75;                 % the anchors' sliding friction (D198), for the library panels
combinedSlipAngle = 0.07;              % rad (4 deg), held while braking on the g-g plot
wheelSlips = (0:-0.005:-0.99)';        % braking wheel slip, 0 to a locked wheel (kept above -1), on the g-g plot
secondsPerStep = 3;                    % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_tireModel','file') || ~exist('fcn_VD_demoPanels','file') || ~exist('fcn_VD_plotTireSlipSketches','file')
	error('Run script_demo_VD first, from the repo root: it puts this repo''s folders on the path.');
end

%% The goal, and the panel to start at
% The menu sets demoMenuChoice just before it runs this script, so the
% figure carries the option's number. A reader (or an explanation file)
% may set demoStartPanel to open the demo at that panel.
if exist('demoMenuChoice','var')
	demoLabel = sprintf('Demo %s', num2str(demoMenuChoice));
	clear demoMenuChoice
else
	demoLabel = 'Demo';
end
goalText = sprintf('%s: the tire models side by side, on the same slips and loads', demoLabel);
if exist('demoStartPanel','var')
	startPanel = demoStartPanel;
	clear demoStartPanel
else
	startPanel = 1;
end

%% The work: every result the panels show, computed first
% The tire: one front tire of the Prius every demo uses, at its static load
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
vehicleBrush = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);   % st5dof: per axle
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;   % [front; rear], N
tireLoad = axleLoads(1)/2;                    % N, one front tire
tireFront = vehicleParameters.TireFront;      % its parameters, held to the anchors (D205)
patchLength = 6*tireFront.PneumaticTrail;     % the brush tire's patch with that trail (a/3 = t)
curvesFor = @(modelName, mu) fcn_INTERNAL_tireCurves(modelName, mu, slipAngles, slipRatios, tireLoad, tireFront, patchLength);

% 1. The linear tire (st2dof): its forces grow with slip, without end
linearCurves = curvesFor('linear', anchorFriction);
linearLateralAtMax = abs(linearCurves.Lat(end));         % Fy/Fz at the largest slip angle
linearLongitudinalAtMax = abs(linearCurves.Lon(1));      % Fx/Fz at the largest braking slip

% 2. The brush tire (st5dof, dt7dof), dry then wet: the same slope, then a
% peak, then down toward friction x load as the patch slides faster (the
% library's brush: friction that falls with sliding speed; the vehicle
% models use one constant friction, so theirs has no peak)
numberOfFrictions = numel(frictionCoefficients);
brushCurves = cell(1, numberOfFrictions);
brushPeaks = zeros(2, numberOfFrictions);   % [largest |Fy|/Fz; slip angle there]
positiveSide = find(slipAngles > 0);
for ith_friction = 1:numberOfFrictions
	mu = frictionCoefficients(ith_friction);
	brushCurves{ith_friction} = curvesFor('brush', mu);
	lateralSize = abs(brushCurves{ith_friction}.Lat(positiveSide));
	[brushPeaks(1, ith_friction), peakIndex] = max(lateralSize);
	brushPeaks(2, ith_friction) = slipAngles(positiveSide(peakIndex));
end

% 3. Braking while turning: every library model, slip angle held, the
% wheel slip growing; forces per newton of load, [Fx Fy]
libraryModels = fcn_VD_tireModel('list');
numberOfModels = numel(libraryModels);
numberOfSlips = numel(wheelSlips);
combinedForces = cell(1, numberOfModels);
lateralKept = zeros(1, numberOfModels);
for ith_model = 1:numberOfModels
	tireForces = fcn_VD_tireModel(libraryModels{ith_model}, [combinedSlipAngle*ones(numberOfSlips,1) wheelSlips], ...
		tireLoad*ones(numberOfSlips,1), anchorFriction, tireFront, FigNum=-1);
	combinedForces{ith_model} = tireForces(:,1:2)/tireLoad;
	lateralKept(ith_model) = 100*tireForces(end,2)/tireForces(1,2);
end

% 4. Where the linear tire is close enough: the first slip angle (positive
% side) where the dry brush force is 10 percent below the linear force
positiveAngles = slipAngles > 0;
forceRatio = abs(brushCurves{1}.Lat(positiveAngles))./abs(linearCurves.Lat(positiveAngles));
positiveAngleList = slipAngles(positiveAngles);
tenPercentAngle = positiveAngleList(find(forceRatio < 0.9, 1));   % rad

% 5. The tire library: the five models of fcn_VD_tireModel, every one
% given the same anchors (vehicleParameters.TireFront; D198): its slope,
% peak (1.15 x sliding) at 0.16 rad, sliding friction, trail. What still
% differs between the curves is the models' form (D197)
libraryCurves = cell(1, numberOfModels);
libraryPeaks = zeros(numberOfModels, 2);   % [largest |Fy|/Fz, slip angle there]
wideSlipRatios = (-0.99:0.005:1)';         % locked wheel (-100%, kept above -1) to spinning (+100%)
libraryWideLongitudinal = zeros(numel(wideSlipRatios), numberOfModels);
for ith_model = 1:numberOfModels
	libraryCurves{ith_model} = curvesFor(libraryModels{ith_model}, anchorFriction);
	wideForces = fcn_VD_tireModel(libraryModels{ith_model}, [zeros(size(wideSlipRatios)) wideSlipRatios], ...
		tireLoad*ones(size(wideSlipRatios)), anchorFriction, tireFront, FigNum=-1);
	libraryWideLongitudinal(:, ith_model) = wideForces(:,1)/tireLoad;   % Fx/Fz
	[largestForce, largestIndex] = max(-libraryCurves{ith_model}.Lat(positiveAngles));
	libraryPeaks(ith_model, :) = [largestForce positiveAngleList(largestIndex)];
end

% 6. How long the models take, timed now, on this computer (a second or
% two): the library's call for 4 tires, and the equations alone of the
% Magic Formula and the brush tire (fcn_VD_tireEquationsAlone)
runtimes = fcn_INTERNAL_timeModels(libraryModels, {'magicFormula', 'brush'}, tireLoad, anchorFriction, tireFront);

% What the drawing functions need, in one structure
sceneData.SlipAngles = slipAngles;
sceneData.SlipRatios = slipRatios;
sceneData.TireFront = tireFront;
sceneData.PatchLength = patchLength;
sceneData.LinearCurves = linearCurves;
sceneData.BrushCurves = brushCurves;
sceneData.BrushPeaks = brushPeaks;
sceneData.FrictionCoefficients = frictionCoefficients;
sceneData.AnchorFriction = anchorFriction;
sceneData.CombinedSlipAngle = combinedSlipAngle;
sceneData.CombinedForces = combinedForces;
sceneData.TenPercentAngle = tenPercentAngle;
sceneData.LibraryModels = libraryModels;
sceneData.LibraryCurves = libraryCurves;
sceneData.WideSlipRatios = wideSlipRatios;
sceneData.LibraryWideLongitudinal = libraryWideLongitudinal;
sceneData.Runtimes = runtimes;

% One line per library model, for the steps of the g-g and anchors panels
% (what each does; Documents/Documentation_VDClass_TireAnchors.md)
anchorPeak = tireFront.PeakOverSliding*anchorFriction;
libraryNotes = dictionary( ...
	["linear", "saturatedLinear", "dugoff", "magicFormula", "brush"], [ ...
	"no friction limit", ...
	"jumps to the peak early and never slides", ...
	"rises toward sliding and never passes it: no peak in its form (D245)", ...
	"meets every target", ...
	"meets the peak in braking; in cornering its peak is lower and later, since the tire is softer there and slides faster"]);
ggNotes = dictionary( ...
	["linear", "saturatedLinear", "dugoff", "magicFormula", "brush"], [ ...
	"braking never costs it lateral force: it runs straight out of the circle", ...
	"stays on the peak circle once it reaches it: it knows no sliding", ...
	"trades lateral force for braking force along a curve of its own", ...
	"reaches the peak circle, then falls back toward the sliding circle", ...
	"trades lateral force for braking force, then falls gradually toward the sliding circle"]);
libraryStepLines = cell(numberOfModels, 1);
ggStepLines = cell(numberOfModels, 1);
for ith_model = 1:numberOfModels
	thisModel = string(libraryModels{ith_model});
	libraryStepLines{ith_model} = sprintf('%s: largest force %.2f Fz at %.3f rad: %s.', ...
		thisModel, libraryPeaks(ith_model,1), libraryPeaks(ith_model,2), libraryNotes(thisModel));
	ggStepLines{ith_model} = sprintf('%s: %s (%.0f%% of its lateral force kept at %.0f%% braking slip).', ...
		thisModel, ggNotes(thisModel), lateralKept(ith_model), 100*abs(wheelSlips(end)));
end
sceneData.LibraryStepLines = libraryStepLines;
sceneData.GgStepLines = ggStepLines;

%% The panels: one per step of the story
% Each panel's drawing function draws its whole scene, from scratch, so
% any panel can be shown again. The first line of each panel states its
% claim (assertion style); the plots are the evidence.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({['Panel 1 (goal): a tire turns slip into three things: a lateral force, a longitudinal force, and an aligning moment ' ...
	'(sketches, signs as shown; below, the simple linear tire as a placeholder). Where does the linear tire stop being right? ' ...
	'The same slips go into the linear tire (st2dof) and the brush tire (st5dof, dt7dof).']}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 2: the linear tire (st2dof) grows without end: at %.1f rad its lateral force is %.1f times the load, ' ...
	'and braking at %.0f%% slip, %.1f times. No road can push that hard.'], slipAngles(end), linearLateralAtMax, ...
	100*abs(slipRatios(1)), linearLongitudinalAtMax)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({['Panel 3: the brush tire follows the linear tire at small slip, then peaks and falls back toward friction x load ' ...
	'(thin light lines) as it slides faster. (st5dof and dt7dof use it with one constant friction: no peak.)']}, ...
	numberOfFrictions, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 4: braking while turning (slip angle held at %.2f rad, friction %.2f): the linear tire ignores the ' ...
	'friction circle; every other model bends along it, each its own way.'], combinedSlipAngle, anchorFriction)}, ...
	numberOfModels, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 5: near zero slip the friction circle does not matter: the linear tire is within 10%% of the dry brush tire ' ...
	'only below %.3f rad (%.1f deg): green, on both sides.'], tenPercentAngle, tenPercentAngle*180/pi)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({['Panel 6: an anchor is a number every tire should show, whatever its model: a slope at zero slip, a peak and where it is, ' ...
	'a sliding force, a trail and where the moment returns to zero. Then the five models, one per step, held to them.']}, ...
	1 + numberOfModels, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 7: over the whole range of wheel slip, from a locked wheel (-100%%) to one spinning at twice ' ...
	'its speed (+100%%), the models that know sliding settle near %.2f, the sliding force: at large slip the ' ...
	'sliding friction alone sets the force, and the peak (x) is a small-slip effect. Saturated linear holds its peak instead.'], anchorFriction)}, ...
	1, secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 8: a tire''s equations are quick: most of a library call is the MATLAB code around them. For the ' ...
	'same 4 tires, the equations alone take %.1f%% (Magic Formula) and %.1f%% (brush) of the call''s time.'], 100*runtimes.EquationShares); ...
	'Many tires at once take far less time each. Timed just now on this computer; rough sizes, different at every run.'}, ...
	1, secondsPerStep, drawStage(9)); ...
	fcn_INTERNAL_makePanel({sprintf(['Panel 9 (summary): the linear tire is right only below about %.3f rad (%.1f deg, dry; panel 5). Near the limit, ' ...
	'on a slippery road (panel 3) or braking while turning (panel 4), use st5dof or dt7dof.'], tenPercentAngle, tenPercentAngle*180/pi); ...
	'Even with the same anchors, there are variations between the models that illustrate their differences (panel 6).'}, ...
	1, secondsPerStep, drawStage(8))];

%% Play the panels
fcn_VD_demoPanels(panels, Goal=goalText, FigureTag='script_demo_VD_tires', StartPanel=startPanel);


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

%% fcn_INTERNAL_makePanel
function panel = fcn_INTERNAL_makePanel(lines, numSteps, secondsPerStep, drawFunction)
% One panel, with the fields fcn_VD_demoPanels reads
panel.Lines = lines;
panel.Nsteps = numSteps;
panel.Seconds = secondsPerStep;
panel.DrawFcn = drawFunction;
end % Ends fcn_INTERNAL_makePanel

%% fcn_INTERNAL_tireCurves
function curves = fcn_INTERNAL_tireCurves(modelName, mu, slipAngles, slipRatios, tireLoad, tireFront, patchLength)
% One tire model's three curves, per newton of load: lateral force and
% aligning moment against slip angle (no braking), longitudinal force
% against wheel slip (no slip angle)
numberOfAngles = numel(slipAngles);
numberOfRatios = numel(slipRatios);
lateralForces = fcn_VD_tireModel(modelName, [slipAngles zeros(numberOfAngles,1)], tireLoad*ones(numberOfAngles,1), ...
	mu, tireFront, FigNum=-1);
longitudinalForces = fcn_VD_tireModel(modelName, [zeros(numberOfRatios,1) slipRatios], tireLoad*ones(numberOfRatios,1), ...
	mu, tireFront, FigNum=-1);
curves.Lat = lateralForces(:,2)/tireLoad;                   % Fy/Fz
curves.Mom = lateralForces(:,3)/(tireLoad*patchLength);     % Mz/(Fz Lp)
curves.Lon = longitudinalForces(:,1)/tireLoad;              % Fx/Fz
end % Ends fcn_INTERNAL_tireCurves

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws one panel's scene: 1 the goal, 2 the linear tire, 3 the brush tire
% (one friction per step), 4 the g-g plot (one model per step), 5 the side
% by side, 6 the anchors (then one model per step), 7 the longitudinal
% force over the whole slip range, 8 the summary (the load-rule panel was
% dropped, Sean 2026-12-21, Q314: not a comparison of tire models), 9 the
% runtimes (panel 8, shown before the summary)
stepLines = {};
switch stage
	case 1
		fcn_INTERNAL_drawGoal(demoAxes, sceneData);
	case 2
		curveSets = {sceneData.LinearCurves};
		fcn_INTERNAL_drawColumns(demoAxes, sceneData, curveSets, {'linear tire'}, {[0 0.45 0.74]}, 2, []);
	case 3
		numberShown = stepIndex;
		curveSets = [{sceneData.LinearCurves} sceneData.BrushCurves(1:numberShown)];
		names = [{'linear tire'} arrayfun(@(mu) sprintf('brush, friction %.1f', mu), ...
			sceneData.FrictionCoefficients(1:numberShown), 'UniformOutput', false)];
		colors = [{[0 0.45 0.74]} {[0.85 0.33 0.10], [0.47 0.67 0.19]}];
		fcn_INTERNAL_drawColumns(demoAxes, sceneData, curveSets, names, colors(1:numberShown+1), ...
			[3 repmat(1.8, 1, numberShown)], sceneData.FrictionCoefficients(1:numberShown));
		mu = sceneData.FrictionCoefficients(stepIndex);
		stepLines = {sprintf(['Friction %.1f: in cornering it peaks at %.2f x load (%.3f rad), then falls toward %.1f x load ' ...
			'as the patch slides.'], mu, sceneData.BrushPeaks(1, stepIndex), sceneData.BrushPeaks(2, stepIndex), mu)};
		if mu < 1
			stepLines{end+1} = 'On the wet road every curve bends away from the straight line much sooner.';
		end
	case 4
		fcn_INTERNAL_drawFrictionCircle(demoAxes, sceneData, stepIndex);
		stepLines = sceneData.GgStepLines(stepIndex);
	case 5
		fcn_INTERNAL_drawSideBySide(demoAxes, sceneData);
	case 6
		fcn_INTERNAL_drawAnchors(demoAxes, sceneData, stepIndex);
		if stepIndex >= 2
			stepLines = sceneData.LibraryStepLines(stepIndex - 1);
		end
	case 7
		fcn_INTERNAL_drawWideLongitudinal(demoAxes, sceneData);
	case 8
		fcn_INTERNAL_drawSummary(demoAxes, sceneData);
	case 9
		fcn_INTERNAL_drawRuntimes(demoAxes, sceneData);
end
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_timeModels
function runtimes = fcn_INTERNAL_timeModels(libraryModels, equationModels, tireLoad, friction, tireFront)
% Seconds per tire, the median of a few repeats (the first, a warm-up, is
% not kept): each library model called for 4 tires; the equations alone,
% for the same 4 tires, and for very many tires at once
numberOfRepeats = 5;
fourSlips = [0.05 -0.03; 0.04 -0.02; 0.05 -0.03; 0.04 -0.02];   % [slip angle (rad), slip ratio]
fourLoads = tireLoad*ones(4,1);
runtimes.Library = zeros(1, numel(libraryModels));
for ith_model = 1:numel(libraryModels)
	callLibrary = @() fcn_VD_tireModel(libraryModels{ith_model}, fourSlips, fourLoads, friction, tireFront, FigNum=-1);
	runtimes.Library(ith_model) = fcn_INTERNAL_medianTime(callLibrary, 100, numberOfRepeats)/4;
end
runtimes.ManyTires = 1E6;
manyAngles = linspace(-0.4, 0.4, runtimes.ManyTires)';
manyRatios = -0.98*mod((1:runtimes.ManyTires)'*0.618, 1);       % spread over the braking range
runtimes.EquationRows = zeros(1, numel(equationModels));        % their rows among the library models
runtimes.EquationsFour = zeros(1, numel(equationModels));
runtimes.EquationsMany = zeros(1, numel(equationModels));
for ith_model = 1:numel(equationModels)
	theseEquations = fcn_VD_tireEquationsAlone(equationModels{ith_model}, tireLoad, friction, tireFront, FigNum=-1);
	runtimes.EquationRows(ith_model) = find(strcmp(libraryModels, equationModels{ith_model}));
	runtimes.EquationsFour(ith_model) = fcn_INTERNAL_medianTime(@() theseEquations(fourSlips(:,1), fourSlips(:,2)), 1000, numberOfRepeats)/4;
	runtimes.EquationsMany(ith_model) = fcn_INTERNAL_medianTime(@() theseEquations(manyAngles, manyRatios), 1, numberOfRepeats)/runtimes.ManyTires;
end
runtimes.EquationShares = runtimes.EquationsFour./runtimes.Library(runtimes.EquationRows);
end % Ends fcn_INTERNAL_timeModels

%% fcn_INTERNAL_medianTime
function secondsPerCall = fcn_INTERNAL_medianTime(thisCall, numberOfCalls, numberOfRepeats)
% The median time of one call, s; the first repeat warms up and is dropped
times = zeros(1, numberOfRepeats + 1);
for ith_repeat = 1:numberOfRepeats + 1
	startTime = tic;
	for ith_call = 1:numberOfCalls
		thisCall();
	end
	times(ith_repeat) = toc(startTime)/numberOfCalls;
end
secondsPerCall = median(times(2:end));
end % Ends fcn_INTERNAL_medianTime

%% fcn_INTERNAL_drawRuntimes
function fcn_INTERNAL_drawRuntimes(demoAxes, sceneData)
% One row per library model, time per tire on a log scale: the library's
% call (filled circle), the equations alone for 4 tires (open circle) and
% for many tires at once (open diamond)
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
leftEdge = 0.17;   % room for the models' names
rowBox = [leftEdge, plotBox(2) + 0.16*plotBox(4), 0.96 - leftEdge, 0.84*plotBox(4)];
rowAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', rowBox);
hold(rowAxes, 'on'); grid(rowAxes, 'on'); box(rowAxes, 'on');
runtimes = sceneData.Runtimes;
numberOfModels = numel(sceneData.LibraryModels);
modelColors = lines(numberOfModels);
toMicroseconds = 1E6;
allTimes = toMicroseconds*[runtimes.Library runtimes.EquationsFour runtimes.EquationsMany];

for ith_equation = 1:numel(runtimes.EquationRows)
	thisRow = runtimes.EquationRows(ith_equation);
	thisColor = modelColors(thisRow,:);
	manyTime = toMicroseconds*runtimes.EquationsMany(ith_equation);
	fourTime = toMicroseconds*runtimes.EquationsFour(ith_equation);
	plot(rowAxes, [manyTime toMicroseconds*runtimes.Library(thisRow)], [thisRow thisRow], '-', 'Color', 0.45*thisColor + 0.55, 'LineWidth', 1.2, 'HandleVisibility', 'off');
	plot(rowAxes, manyTime, thisRow, 'd', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', thisColor, 'LineWidth', 2, 'HandleVisibility', 'off');
	plot(rowAxes, fourTime, thisRow, 'o', 'MarkerSize', 9, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', thisColor, 'LineWidth', 2, 'HandleVisibility', 'off');
	fcn_INTERNAL_labelTime(rowAxes, manyTime, thisRow);
	fcn_INTERNAL_labelTime(rowAxes, fourTime, thisRow);
end
for ith_model = 1:numberOfModels
	libraryTime = toMicroseconds*runtimes.Library(ith_model);
	plot(rowAxes, libraryTime, ith_model, 'o', 'MarkerSize', 9, 'MarkerFaceColor', modelColors(ith_model,:), 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
	fcn_INTERNAL_labelTime(rowAxes, libraryTime, ith_model);
end
% The legend names the markers, not the models (their names are at the left)
plot(rowAxes, nan, nan, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'library call, 4 tires');
plot(rowAxes, nan, nan, 'ko', 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'DisplayName', 'equations alone, 4 tires');
plot(rowAxes, nan, nan, 'kd', 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'DisplayName', 'equations alone, 1,000,000 tires at once');
set(rowAxes, 'XScale', 'log', 'XLim', [10^floor(log10(min(allTimes)/1.5)) 10^ceil(log10(max(allTimes)*1.5))], 'YDir', 'reverse', ...
	'YLim', [0.4 numberOfModels + 0.6], 'YTick', 1:numberOfModels, 'YTickLabel', sceneData.LibraryModels, 'TickLabelInterpreter', 'tex');
xlabel(rowAxes, 'Time per tire [\mus], log scale: each power of 10 is 10 times longer', 'Interpreter', 'tex');
legendHandle = legend(rowAxes, 'Interpreter', 'none', 'FontSize', 8, 'Orientation', 'horizontal', 'Location', 'none');
set(legendHandle, 'Units', 'normalized');
legendSize = get(legendHandle, 'Position');
set(legendHandle, 'Position', [0.5 - legendSize(3)/2, plotBox(2) - 0.02, legendSize(3), legendSize(4)]);
set(rowAxes, 'InnerPosition', rowBox);
end % Ends fcn_INTERNAL_drawRuntimes

%% fcn_INTERNAL_labelTime
function fcn_INTERNAL_labelTime(rowAxes, microseconds, row)
% The time over its marker, two digits: it is a rough size
text(rowAxes, microseconds, row - 0.3, sprintf('%s \\mus', num2str(round(microseconds, 2, 'significant'))), ...
	'HorizontalAlignment', 'center', 'FontSize', 8, 'Interpreter', 'tex');
end % Ends fcn_INTERNAL_labelTime

%% fcn_INTERNAL_makeColumns
function [sketchAxes, plotAxes] = fcn_INTERNAL_makeColumns(demoAxes, flagSketches)
% Three columns across the whole figure width (lateral, longitudinal,
% moment), in the place of the navigator's axes. With sketches: a sketch
% row on top (taller) and a plot row below; without: one tall plot row.
% The navigator deletes every axes tagged 'demoPanels_tile' before the
% next step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
leftMargin = 0.06; rightMargin = 0.02;
usableWidth = 1 - leftMargin - rightMargin;
columnGap = 0.08*usableWidth;   % room for the next column's y label
columnWidth = (usableWidth - 2*columnGap)/3;
if flagSketches
	rowGap = 0.13*plotBox(4);    % room for the degree axis above the plots
	plotHeight = 0.36*(plotBox(4) - rowGap);
	sketchHeight = plotBox(4) - rowGap - plotHeight + 0.04;   % the sketches may use some of the space above
else
	plotHeight = 0.92*plotBox(4);
end
sketchAxes = gobjects(1, 3);
plotAxes = gobjects(1, 3);
for ith_column = 1:3
	leftEdge = leftMargin + (ith_column - 1)*(columnWidth + columnGap);
	if flagSketches
		sketchAxes(ith_column) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
			'InnerPosition', [leftEdge-0.03 plotBox(2)+plotHeight+rowGap columnWidth+0.06 sketchHeight]);
	end
	plotAxes(ith_column) = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
		'InnerPosition', [leftEdge plotBox(2) columnWidth plotHeight]);
	hold(plotAxes(ith_column), 'on'); grid(plotAxes(ith_column), 'on'); box(plotAxes(ith_column), 'on');
end
end % Ends fcn_INTERNAL_makeColumns

%% fcn_INTERNAL_labelColumns
function fcn_INTERNAL_labelColumns(plotAxes, sceneData, yLimits, titles)
% The three plots' limits, zero lines, labels and titles; angles in
% radians with degrees on top (card #44, D187). The titles are set here,
% before the degree axes move them up
if nargin < 4
	titles = {'Normalized lateral force', 'Normalized longitudinal force', 'Normalized aligning moment'};
end
xLabels = {'Slip angle \alpha [rad]', 'Slip [%]  (braking < 0 < traction)', 'Slip angle \alpha [rad]'};
yLabels = {'F_y / F_z', 'F_x / F_z', 'M_z / (F_z L_p)'};
xLimits = {sceneData.SlipAngles([1 end])', 100*sceneData.SlipRatios([1 end])', sceneData.SlipAngles([1 end])'};
for ith_column = 1:3
	thisAxes = plotAxes(ith_column);
	xlim(thisAxes, xLimits{ith_column});
	ylim(thisAxes, yLimits{ith_column});
	xline(thisAxes, 0, 'k-', 'HandleVisibility', 'off');
	yline(thisAxes, 0, 'k-', 'HandleVisibility', 'off');
	xlabel(thisAxes, xLabels{ith_column}, 'Interpreter', 'tex');
	ylabel(thisAxes, yLabels{ith_column}, 'Interpreter', 'tex');
	title(thisAxes, titles{ith_column}, 'Interpreter', 'none');
end
fcn_VD_plotAddDegreeAxis(plotAxes(1), Axis='x', FigNum=-1);
fcn_VD_plotAddDegreeAxis(plotAxes(3), Axis='x', FigNum=-1);
end % Ends fcn_INTERNAL_labelColumns

%% fcn_INTERNAL_drawGoal
function fcn_INTERNAL_drawGoal(demoAxes, sceneData)
% The goal panel (Sean, 2026-12-21, Q301, Q304 A): the three things a tire
% makes from slip, one column each. Top row: a stick-figure sketch of each
% (fcn_VD_plotTireSlipSketches); bottom row: each one per newton of load
% for the linear tire, as a placeholder, with a dot where the sketch above
% sits (Q302 A).
sketchSlipAngle = -10*pi/180;   % rad: the tire turned left of its velocity
sketchSlipRatio = -0.05;        % braking
tireFront = sceneData.TireFront;
[sketchAxes, plotAxes] = fcn_INTERNAL_makeColumns(demoAxes, true);
fcn_VD_plotTireSlipSketches(sketchAxes, SlipAngle=sketchSlipAngle, SlipRatio=sketchSlipRatio, FigNum=-1);

% The linear tire, per newton of load: slope at zero slip, without end
lineColor = [0 0.45 0.74];
forceColor = [0.85 0.10 0.10];
momentColor = [0.10 0.35 0.85];
linearCurves = sceneData.LinearCurves;
plot(plotAxes(1), sceneData.SlipAngles, linearCurves.Lat, 'LineWidth', 2.5, 'Color', lineColor, 'DisplayName', 'linear tire (placeholder)');
plot(plotAxes(1), sketchSlipAngle, -tireFront.CorneringCoefficient*sketchSlipAngle, 'o', 'MarkerSize', 8, ...
	'MarkerFaceColor', forceColor, 'MarkerEdgeColor', 'k', 'DisplayName', 'the sketch above');
plot(plotAxes(2), 100*sceneData.SlipRatios, linearCurves.Lon, 'LineWidth', 2.5, 'Color', lineColor);
plot(plotAxes(2), 100*sketchSlipRatio, tireFront.LongitudinalStiffnessCoefficient*sketchSlipRatio, 'o', 'MarkerSize', 8, ...
	'MarkerFaceColor', forceColor, 'MarkerEdgeColor', 'k');
plot(plotAxes(3), sceneData.SlipAngles, linearCurves.Mom, 'LineWidth', 2.5, 'Color', lineColor);
momentSlope = tireFront.PneumaticTrail*tireFront.CorneringCoefficient/sceneData.PatchLength;
plot(plotAxes(3), sketchSlipAngle, momentSlope*sketchSlipAngle, 'o', 'MarkerSize', 8, ...
	'MarkerFaceColor', momentColor, 'MarkerEdgeColor', 'k');
legend(plotAxes(1), 'Location', 'northeast', 'Interpreter', 'none', 'FontSize', 8);
fcn_INTERNAL_labelColumns(plotAxes, sceneData, {[-1.5 1.5], [-1.5 1.5], [-0.3 0.3]});
end % Ends fcn_INTERNAL_drawGoal

%% fcn_INTERNAL_drawColumns
function fcn_INTERNAL_drawColumns(demoAxes, sceneData, curveSets, names, colors, widths, frictionLines)
% The 2x3 style of the goal panel (Q308 A): the sketches on top, and the
% given tires' three curves below, per newton of load; thin light
% lines at each friction's limit (friction x load), in its curve's color
[sketchAxes, plotAxes] = fcn_INTERNAL_makeColumns(demoAxes, true);
fcn_VD_plotTireSlipSketches(sketchAxes, FigNum=-1);
for ith_set = 1:numel(curveSets)
	theseCurves = curveSets{ith_set};
	plot(plotAxes(1), sceneData.SlipAngles, theseCurves.Lat, '-', 'LineWidth', widths(ith_set), 'Color', colors{ith_set}, ...
		'DisplayName', names{ith_set});
	plot(plotAxes(2), 100*sceneData.SlipRatios, theseCurves.Lon, '-', 'LineWidth', widths(ith_set), 'Color', colors{ith_set});
	plot(plotAxes(3), sceneData.SlipAngles, theseCurves.Mom, '-', 'LineWidth', widths(ith_set), 'Color', colors{ith_set});
end
for ith_friction = 1:numel(frictionLines)
	for ith_column = 1:2
		yline(plotAxes(ith_column), frictionLines(ith_friction)*[-1 1], '-', 'Color', 0.45*colors{ith_friction + 1} + 0.55, ...
			'LineWidth', 1.2, 'HandleVisibility', 'off');
	end
end
legend(plotAxes(1), 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 7);
fcn_INTERNAL_labelColumns(plotAxes, sceneData, {[-1.5 1.5], [-1.5 1.5], [-0.3 0.3]});
end % Ends fcn_INTERNAL_drawColumns

%% fcn_INTERNAL_drawFrictionCircle
function fcn_INTERNAL_drawFrictionCircle(demoAxes, sceneData, stepIndex)
% The g-g plot alone (Q309 A): each library model's force, per newton of
% load, as the braking slip grows to a locked wheel with the slip angle
% held; one model per step (linear first). The circles: the sliding
% friction (dark gray) and the peak (light gray).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
circleAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) 0.62*plotBox(3) plotBox(4)]);
hold(circleAxes, 'on'); grid(circleAxes, 'on'); box(circleAxes, 'on');
circleAngles = linspace(0, 2*pi, 361);
mu = sceneData.AnchorFriction;
peak = sceneData.TireFront.PeakOverSliding*mu;
plot(circleAxes, mu*cos(circleAngles), mu*sin(circleAngles), '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, ...
	'DisplayName', sprintf('sliding: friction %.2f', mu));
plot(circleAxes, peak*cos(circleAngles), peak*sin(circleAngles), '-', 'Color', [0.60 0.60 0.60], 'LineWidth', 1.2, ...
	'DisplayName', sprintf('peak: %.2f', peak));
modelColors = lines(numel(sceneData.LibraryModels));
for ith_model = 1:stepIndex
	forces = sceneData.CombinedForces{ith_model};
	plot(circleAxes, forces(:,1), forces(:,2), 'LineWidth', 2, 'Color', modelColors(ith_model,:), ...
		'DisplayName', sceneData.LibraryModels{ith_model});
	plot(circleAxes, forces(1,1), forces(1,2), 'o', 'MarkerSize', 7, 'Color', modelColors(ith_model,:), ...
		'MarkerFaceColor', modelColors(ith_model,:), 'HandleVisibility', 'off');
end
axis(circleAxes, 'equal');
xlim(circleAxes, [-1.2 0.2]);
ylim(circleAxes, [-1.0 0.4]);
xlabel(circleAxes, 'F_x / F_z  (braking < 0)', 'Interpreter', 'tex');
ylabel(circleAxes, 'F_y / F_z', 'Interpreter', 'tex');
title(circleAxes, sprintf('Slip angle held at %.2f rad; braking to a locked wheel (dot: no braking)', sceneData.CombinedSlipAngle), ...
	'Interpreter', 'none', 'FontSize', 9);
legendHandle = legend(circleAxes, 'Interpreter', 'none', 'FontSize', 8);
set(legendHandle, 'Units', 'normalized');
legendPosition = get(legendHandle, 'Position');
set(legendHandle, 'Location', 'none', 'Position', [plotBox(1)+0.68*plotBox(3), plotBox(2)+0.5*plotBox(4), legendPosition(3), legendPosition(4)]);
set(circleAxes, 'InnerPosition', [plotBox(1) plotBox(2) 0.62*plotBox(3) plotBox(4)]);
end % Ends fcn_INTERNAL_drawFrictionCircle

%% fcn_INTERNAL_drawSideBySide
function fcn_INTERNAL_drawSideBySide(demoAxes, sceneData)
% Left: lateral force against slip angle, the linear and the dry brush
% tire, the band where the linear tire is within 10% shaded green. Right:
% the same pure-cornering sweep on the friction circle (no braking, so on
% the Fy axis), green for the same slip angles (Q310 B): one to one.
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapWidth = 0.10;
leftWidth = 0.58*(plotBox(3) - gapWidth);
rightWidth = plotBox(3) - gapWidth - leftWidth;
leftAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) leftWidth plotBox(4)]);
rightAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1)+leftWidth+gapWidth plotBox(2) rightWidth plotBox(4)]);
hold(leftAxes, 'on'); grid(leftAxes, 'on'); box(leftAxes, 'on');
hold(rightAxes, 'on'); grid(rightAxes, 'on'); box(rightAxes, 'on');
greenFill = [0.85 0.95 0.85];
greenPoint = [0.20 0.65 0.20];
linearColor = [0 0.45 0.74];
brushColor = [0.85 0.33 0.10];
slipAngles = sceneData.SlipAngles;
tenPercentAngle = sceneData.TenPercentAngle;
dryFriction = sceneData.FrictionCoefficients(1);
linearLateral = sceneData.LinearCurves.Lat;
brushLateral = sceneData.BrushCurves{1}.Lat;

% Left
viewLimit = 0.2;   % rad
fill(leftAxes, tenPercentAngle*[-1 1 1 -1], 1.5*[-1 -1 1 1], greenFill, 'EdgeColor', 'none', ...
	'DisplayName', sprintf('linear within 10%%: < %.3f rad', tenPercentAngle));
plot(leftAxes, slipAngles, linearLateral, '-', 'LineWidth', 4, 'Color', linearColor, 'DisplayName', 'linear');
plot(leftAxes, slipAngles, brushLateral, '-', 'LineWidth', 2, 'Color', brushColor, ...
	'DisplayName', sprintf('brush, friction %.1f', dryFriction));
xlim(leftAxes, viewLimit*[-1 1]); ylim(leftAxes, [-1.5 1.5]);
xline(leftAxes, 0, 'k-', 'HandleVisibility', 'off'); yline(leftAxes, 0, 'k-', 'HandleVisibility', 'off');
xlabel(leftAxes, 'Slip angle \alpha [rad]  (no braking)', 'Interpreter', 'tex');
ylabel(leftAxes, 'F_y / F_z', 'Interpreter', 'tex');
title(leftAxes, 'Lateral force against slip angle', 'Interpreter', 'none');
legend(leftAxes, 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 7);
fcn_VD_plotAddDegreeAxis(leftAxes, Axis='x', FigNum=-1);

% Right: every 0.01 rad of the same sweep, on the friction circle
pointAngles = (-viewLimit:0.01:viewLimit)';
pointLinear = interp1(slipAngles, linearLateral, pointAngles);
pointBrush = interp1(slipAngles, brushLateral, pointAngles);
isGreen = abs(pointAngles) < tenPercentAngle;
circleAngles = linspace(0, 2*pi, 361);
plot(rightAxes, dryFriction*cos(circleAngles), dryFriction*sin(circleAngles), 'k-', 'LineWidth', 1, ...
	'DisplayName', sprintf('friction circle, %.1f', dryFriction));
plot(rightAxes, zeros(size(pointAngles)) - 0.08, pointLinear, '.', 'Color', linearColor, 'MarkerSize', 9, ...
	'DisplayName', 'linear (drawn just left)');
plot(rightAxes, zeros(sum(~isGreen),1), pointBrush(~isGreen), 'o', 'Color', brushColor, 'MarkerSize', 4, ...
	'DisplayName', 'brush');
plot(rightAxes, zeros(sum(isGreen),1), pointBrush(isGreen), 'o', 'Color', greenPoint, 'MarkerFaceColor', greenPoint, ...
	'MarkerSize', 5, 'DisplayName', 'linear within 10%');
axis(rightAxes, 'equal');
xlim(rightAxes, [-1.3 1.3]); ylim(rightAxes, [-1.6 1.6]);
xlabel(rightAxes, 'F_x / F_z', 'Interpreter', 'tex');
ylabel(rightAxes, 'F_y / F_z', 'Interpreter', 'tex');
title(rightAxes, 'The same sweep on the friction circle', 'Interpreter', 'none', 'FontSize', 9);
legend(rightAxes, 'Location', 'southoutside', 'Interpreter', 'none', 'FontSize', 7);
set(rightAxes, 'InnerPosition', [plotBox(1)+leftWidth+gapWidth plotBox(2) rightWidth plotBox(4)]);
end % Ends fcn_INTERNAL_drawSideBySide

%% fcn_INTERNAL_drawAnchors
function fcn_INTERNAL_drawAnchors(demoAxes, sceneData, stepIndex)
% The anchors panel (Q312 A), 1x3: lateral, longitudinal, moment, per
% newton of load. Step 1: the anchors alone, each with its physical
% meaning; from step 2, the library models, one more per step.
[~, plotAxes] = fcn_INTERNAL_makeColumns(demoAxes, false);
tireFront = sceneData.TireFront;
mu = sceneData.AnchorFriction;
peak = tireFront.PeakOverSliding*mu;
lateralAxes = plotAxes(1); longitudinalAxes = plotAxes(2); momentAxes = plotAxes(3);
peakGray = [0.60 0.60 0.60];      % as in the friction circle and the whole-range panel
slidingGray = [0.35 0.35 0.35];
labelSize = 7;

% The models (from step 2), behind the anchors
modelColors = lines(numel(sceneData.LibraryModels));
modelLines = gobjects(1, 0);
for ith_model = 1:(stepIndex - 1)
	theseCurves = sceneData.LibraryCurves{ith_model};
	plot(lateralAxes, sceneData.SlipAngles, theseCurves.Lat, 'LineWidth', 2, 'Color', modelColors(ith_model,:));
	modelLines(end+1) = plot(longitudinalAxes, 100*sceneData.SlipRatios, theseCurves.Lon, 'LineWidth', 2, ...
		'Color', modelColors(ith_model,:), 'DisplayName', sceneData.LibraryModels{ith_model}); %#ok<AGROW>
	plot(momentAxes, sceneData.SlipAngles, theseCurves.Mom, 'LineWidth', 2, 'Color', modelColors(ith_model,:));
end

% Lateral: slope, peak (and where), sliding
yline(lateralAxes, [peak -peak], '-', 'Color', peakGray, 'HandleVisibility', 'off');
yline(lateralAxes, [mu -mu], '-', 'Color', slidingGray, 'HandleVisibility', 'off');
plot(lateralAxes, [-0.06 0.06], -tireFront.CorneringCoefficient*[-0.06 0.06], 'k-', 'LineWidth', 3, 'HandleVisibility', 'off');
plot(lateralAxes, tireFront.SlipAngleAtPeak*[-1 1], peak*[1 -1], 'kx', 'MarkerSize', 11, 'LineWidth', 2.5);
text(lateralAxes, 0.07, 0.40, {'slope: cornering', sprintf('stiffness, %.1f per rad', tireFront.CorneringCoefficient)}, 'FontSize', labelSize);
text(lateralAxes, 0.05, -1.10, {sprintf('peak %.2f (1.15 x sliding)', peak), sprintf('at %.2f rad: the most grip', tireFront.SlipAngleAtPeak)}, 'FontSize', labelSize);
text(lateralAxes, -0.39, mu - 0.13, sprintf('sliding: %.2f, the patch slides', mu), 'FontSize', labelSize);

% Longitudinal: slope, peak (and where), sliding
yline(longitudinalAxes, [peak -peak], '-', 'Color', peakGray, 'HandleVisibility', 'off');
yline(longitudinalAxes, [mu -mu], '-', 'Color', slidingGray, 'HandleVisibility', 'off');
plot(longitudinalAxes, 100*[-0.03 0.03], tireFront.LongitudinalStiffnessCoefficient*[-0.03 0.03], 'k-', 'LineWidth', 3);
anchorMarker = plot(longitudinalAxes, 100*tireFront.SlipRatioAtPeak*[-1 1], peak*[-1 1], 'kx', 'MarkerSize', 11, 'LineWidth', 2.5, ...
	'DisplayName', 'anchors (targets)');
text(longitudinalAxes, -29, 0.40, {'slope: braking', sprintf('stiffness, %.1f', tireFront.LongitudinalStiffnessCoefficient)}, 'FontSize', labelSize);
text(longitudinalAxes, 2, 1.10, {sprintf('peak %.2f at', peak), sprintf('%.0f%% slip', 100*tireFront.SlipRatioAtPeak)}, 'FontSize', labelSize);
text(longitudinalAxes, -29, mu - 0.13, sprintf('sliding: %.2f', mu), 'FontSize', labelSize);

% Moment: slope (the trail), zero crossing, and where it peaks
momentPeakAngle = 0.25*tireFront.MomentZeroCrossing;   % anchor 12 (D217)
trailSlope = tireFront.PneumaticTrail*tireFront.CorneringCoefficient/sceneData.PatchLength;
xline(momentAxes, momentPeakAngle*[-1 1], '-', 'Color', peakGray, 'HandleVisibility', 'off');
plot(momentAxes, [-0.04 0.04], trailSlope*[-0.04 0.04], 'k-', 'LineWidth', 3);
plot(momentAxes, tireFront.MomentZeroCrossing*[-1 1], [0 0], 'kx', 'MarkerSize', 11, 'LineWidth', 2.5);
text(momentAxes, -0.39, 0.12, {'slope: pneumatic', sprintf('trail, %.0f mm', 1000*tireFront.PneumaticTrail)}, 'FontSize', labelSize);
text(momentAxes, 0.09, -0.05, {'back to zero:', sprintf('patch slides, %.2f rad', tireFront.MomentZeroCrossing)}, 'FontSize', labelSize);
text(momentAxes, 0.05, 0.135, {'peak at a quarter', 'of the zero (gray lines)'}, 'FontSize', labelSize);

% The legend sits in the longitudinal plot's empty lower right. The anchors
% stay first; each step's model is added at the bottom
legend(longitudinalAxes, [anchorMarker modelLines], 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 7);
fcn_INTERNAL_labelColumns(plotAxes, sceneData, {[-1.3 1.3], [-1.3 1.3], [-0.16 0.16]}, ...
	{'Lateral', 'Longitudinal', 'Aligning moment'});
end % Ends fcn_INTERNAL_drawAnchors

%% fcn_INTERNAL_drawWideLongitudinal
function fcn_INTERNAL_drawWideLongitudinal(demoAxes, sceneData)
% The longitudinal force alone, every library model, over the whole slip
% range in its usual form, -100% (locked) to +100% (Sean, 2026-12-21 4:36
% PM): the zoomed panels keep +-30% so the anchors stay readable; here the
% large-slip force shows, set by the sliding friction alone
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
wideAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', 'InnerPosition', plotBox);
hold(wideAxes, 'on'); grid(wideAxes, 'on'); box(wideAxes, 'on');
tireFront = sceneData.TireFront;
mu = sceneData.AnchorFriction;
peak = tireFront.PeakOverSliding*mu;
yline(wideAxes, [peak -peak], '-', 'Color', [0.60 0.60 0.60], 'HandleVisibility', 'off');
yline(wideAxes, [mu -mu], '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');
modelColors = lines(numel(sceneData.LibraryModels));
modelLines = gobjects(1, numel(sceneData.LibraryModels));
for ith_model = 1:numel(sceneData.LibraryModels)
	modelLines(ith_model) = plot(wideAxes, 100*sceneData.WideSlipRatios, sceneData.LibraryWideLongitudinal(:, ith_model), 'LineWidth', 2, ...
		'Color', modelColors(ith_model,:), 'DisplayName', sceneData.LibraryModels{ith_model});
end
anchorMarker = plot(wideAxes, 100*tireFront.SlipRatioAtPeak*[-1 1], peak*[-1 1], 'kx', 'MarkerSize', 11, 'LineWidth', 2.5, ...
	'DisplayName', 'peak anchors');
text(wideAxes, 40, mu - 0.09, sprintf('sliding: %.2f (dark gray)', mu), 'FontSize', 8);
text(wideAxes, 40, peak + 0.09, sprintf('peak: %.2f (light gray)', peak), 'FontSize', 8);
xline(wideAxes, 0, 'k-', 'HandleVisibility', 'off'); yline(wideAxes, 0, 'k-', 'HandleVisibility', 'off');
xlim(wideAxes, [-100 100]);
ylim(wideAxes, [-1.3 1.3]);
xlabel(wideAxes, 'Slip [%]  (-100: locked wheel; braking < 0 < traction)', 'Interpreter', 'none');
ylabel(wideAxes, 'F_x / F_z', 'Interpreter', 'tex');
title(wideAxes, 'Normalized longitudinal force over the whole slip range', 'Interpreter', 'none');
legend(wideAxes, [anchorMarker modelLines], 'Location', 'southeast', 'Interpreter', 'none', 'FontSize', 8);
end % Ends fcn_INTERNAL_drawWideLongitudinal

%% fcn_INTERNAL_drawSummary
function fcn_INTERNAL_drawSummary(demoAxes, sceneData)
% The summary (Sean, 2026-12-21 4:52 PM): every library model's lateral
% force, longitudinal force and aligning moment together, 1x3, per newton
% of load, without the anchors, so the models are compared on their own
[~, plotAxes] = fcn_INTERNAL_makeColumns(demoAxes, false);
modelColors = lines(numel(sceneData.LibraryModels));
for ith_model = 1:numel(sceneData.LibraryModels)
	theseCurves = sceneData.LibraryCurves{ith_model};
	plot(plotAxes(1), sceneData.SlipAngles, theseCurves.Lat, 'LineWidth', 2, 'Color', modelColors(ith_model,:), ...
		'DisplayName', sceneData.LibraryModels{ith_model});
	plot(plotAxes(2), 100*sceneData.SlipRatios, theseCurves.Lon, 'LineWidth', 2, 'Color', modelColors(ith_model,:));
	plot(plotAxes(3), sceneData.SlipAngles, theseCurves.Mom, 'LineWidth', 2, 'Color', modelColors(ith_model,:));
end
legend(plotAxes(1), 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 7);
fcn_INTERNAL_labelColumns(plotAxes, sceneData, {[-1.3 1.3], [-1.3 1.3], [-0.16 0.16]});
end % Ends fcn_INTERNAL_drawSummary

