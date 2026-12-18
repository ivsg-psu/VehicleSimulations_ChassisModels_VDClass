%% script_demo_VD_tires
% Demo: the tire models side by side. The same slip angles and the same
% load go into the LINEAR tire (st2dof) and the BRUSH tire (st5dof,
% dt7dof); then braking while turning on the friction circle; then where
% the linear tire stops being right; then the five tire models of the tire
% library (fcn_VD_tireModel), every one held to the same physics anchors
% (D197: what differs between them is modeling error), their aligning
% moments, and the load rule.
%
% Everything is for the Prius's FRONT AXLE (both front tires together),
% at its static load: the single-track models treat an axle as one tire.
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
%
% This script was written on 2026_12_06 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: demo script v2.0 (2026-12-16)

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

% TO-DO:
%
% (none)


%% Settings for this demo (EDIT HERE)
slipAnglesDegrees = (-20:0.1:20)';     % the sweep of slip angles (wide enough for dry road to level off)
frictionCoefficients = [1.0 0.5];      % dry, then wet, for the brush tire
combinedSlipAngleDegrees = 4;          % slip angle held while braking
wheelSlips = (0:-0.005:-0.3)';         % braking wheel slip, 0 to 30 percent
anchorSlipAngles = (-0.4:0.002:0.4)';  % rad, for the tire library panels (one front tire)
anchorFriction = 0.75;                 % the anchors' sliding friction (D198)
secondsPerStep = 3;                    % how long each step shows while playing

%% Check that this repo is set up
% Demo scripts use the repo's functions, so the path must be set first.
if ~exist('fcn_VD_st5dofTireForcesBrush','file') || ~exist('fcn_VD_demoPanels','file') || ~exist('fcn_VD_tireModel','file')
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
% The vehicle: the Prius every demo uses
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
vehicleBrush = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);   % st5dof: per axle
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;   % [front; rear], N
frontAxleLoad = axleLoads(1);
frontCorneringStiffness = vehicleBrush.Ca(1);   % N/rad, both front tires

% 1. The linear tire (st2dof): force grows with slip angle, without end
numberOfAngles = numel(slipAnglesDegrees);
linearForces = zeros(numberOfAngles, 1);
for ith_angle = 1:numberOfAngles
	slipRadians = slipAnglesDegrees(ith_angle)*pi/180;
	axleForces = fcn_VD_st2dofTireForcesLinear([slipRadians slipRadians], vehicleParameters, -1);
	linearForces(ith_angle) = axleForces(1);
end
linearForceAtMax = abs(linearForces(end));

% 2. The brush tire (st5dof, dt7dof): the same slope, then it saturates
numberOfFrictions = numel(frictionCoefficients);
brushForces = zeros(numberOfAngles, numberOfFrictions);
saturationAnglesDegrees = zeros(1, numberOfFrictions);
for ith_friction = 1:numberOfFrictions
	mu = frictionCoefficients(ith_friction);
	for ith_angle = 1:numberOfAngles
		slipRadians = slipAnglesDegrees(ith_angle)*pi/180;
		tireForces = fcn_VD_st5dofTireForcesBrush([slipRadians; slipRadians], [0; 0], axleLoads, ...
			[mu; mu], vehicleBrush);
		brushForces(ith_angle, ith_friction) = tireForces(1, 2);
	end
	% The whole contact patch slides once tan(slip angle) = 3 mu Fz / Ca
	saturationAnglesDegrees(ith_friction) = atan(3*mu*frontAxleLoad/frontCorneringStiffness)*180/pi;
end
peakBrushForces = max(abs(brushForces), [], 1);

% 3. Braking while turning: the friction circle
combinedSlipRadians = combinedSlipAngleDegrees*pi/180;
numberOfSlips = numel(wheelSlips);
combinedForces = zeros(numberOfSlips, 2);   % [longitudinal lateral], front axle, friction 1
for ith_slip = 1:numberOfSlips
	tireForces = fcn_VD_st5dofTireForcesBrush([combinedSlipRadians; combinedSlipRadians], ...
		wheelSlips(ith_slip)*[1; 1], axleLoads, frictionCoefficients(1)*[1; 1], vehicleBrush);
	combinedForces(ith_slip, :) = tireForces(1, :);
end
lateralKeptPercent = 100*combinedForces(end,2)/combinedForces(1,2);

% 4. Where the linear tire stops being right: the first slip angle
% (positive side) where the brush force, on dry road, is 10 percent below
% the linear force
positiveAngles = slipAnglesDegrees > 0;
forceRatio = abs(brushForces(positiveAngles, 1))./abs(linearForces(positiveAngles));
positiveAngleList = slipAnglesDegrees(positiveAngles);
tenPercentAngleDegrees = positiveAngleList(find(forceRatio < 0.9, 1));

% 5. The tire library: the five models of fcn_VD_tireModel, ONE front
% tire (half the axle) at its static load, every model given the same
% anchors (vehicleParameters.TireFront; D198): its slope, peak (1.15 x
% sliding) at 0.16 rad, sliding friction, trail. What still differs
% between the curves is the models' form (D197).
tireFront = vehicleParameters.TireFront;
tireLoad = frontAxleLoad/2;
libraryModels = fcn_VD_tireModel('list');
patchLength = 6*tireFront.PneumaticTrail;   % the brush tire's patch with that trail (a/3 = t)
numberOfAnchorAngles = numel(anchorSlipAngles);
libraryFyOverFz = zeros(numberOfAnchorAngles, numel(libraryModels));
libraryMzOverFzLp = zeros(numberOfAnchorAngles, numel(libraryModels));
libraryPeaks = zeros(numel(libraryModels), 2);   % [largest |Fy|/Fz, slip angle there]
for ith_model = 1:numel(libraryModels)
	tireForces = fcn_VD_tireModel(libraryModels{ith_model}, [anchorSlipAngles zeros(numberOfAnchorAngles, 1)], ...
		tireLoad*ones(numberOfAnchorAngles, 1), anchorFriction, tireFront, FigNum=-1);
	libraryFyOverFz(:, ith_model) = tireForces(:,2)/tireLoad;
	libraryMzOverFzLp(:, ith_model) = tireForces(:,3)/(tireLoad*patchLength);
	positiveSide = anchorSlipAngles > 0;
	[largestForce, largestIndex] = max(-libraryFyOverFz(positiveSide, ith_model));
	positiveAnchorAngles = anchorSlipAngles(positiveSide);
	libraryPeaks(ith_model, :) = [largestForce positiveAnchorAngles(largestIndex)];
end

% 6. The load rule: the simple Magic Formula at half, static and rated
% load: per newton of load, the curve is the same below the static load
% and shallower above it (C_alpha/Fz falls to 0.8 at the rated load)
ruleLoads = [tireLoad/2; tireLoad; tireFront.RatedLoad];
ruleFyOverFz = zeros(numberOfAnchorAngles, numel(ruleLoads));
for ith_load = 1:numel(ruleLoads)
	tireForces = fcn_VD_tireModel('magicFormula', [anchorSlipAngles zeros(numberOfAnchorAngles, 1)], ...
		ruleLoads(ith_load)*ones(numberOfAnchorAngles, 1), anchorFriction, tireFront, FigNum=-1);
	ruleFyOverFz(:, ith_load) = tireForces(:,2)/ruleLoads(ith_load);
end
ruleCoefficients = fcn_VD_tireLoadSensitivity(tireFront.CorneringCoefficient, ruleLoads, tireFront.LoadSensitivityStart, ...
	tireFront.RatedLoad, tireFront.RatedLoadFraction, FigNum=-1);

% What the drawing function needs, in one structure
sceneData.SlipAnglesDegrees = slipAnglesDegrees;
sceneData.LinearForces = linearForces;
sceneData.BrushForces = brushForces;
sceneData.FrictionCoefficients = frictionCoefficients;
sceneData.SaturationAnglesDegrees = saturationAnglesDegrees;
sceneData.FrontAxleLoad = frontAxleLoad;
sceneData.CombinedForces = combinedForces;
sceneData.CombinedSlipAngleDegrees = combinedSlipAngleDegrees;
sceneData.WheelSlips = wheelSlips;
sceneData.TenPercentAngleDegrees = tenPercentAngleDegrees;
sceneData.AnchorSlipAngles = anchorSlipAngles;
sceneData.LibraryModels = libraryModels;
sceneData.LibraryFyOverFz = libraryFyOverFz;
sceneData.LibraryMzOverFzLp = libraryMzOverFzLp;
sceneData.TireFront = tireFront;
sceneData.AnchorFriction = anchorFriction;
sceneData.PatchLength = patchLength;
sceneData.RuleLoads = ruleLoads;
sceneData.RuleFyOverFz = ruleFyOverFz;
sceneData.RuleCoefficients = ruleCoefficients;

% One line per library model, for the steps of the library panel (what it
% meets and misses of the anchors; Documents/Documentation_VDClass_TireAnchors.md)
anchorPeak = tireFront.PeakOverSliding*anchorFriction;
libraryNotes = dictionary( ...
	["linear", "saturatedLinear", "dugoff", "magicFormula", "brush"], [ ...
	"no friction limit", ...
	"peak early, never slides", ...
	"peak low and late", ...
	"meets every target", ...
	"peak = sliding, reached late"]);
libraryStepLines = cell(numel(libraryModels), 1);
for ith_model = 1:numel(libraryModels)
	libraryStepLines{ith_model} = sprintf('%s: largest force %.2f Fz at %.3f rad: %s.', ...
		libraryModels{ith_model}, libraryPeaks(ith_model,1), libraryPeaks(ith_model,2), libraryNotes(string(libraryModels{ith_model})));
end
sceneData.LibraryStepLines = libraryStepLines;

%% The panels: one per step of the story
% Each panel's drawing function draws the whole scene up to that panel
% (its "stage"), from scratch, so any panel can be shown again.
drawStage = @(stage) @(demoAxes, stepIndex) fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex);
panels = [ ...
	fcn_INTERNAL_makePanel({'Goal: where does the simple linear tire stop being right? The same slips go into the linear tire (st2dof) and the brush tire (st5dof, dt7dof).'}, ...
	1, secondsPerStep, drawStage(1)); ...
	fcn_INTERNAL_makePanel({sprintf(['Setup: the Prius''s front axle (both front tires as one): load %.1f kN, cornering stiffness ' ...
	'%.0f kN/rad (%.2f kN per degree). Left: lateral force against slip angle; right: braking while turning.'], ...
	frontAxleLoad/1000, frontCorneringStiffness/1000, frontCorneringStiffness/1000*pi/180)}, ...
	1, secondsPerStep, drawStage(2)); ...
	fcn_INTERNAL_makePanel({sprintf(['1. Linear (st2dof, fcn_VD_st2dofTireForcesLinear): force = -(cornering stiffness) x (slip angle). At %.3f rad (%g deg) it gives %.1f kN, ' ...
	'%.1f times the axle''s load: no road can push that hard.'], slipAnglesDegrees(end)*pi/180, slipAnglesDegrees(end), ...
	linearForceAtMax/1000, linearForceAtMax/frontAxleLoad)}, ...
	1, secondsPerStep, drawStage(3)); ...
	fcn_INTERNAL_makePanel({'2. Brush (st5dof, dt7dof, fcn_VD_st5dofTireForcesBrush): the same slope at small angles, then it levels off at friction x load.'}, ...
	numberOfFrictions, secondsPerStep, drawStage(4)); ...
	fcn_INTERNAL_makePanel({sprintf(['3. Braking at %.3f rad (%g deg) slip angle (right): as the wheels slip 0 to %.0f%%, braking force grows ' ...
	'to %.1f kN and the lateral force, %.1f kN unbraked, ends at %.1f kN (%.0f%% kept). The total stays inside the circle.'], ...
	combinedSlipAngleDegrees*pi/180, combinedSlipAngleDegrees, 100*abs(wheelSlips(end)), abs(combinedForces(end,1))/1000, ...
	abs(combinedForces(1,2))/1000, abs(combinedForces(end,2))/1000, lateralKeptPercent)}, ...
	1, secondsPerStep, drawStage(5)); ...
	fcn_INTERNAL_makePanel({sprintf(['4. The linear tire is within 10%% of the brush tire (dry) only below %.3f rad (%.1f deg, shaded): ' ...
	'fine for gentle driving, wrong near the limit.'], tenPercentAngleDegrees*pi/180, tenPercentAngleDegrees)}, ...
	1, secondsPerStep, drawStage(6)); ...
	fcn_INTERNAL_makePanel({sprintf(['5. The tire library (fcn_VD_tireModel): five models, one front tire (%.1f kN, friction %.2f), ' ...
	'all given the same anchors (black: slope, peak %.2f at %.2f rad). What still differs is their form.'], ...
	tireLoad/1000, anchorFriction, anchorPeak, tireFront.SlipAngleAtPeak)}, ...
	numel(libraryModels), secondsPerStep, drawStage(7)); ...
	fcn_INTERNAL_makePanel({sprintf(['6. Aligning moment (right): the same trail %.3f m at small slip for all five; it should come back ' ...
	'through zero at %.2f rad (black x). Only the Magic Formula does it on time; the brush tire''s comes back late; ' ...
	'linear, saturated linear and Dugoff keep the trail fixed, so theirs never comes back (D203).'], ...
	tireFront.PneumaticTrail, tireFront.MomentZeroCrossing)}, ...
	1, secondsPerStep, drawStage(8)); ...
	fcn_INTERNAL_makePanel({sprintf(['7. Load (right): the Magic Formula at %.1f, %.1f and %.1f kN, force per newton of load. ' ...
	'Up to the static load the slope per newton stays %.1f per rad; at the rated load it falls to %.2f (0.8 of it): ' ...
	'a heavier tire grips less per newton.'], ruleLoads/1000, ruleCoefficients(1), ruleCoefficients(3))}, ...
	1, secondsPerStep, drawStage(9)); ...
	fcn_INTERNAL_makePanel({sprintf(['Summary: the linear tire is right only below about %.3f rad (%.1f deg, dry). Near the limit, ' ...
	'on a slippery road or braking while turning, use st5dof or dt7dof.'], ...
	tenPercentAngleDegrees*pi/180, tenPercentAngleDegrees); ...
	'Given the same anchors, the five models still differ: that is modeling error.'}, ...
	1, secondsPerStep, drawStage(10))];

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

%% fcn_INTERNAL_drawScene
function stepLines = fcn_INTERNAL_drawScene(demoAxes, sceneData, stage, stepIndex)
% Draws the scene up to a stage (1 the goal, 2 the setup, 3 the linear
% tire, 4 the brush tire, one friction per step, 5 braking on the friction
% circle, 6 the range where the linear tire is right) into two tiles that
% take the place of demoAxes: force against slip angle on the left, the
% friction circle on the right. Stages 7 to 10 are the tire library
% (fcn_INTERNAL_drawLibrary).
stepLines = {};
[forceAxes, circleAxes] = fcn_INTERNAL_makeTiles(demoAxes);
if stage >= 7
	stepLines = fcn_INTERNAL_drawLibrary(forceAxes, circleAxes, sceneData, stage, stepIndex);
	return
end
frontAxleLoad = sceneData.FrontAxleLoad;
slipAngles = sceneData.SlipAnglesDegrees*pi/180;   % rad, degrees on top (card #44, D187)
forceLimit = 1.6*frontAxleLoad/1000;
xlabel(forceAxes, 'Slip angle [rad]'); ylabel(forceAxes, 'Lateral force, front axle [kN]');
title(forceAxes, 'Lateral force against slip angle', 'Interpreter', 'none');
xlim(forceAxes, slipAngles([1 end])');
ylim(forceAxes, forceLimit*[-1 1]);
frictionLimit = sceneData.FrictionCoefficients(1)*frontAxleLoad/1000;
xlabel(circleAxes, 'Longitudinal force [kN]'); ylabel(circleAxes, 'Lateral force [kN]');
title(circleAxes, sprintf('Braking at %.3f rad (%g deg) slip angle', sceneData.CombinedSlipAngleDegrees*pi/180, sceneData.CombinedSlipAngleDegrees), 'Interpreter', 'none');
axis(circleAxes, 'equal');
xlim(circleAxes, 1.15*frictionLimit*[-1 1]);
ylim(circleAxes, 1.15*frictionLimit*[-1 1]);

% Stage 6: the range where the linear tire is within 10 percent (behind
% the curves, so drawn first)
if stage >= 6
	tenPercentAngle = sceneData.TenPercentAngleDegrees*pi/180;   % rad
	fill(forceAxes, tenPercentAngle*[-1 1 1 -1], forceLimit*[-1 -1 1 1], [0.85 0.95 0.85], 'EdgeColor', 'none', ...
		'DisplayName', sprintf('Linear within 10%%: < %.3f rad (%.1f deg)', tenPercentAngle, tenPercentAngle*180/pi));
	xline(forceAxes, tenPercentAngle*[-1 1], ':', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
if stage >= 3
	plot(forceAxes, slipAngles, sceneData.LinearForces/1000, 'k--', 'LineWidth', 1.5, ...
		'DisplayName', 'Linear (st2dof)');
end
if stage >= 4
	if 4 == stage
		numFrictionsShown = stepIndex;
	else
		numFrictionsShown = numel(sceneData.FrictionCoefficients);
	end
	frictionColors = {[0 0.45 0.74], [0.47 0.67 0.19]};
	for ith_friction = 1:numFrictionsShown
		plot(forceAxes, slipAngles, sceneData.BrushForces(:, ith_friction)/1000, 'LineWidth', 2, ...
			'Color', frictionColors{ith_friction}, ...
			'DisplayName', sprintf('Brush, friction %.1f', sceneData.FrictionCoefficients(ith_friction)));
	end
	if 4 == stage
		% The whole contact patch slides once tan(slip angle) = 3 mu Fz / Ca
		mu = sceneData.FrictionCoefficients(stepIndex);
		peakForce = max(abs(sceneData.BrushForces(:, stepIndex)));
		stepLines = {sprintf('Friction %.1f: it levels off at %.1f kN (friction x load), reached from about %.3f rad (%.1f deg).', ...
			mu, peakForce/1000, sceneData.SaturationAnglesDegrees(stepIndex)*pi/180, sceneData.SaturationAnglesDegrees(stepIndex))};
		if mu < 1
			stepLines{end+1} = 'On the wet road the curve bends away from the straight line much sooner.';
		end
	end
end
if stage >= 3
	% Lower left is empty: at negative slip angles the force is positive
	% (ISO signs), so no curve is hidden (W093)
	legend(forceAxes, 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 8);
end

% Stage 5: braking while turning, on the friction circle
if stage >= 5
	combinedForces = sceneData.CombinedForces;
	circleAngles = linspace(0, 2*pi, 181)';
	plot(circleAxes, frictionLimit*cos(circleAngles), frictionLimit*sin(circleAngles), 'k:', ...
		'LineWidth', 1, 'DisplayName', sprintf('Friction circle: %.1f x load', sceneData.FrictionCoefficients(1)));
	plot(circleAxes, combinedForces(:,1)/1000, combinedForces(:,2)/1000, 'LineWidth', 2, 'Color', [0 0.45 0.74], ...
		'DisplayName', sprintf('Wheel slip 0 to %.0f%%', 100*abs(sceneData.WheelSlips(end))));
	plot(circleAxes, combinedForces(1,1)/1000, combinedForces(1,2)/1000, 'o', 'MarkerSize', 7, ...
		'Color', [0.85 0.33 0.10], 'MarkerFaceColor', [0.85 0.33 0.10], 'DisplayName', 'No braking');
	legend(circleAxes, 'Location', 'southoutside', 'Interpreter', 'none', 'FontSize', 8);
end
fcn_VD_plotAddDegreeAxis(forceAxes, Axis='x', FigNum=-1);
end % Ends fcn_INTERNAL_drawScene

%% fcn_INTERNAL_drawLibrary
function stepLines = fcn_INTERNAL_drawLibrary(forceAxes, momentAxes, sceneData, stage, stepIndex)
% The tire library panels, for ONE front tire, every curve per newton of
% load: left, lateral force Fy/Fz against slip angle for the five models
% (stage 7: one more model per step), with the anchors as black targets;
% right, the aligning moment Mz/(Fz Lp) (stages 7, 8, 10), with its
% targets from stage 8; or (stage 9) the load rule: the Magic Formula at
% three loads.
stepLines = {};
slipAngles = sceneData.AnchorSlipAngles;
tireFront = sceneData.TireFront;
peak = tireFront.PeakOverSliding*sceneData.AnchorFriction;
sliding = sceneData.AnchorFriction;
modelColors = lines(numel(sceneData.LibraryModels));
if stage == 7
	numberShown = stepIndex;
	stepLines = sceneData.LibraryStepLines(stepIndex);
else
	numberShown = numel(sceneData.LibraryModels);
end

% Left: lateral force per newton, with the targets
for limitValue = [peak sliding]
	yline(forceAxes, limitValue*[-1 1], ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
end
for ith_model = 1:numberShown
	plot(forceAxes, slipAngles, sceneData.LibraryFyOverFz(:, ith_model), 'LineWidth', 2, 'Color', modelColors(ith_model,:), ...
		'DisplayName', sceneData.LibraryModels{ith_model});
end
plot(forceAxes, tireFront.SlipAngleAtPeak*[1 -1], peak*[-1 1], 'kx', 'MarkerSize', 12, 'LineWidth', 2.5, ...
	'DisplayName', 'anchors (targets)');
slopeAngles = [-0.06 0.06];
plot(forceAxes, slopeAngles, -tireFront.CorneringCoefficient*slopeAngles, 'k:', 'LineWidth', 2.5, 'HandleVisibility', 'off');
xlim(forceAxes, slipAngles([1 end])');
ylim(forceAxes, 1.6*peak*[-1 1]);
xlabel(forceAxes, 'Slip angle [rad]');
ylabel(forceAxes, 'F_y / F_z');
title(forceAxes, sprintf('Lateral force, one front tire (gray: peak %.2f, sliding %.2f)', peak, sliding), 'Interpreter', 'tex');
legend(forceAxes, 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 8);
fcn_VD_plotAddDegreeAxis(forceAxes, Axis='x', FigNum=-1);

if stage == 9
	% Right: the load rule, the Magic Formula at three loads
	ruleStyles = {'--', '-', ':'};
	for ith_load = 1:numel(sceneData.RuleLoads)
		plot(momentAxes, slipAngles, sceneData.RuleFyOverFz(:, ith_load), ruleStyles{ith_load}, 'LineWidth', 2, ...
			'Color', [0.49 0.18 0.56], 'DisplayName', sprintf('%.1f kN: %.2f per rad', sceneData.RuleLoads(ith_load)/1000, ...
			sceneData.RuleCoefficients(ith_load)));
	end
	xlim(momentAxes, [-0.15 0.15]);
	ylim(momentAxes, 1.2*peak*[-1 1]);
	xlabel(momentAxes, 'Slip angle [rad]');
	ylabel(momentAxes, 'F_y / F_z');
	title(momentAxes, 'Magic Formula at three loads', 'Interpreter', 'none');
	legend(momentAxes, 'Location', 'southwest', 'Interpreter', 'none', 'FontSize', 8);
else
	% Right: the aligning moment per newton and per patch length
	for ith_model = 1:numberShown
		plot(momentAxes, slipAngles, sceneData.LibraryMzOverFzLp(:, ith_model), 'LineWidth', 2, 'Color', modelColors(ith_model,:), ...
			'HandleVisibility', 'off');
	end
	if stage >= 8
		plot(momentAxes, tireFront.MomentZeroCrossing*[-1 1], [0 0], 'kx', 'MarkerSize', 12, 'LineWidth', 2.5, 'HandleVisibility', 'off');
		trailSlope = tireFront.PneumaticTrail*tireFront.CorneringCoefficient/sceneData.PatchLength;
		plot(momentAxes, [-0.04 0.04], trailSlope*[-0.04 0.04], 'k:', 'LineWidth', 2.5, 'HandleVisibility', 'off');
	end
	xlim(momentAxes, slipAngles([1 end])');
	ylim(momentAxes, 0.16*[-1 1]);
	xlabel(momentAxes, 'Slip angle [rad]');
	ylabel(momentAxes, 'M_z / (F_z L_p)');
	title(momentAxes, sprintf('Aligning moment (L_p = %.2f m)', sceneData.PatchLength), 'Interpreter', 'tex');
end
yline(momentAxes, 0, 'k-', 'HandleVisibility', 'off');
fcn_VD_plotAddDegreeAxis(momentAxes, Axis='x', FigNum=-1);
end % Ends fcn_INTERNAL_drawLibrary

%% fcn_INTERNAL_makeTiles
function [forceAxes, circleAxes] = fcn_INTERNAL_makeTiles(demoAxes)
% Two tiles in the place of the navigator's axes: force against slip
% angle on the left (wider), the friction circle on the right. The
% navigator deletes every axes tagged 'demoPanels_tile' before the next
% step, and shows its own axes again (fcn_VD_demoPanels, DrawFcn).
demoFigure = ancestor(demoAxes, 'figure');
set(demoAxes, 'Units', 'normalized');
plotBox = get(demoAxes, 'InnerPosition');
set(demoAxes, 'Visible', 'off');
gapWidth = 0.09;
leftWidth = 0.58*(plotBox(3) - gapWidth);
rightWidth = plotBox(3) - gapWidth - leftWidth;
forceAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1) plotBox(2) leftWidth plotBox(4)]);
circleAxes = axes(demoFigure, 'Units', 'normalized', 'Tag', 'demoPanels_tile', ...
	'InnerPosition', [plotBox(1)+leftWidth+gapWidth plotBox(2) rightWidth plotBox(4)]);
hold(forceAxes, 'on'); grid(forceAxes, 'on');
hold(circleAxes, 'on'); grid(circleAxes, 'on');
end % Ends fcn_INTERNAL_makeTiles
