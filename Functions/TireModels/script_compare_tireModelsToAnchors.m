% script_compare_tireModelsToAnchors.m
% Every tire model in VDClass, fitted to the same physics anchors (D197,
% D198), drawn on the template plot (fcn_VD_plotTireCurves) at three loads
% of the front tire, with the anchors drawn as targets; and the table of
% which anchors each model meets. Makes the figures of
% Documents/Documentation_VDClass_TireAnchors.md (saved to Images/ when
% flag_save_images is 1) and prints the tables in Markdown.
%
% Run from the repo root (the data is loaded as Data/...).
%
% The anchors drawn (black): x at the peaks (lateral: +/-0.16 rad;
% longitudinal: slip ratio -0.12 braking and +0.12 traction) and at the
% aligning moment's zero crossings (+/-0.298 rad); short thick lines
% through zero with the anchor slopes (cornering stiffness, longitudinal
% stiffness, pneumatic trail x cornering stiffness); thin gray vertical
% lines where the aligning moment should peak (+/-0.0745 rad, D217, D255). The
% gray lines are the peak (light) and sliding (dark) friction.

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * First write (card #2, D197, D198)
%   % * Sean's grid (D201): the plots show his six models; the grid
%   %   table (fit / check / na per model and anchor, with each cell's
%   %   result); the brush tire against steady-state LuGre (D199)
%   % * Sean's final scope (D203): his five models only; saturated
%   %   linear's anchor 10 not applicable, Dugoff's a check; the fitted
%   %   1989 overlay and the LuGre figure taken out (the LuGre figure in
%   %   Images/ was made by commit be0815c's version of this script)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * Follows the anchors of D209: cornering coefficients from the
%   %   file (8 and 11), rated load 5690 N, peak at 0.16 rad
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * D217: a 12th anchor, where the aligning moment peaks (a 13th
%   %   measured row and column; drawn as dotted lines on the moment
%   %   panel); the longitudinal coefficient per axle
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * Anchor 6 (the peak force): a check for Dugoff, which now has the
%   %   sliding friction alone (D245); a fit for the brush tire (D247)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * Moment zero crossing 0.298 rad, was 0.16 (D255): header only
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_tireModelsToAnchors
%   % * Solid lines only, told apart by color and width (L037, W147)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Move to Functions/ComparisonScripts with the other comparison scripts
%   % if Sean prefers (written here to stay inside the tire folder)

%% Settings
flag_save_images = 1;   % 1: write the PNGs into Images/ (only when their pixels change)
imageFolder = fullfile(pwd, 'Images');

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
g = 9.81;
staticFront = vehicleParameters.Mass*g*vehicleParameters.DistancesCGFromRearAxle/vehicleParameters.DistancesWheelbase/2;
staticRear = vehicleParameters.Mass*g*(vehicleParameters.DistancesWheelbase - vehicleParameters.DistancesCGFromRearAxle)/vehicleParameters.DistancesWheelbase/2;
ratedLoad = 5690;   % load index 89, from the sidewall (D209)

% The front tire at half its static load, static, rated; the rear at static
loadCases = struct('Name', {"Front, half static load", "Front, static load", "Front, rated load", "Rear, static load"}, ...
	'Axle', {"front", "front", "front", "rear"}, ...
	'Load', {staticFront/2, staticFront, ratedLoad, staticRear}, ...
	'ImageName', {"TireAnchors_frontHalfLoad.png", "TireAnchors_frontStatic.png", "TireAnchors_frontRated.png", ""});

modelNames = fcn_VD_tireFromAnchors([], "list");
% The plots show Sean's five models (D203)
plotModels = modelNames;
lineStyles = dictionary(plotModels, ["-", "-", "-", "--", "-"]);

% Sean's grid (D201, with D203's changes): for each of his five models and
% each of the 11 anchors, f: the anchor sets the model's parameters;
% c: a test must find it met; na: not applicable
gridModels = modelNames;
% Anchor 12 (where Mz peaks, D217) follows anchor 10's codes: not
% applicable to the linear and saturated linear tires (no zero crossing
% either), a check for Dugoff and the brush, fitted by the Magic Formula
gridCodes = [ ...
	"c f f f na na na na f na c na"; ...   % linear
	"c f f f na f f f f na c na"; ...      % saturated linear (D203: fixed trail, 10 na)
	"c c f f f c c c f c c c"; ...         % Dugoff (D203: fixed trail, 10 a check; D245: sliding friction alone, 6 a check)
	"c f f f f f f f f f c f"; ...         % Magic Formula simple
	"c c c c f f c c c c c c"];            % brush (LuGre stand-in; D247: its static friction is fitted to 6)
gridAnchorNames = ["1 zero", "2 C&alpha;", "3 load sens.", "4 Cx", "5 sliding", "6 peak", ...
	"7 &alpha; at peak", "8 &kappa; at peak", "9 trail", "10 Mz zero", "11 steering trail", "12 Mz peak"];
% Which measured rows each anchor is judged on (fcn_VD_tireMeasureAnchors's
% order); anchor 3 is row 2 at the rated load
gridRows = {1, 2, 2, 3, [6 9], [4 7], 5, 8, 10, 11, 12, 13};

% Slips for measuring (zero, a tiny one for the slopes, then past the peaks)
measureAngles = [0; 1E-5; (0.0005:0.0005:1.2)'];
measureRatios = [0; -1E-5; (-0.0005:-0.0005:-0.99)'];
% Slips for drawing: both sides; traction slip ratios up to 4 (80 percent)
plotAngles = (-0.4:0.001:0.4)';
plotRatios = [(-0.99:0.005:-0.005)'; 0; (0.005:0.01:4)'];
plotSlipPercent = 100*plotRatios;
plotSlipPercent(plotRatios > 0) = 100*plotRatios(plotRatios > 0)./(1 + plotRatios(plotRatios > 0));

%% Measure every model at every load case
allResults = cell(numel(loadCases), numel(modelNames));
for ith_case = 1:numel(loadCases)
	anchor = fcn_VD_tireAnchors(vehicleParameters, loadCases(ith_case).Load, loadCases(ith_case).Axle);
	for ith_model = 1:numel(modelNames)
		curves = fcn_VD_tireFromAnchors(anchor, modelNames(ith_model), measureAngles, measureRatios);
		allResults{ith_case, ith_model} = fcn_VD_tireMeasureAnchors(anchor, curves);
	end
end

%% Print the tables, in Markdown
shortNames = ["Zero slip", "Ca/Fz [1/rad]", "Cx/Fz", "Fy peak/Fz", "alpha at Fy peak [rad]", ...
	"Fy sliding/Fz", "Fx peak/Fz", "kappa at Fx peak", "Fx sliding/Fz", "Trail [m]", "Mz zero [rad]", "Steering trail [m]", ...
	"alpha at Mz peak [rad]"];

% Sean's grid, each cell with its result: front tire at the static load
% (case 2), anchor 3 at the rated load (case 3)
fprintf(1, '\n#### Sean''s grid (D201), front tire, static load; anchor 3 at the rated load\n\n');
fprintf(1, '| Model | %s |\n', strjoin(gridAnchorNames, ' | '));
fprintf(1, '|---|%s\n', repmat('---|', 1, numel(gridAnchorNames)));
for ith_model = 1:numel(gridModels)
	modelIndex = find(modelNames == gridModels(ith_model));
	codes = split(gridCodes(ith_model));
	cells = strings(1, numel(codes));
	for ith_anchor = 1:numel(codes)
		if codes(ith_anchor) == "na"
			cells(ith_anchor) = "na";
			continue
		end
		caseIndex = 2 + (ith_anchor == 3);
		results = allResults{caseIndex, modelIndex};
		verdicts = [results(gridRows{ith_anchor}).Verdict];
		if all(verdicts == "meets")
			cells(ith_anchor) = codes(ith_anchor) + " ok";
		else
			cells(ith_anchor) = codes(ith_anchor) + " **" + strjoin(unique(verdicts(verdicts ~= "meets")), "/") + "**";
		end
	end
	fprintf(1, '| %s | %s |\n', gridModels(ith_model), strjoin(cells, ' | '));
end
for ith_case = 1:numel(loadCases)
	targets = [allResults{ith_case, 1}.Target];
	fprintf(1, '\n#### %s (Fz = %.0f N)\n\n', loadCases(ith_case).Name, loadCases(ith_case).Load);
	fprintf(1, '| Model | %s |\n', strjoin(shortNames, ' | '));
	fprintf(1, '|---|%s\n', repmat('---|', 1, numel(shortNames)));
	targetText = arrayfun(@(x) sprintf('%.4g', x), targets, 'UniformOutput', false);
	targetText{1} = '0';
	fprintf(1, '| **Anchor** | %s |\n', strjoin(string(targetText), ' | '));
	for ith_model = 1:numel(modelNames)
		results = allResults{ith_case, ith_model};
		cells = strings(1, numel(results));
		for ith_row = 1:numel(results)
			cells(ith_row) = fcn_INTERNAL_cell(results(ith_row), ith_row);
		end
		fprintf(1, '| %s | %s |\n', modelNames(ith_model), strjoin(cells, ' | '));
	end
end

%% The template plot at each front load, with the anchors as targets
for ith_case = 1:3
	anchor = fcn_VD_tireAnchors(vehicleParameters, loadCases(ith_case).Load, loadCases(ith_case).Axle);
	Fz = anchor.NormalForce;
	patchLength = 6*anchor.PneumaticTrail;   % the brush tire's patch with trail t (a/3 = t)
	tireCurves = struct('Name', {}, 'SlipAngle', {}, 'FyOverFz', {}, 'MzOverFzPatch', {}, ...
		'SlipPercent', {}, 'FxOverFz', {}, 'LineStyle', {});
	for ith_model = 1:numel(plotModels)
		curves = fcn_VD_tireFromAnchors(anchor, plotModels(ith_model), plotAngles, plotRatios);
		thisCurve.Name = char(plotModels(ith_model));
		thisCurve.SlipAngle = plotAngles;
		thisCurve.FyOverFz = curves.Fy/Fz;
		thisCurve.MzOverFzPatch = curves.Mz/(Fz*patchLength);
		thisCurve.SlipPercent = plotSlipPercent;
		thisCurve.FxOverFz = curves.Fx/Fz;
		if isempty(curves.Fx)
			thisCurve.SlipPercent = [];
		end
		thisCurve.LineStyle = char(lineStyles(plotModels(ith_model)));
		tireCurves(end+1) = thisCurve; %#ok<SAGROW>
	end

	figNum = 1000 + ith_case;
	figHandle = figure(figNum);
	set(figHandle, 'Units', 'inches', 'Position', [1 1 13 6]);
	plotHandles = fcn_VD_plotTireCurves(tireCurves, FrictionPeak=anchor.FrictionPeak, ...
		FrictionSliding=anchor.FrictionSliding, ...
		Title=sprintf('Every tire model fitted to the same anchors: %s, F_z = %.0f N (black: anchor targets)', ...
		loadCases(ith_case).Name, Fz), FigNum=figNum);
	fcn_INTERNAL_drawTargets(plotHandles, anchor, patchLength);
	mainAxes = [plotHandles.AxesLateral plotHandles.AxesLongitudinal plotHandles.AxesMoment];
	% Workaround: in this tiled layout the degree axes that
	% fcn_VD_plotTireCurves adds on top cannot be placed (MATLAB warns
	% "Unable to set 'Position' ... TiledChartLayout") and the moment
	% panel's lands on the lateral panel, over its title. Here they are
	% removed and the titles put back; the fix belongs in
	% fcn_VD_plotTireCurves / fcn_VD_plotAddDegreeAxis (reported, card #44)
	allAxes = findall(figHandle, 'Type', 'axes');
	delete(allAxes(~ismember(allAxes, mainAxes)));
	title(plotHandles.AxesLateral, 'Lateral (ISO: F_y = -C_\alpha \alpha near 0)');
	title(plotHandles.AxesLongitudinal, 'Longitudinal');
	title(plotHandles.AxesMoment, 'Aligning moment (ISO: sign of \alpha near 0)');
	set(mainAxes, 'FontSize', 10);
	xlim(plotHandles.AxesLateral, [-0.4 0.4]);
	xlim(plotHandles.AxesMoment, [-0.4 0.4]);
	% The linear tire's straight line leaves the view, as it does on the force panels
	ylim(plotHandles.AxesMoment, 0.16*[-1 1]);   % the fixed-trail plateaus (t x peak / Lp = 0.144) in view

	if flag_save_images
		fcn_INTERNAL_saveIfChanged(figHandle, fullfile(imageFolder, loadCases(ith_case).ImageName));
	end
end

%% Load sensitivity: the anchors' cornering coefficient against load
figNum = 1004;
figHandle = figure(figNum);
set(figHandle, 'Units', 'inches', 'Position', [1 1 6 4]);
fcn_VD_tireAnchors(vehicleParameters, [staticFront; ratedLoad; staticRear; ratedLoad], ...
	["front"; "front"; "rear"; "rear"], FigNum=figNum);
if flag_save_images
	fcn_INTERNAL_saveIfChanged(figHandle, fullfile(imageFolder, 'TireAnchors_loadSensitivity.png'));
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

%% fcn_INTERNAL_cell
function cellText = fcn_INTERNAL_cell(result, rowNumber)
% One table cell: the measured value and the error, with a mark (plain
% text, so the command window prints it as it is): ok, **miss**, no peak,
% none (no zero crossing), "-" (not modeled)
switch result.Verdict
	case "meets"
		mark = "ok";
	case "misses"
		mark = "**miss**";
	case "no peak"
		mark = "**no peak**";
	case "no zero crossing"
		mark = "**none**";
	otherwise
		cellText = "-";
		return
end
if rowNumber == 1
	cellText = mark;
elseif isnan(result.Measured) || result.Verdict == "no peak"
	cellText = mark;
else
	cellText = sprintf('%s %.3g (%+.0f%%)', mark, result.Measured, 100*result.RelativeError);
end
end % Ends fcn_INTERNAL_cell

%% fcn_INTERNAL_drawTargets
function fcn_INTERNAL_drawTargets(plotHandles, anchor, patchLength)
% The anchors as black targets on the three panels of the template plot
black = [0 0 0];
targetSettings = {'x', 'Color', black, 'MarkerSize', 12, 'LineWidth', 2.5};
slopeSettings = {'-', 'Color', black, 'LineWidth', 2.5, 'HandleVisibility', 'off'};
peakOverFz = anchor.FrictionPeak;
c = anchor.CorneringCoefficient;

% Lateral: peaks at +/- the anchor angle (ISO: negative force for a
% positive angle); the slope -C_alpha/Fz through zero
plot(plotHandles.AxesLateral, anchor.SlipAngleAtPeak*[1 -1], peakOverFz*[-1 1], targetSettings{:}, 'HandleVisibility', 'off');
slopeAngles = [-0.06 0.06];
plot(plotHandles.AxesLateral, slopeAngles, -c*slopeAngles, slopeSettings{:});

% Longitudinal: the slip axis is in percent, braking (V - R omega)/V and
% traction (R omega - V)/(R omega)
brakingPercent = -100*anchor.SlipRatioAtPeak;
tractionPercent = 100*anchor.SlipRatioAtPeak/(1 + anchor.SlipRatioAtPeak);
plot(plotHandles.AxesLongitudinal, [brakingPercent tractionPercent], peakOverFz*[-1 1], targetSettings{:}, ...
	'DisplayName', 'anchor targets');
slopePercent = [-3 3];
plot(plotHandles.AxesLongitudinal, slopePercent, anchor.LongitudinalStiffnessCoefficient*slopePercent/100, slopeSettings{:});

% Moment: zero crossings at +/- the anchor angle; the slope
% t C_alpha/(Fz Lp) through zero
plot(plotHandles.AxesMoment, anchor.MomentZeroCrossing*[-1 1], [0 0], targetSettings{:}, 'HandleVisibility', 'off');
% Where the moment should peak (D217): thin gray vertical lines
for peakAngle = anchor.SlipAngleAtMomentPeak*[-1 1]
	xline(plotHandles.AxesMoment, peakAngle, '-', 'Color', [0.60 0.60 0.60], 'LineWidth', 1, 'HandleVisibility', 'off');
end
slopeAngles = [-0.04 0.04];
plot(plotHandles.AxesMoment, slopeAngles, anchor.PneumaticTrail*c*slopeAngles/patchLength, slopeSettings{:});
end % Ends fcn_INTERNAL_drawTargets

%% fcn_INTERNAL_saveIfChanged
function fcn_INTERNAL_saveIfChanged(figHandle, imageFile)
% Write the PNG only when its pixels differ from the file there (a
% re-saved picture with the same pixels is not a change)
temporaryFile = [tempname '.png'];
exportgraphics(figHandle, temporaryFile, 'Resolution', 200);
if isfile(imageFile) && isequal(imread(imageFile), imread(temporaryFile))
	delete(temporaryFile);
	fprintf(1, 'Unchanged: %s\n', imageFile);
else
	movefile(temporaryFile, imageFile, 'f');
	fprintf(1, 'Saved: %s\n', imageFile);
end
end % Ends fcn_INTERNAL_saveIfChanged
