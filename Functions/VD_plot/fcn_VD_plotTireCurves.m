function plotHandles = fcn_VD_plotTireCurves(tireCurves, options)
%% fcn_VD_plotTireCurves
% The template plot for comparing tire models: three panels, each force
% divided by the tire's normal force Fz, so the curves are free of units
% and the friction limits show directly as horizontal lines:
%
%   left:   lateral force       Fy/Fz  against slip angle [rad]
%   middle: longitudinal force  Fx/Fz  against slip [percent]: braking to
%           the left of zero, traction to the right (each with its own
%           definition, below)
%   right:  aligning moment     Mz/(Fz*Lp)  against slip angle [rad], with
%           Lp the contact patch's full length (front edge to back edge).
%           Mz/Fz alone is a length (the trail); dividing it by the
%           patch length makes it free of units like the force panels
%           (D112), so tires of different sizes compare directly.
%
% Signs are ISO (README C1, C2; D105): a positive slip angle gives a
% NEGATIVE lateral force (Fy = -C_alpha * slip angle near zero) and a
% POSITIVE aligning moment near zero.
%
% Slip on the middle panel, in percent (V: the wheel's speed over the
% road along its heading; R*omega: the wheel's rolling speed):
%   braking  (R*omega < V):  -100 * (V - R*omega)/V        (-100 = locked)
%   traction (R*omega > V):  +100 * (R*omega - V)/(R*omega) (+100 = spinning)
% Both are bounded by 100 percent. The vehicle models' slip ratio
% kappa = (R*omega - V)/V converts as: braking 100*kappa; traction
% 100*kappa/(1 + kappa).
%
% FORMAT:
%
%      plotHandles = fcn_VD_plotTireCurves(tireCurves, ...
%          (FrictionPeak=...), (FrictionSliding=...), (Title=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      tireCurves: a structure array, one element per tire model (or per
%      setting of one model), with the fields
%          Name:         text for the legend
%          SlipAngle:    N x 1, rad, for the left and right panels
%          FyOverFz:     N x 1, lateral force / normal force
%          MzOverFzPatch: N x 1, aligning moment / (normal force x
%                        contact patch length), no units; empty for a
%                        model without an aligning moment
%          SlipPercent:  M x 1, percent, signed as above
%          FxOverFz:     M x 1, longitudinal force / normal force; empty
%                        (with SlipPercent empty) for a lateral-only model
%      and, optionally, LineStyle (default '-').
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionPeak: the peak friction coefficient. Drawn as solid gray
%      lines at +/- FrictionPeak on the force panels, which then show
%      +/- 1.6 times it. Default [] (none; the panels scale to the data).
%
%      FrictionSliding: the sliding friction coefficient. Drawn as dark gray
%      gray lines. Default [] (none; also skipped when equal to the peak).
%
%      Title: a title over the three panels. Default "".
%
%      FigNum: the figure to draw in (it is cleared first). -1 is fast
%      mode: input checks are skipped and nothing is drawn. Default []:
%      a new figure.
%
% OUTPUTS:
%
%      plotHandles: a structure with fields Figure, AxesLateral,
%      AxesLongitudinal, AxesMoment (handles), and Lines (a struct array,
%      one per curve, with fields Lateral, Longitudinal, Moment). In fast
%      mode every handle is empty.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      slipAngles = (-0.3:0.005:0.3)';
%      curve.Name = 'Linear, 10.2 per rad';
%      curve.SlipAngle = slipAngles;
%      curve.FyOverFz = -10.2*slipAngles;
%      curve.MzOverFzPatch = [];
%      curve.SlipPercent = [];
%      curve.FxOverFz = [];
%      fcn_VD_plotTireCurves(curve, FrictionPeak=1.0);
%
%     See the script: script_test_fcn_VD_plotTireCurves
%     for a full test suite.
%
% This function was written on 2026_12_09 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireCurves
%   % * First write (W076): the template plot for the tire-model
%   %   comparison (Sean 2026-12-09 12:19 AM)
%   % * The moment panel shows Mz/(Fz x contact patch length), free of
%   %   units; the field MzOverFz is renamed MzOverFzPatch (D112, Q123)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireCurves
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireCurves
%   % * The slip angles also in degrees, on a top axis over the lateral
%   %   and moment panels, by fcn_VD_plotAddDegreeAxis (card #44, D187)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTireCurves
%   % * Solid lines only, told apart by color and width (L037, W147)

% TO-DO:
%
% (none)

arguments
	tireCurves struct
	options.FrictionPeak = []
	options.FrictionSliding = []
	options.Title = ""
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_check_inputs
	requiredFields = {'Name','SlipAngle','FyOverFz','MzOverFzPatch','SlipPercent','FxOverFz'};
	missingFields = requiredFields(~isfield(tireCurves, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_plotTireCurves:missingFields', 'tireCurves is missing the field(s): %s.', strjoin(missingFields, ', '));
	end
	for ith_curve = 1:numel(tireCurves)
		thisCurve = tireCurves(ith_curve);
		% Each panel's x and y must have the same number of values
		fcn_INTERNAL_checkPair(thisCurve.SlipAngle, thisCurve.FyOverFz, 'SlipAngle', 'FyOverFz', ith_curve);
		if ~isempty(thisCurve.MzOverFzPatch)
			fcn_INTERNAL_checkPair(thisCurve.SlipAngle, thisCurve.MzOverFzPatch, 'SlipAngle', 'MzOverFzPatch', ith_curve);
		end
		fcn_INTERNAL_checkPair(thisCurve.SlipPercent, thisCurve.FxOverFz, 'SlipPercent', 'FxOverFz', ith_curve);
		if any(abs(thisCurve.SlipPercent) > 100)
			error('fcn_VD_plotTireCurves:slipOutOfRange', ...
				'Curve %d: SlipPercent must lie in [-100, 100] (braking negative, traction positive).', ith_curve);
		end
	end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing to compute: the curves come in ready to draw.
flag_do_plots = ~flag_max_speed;
plotHandles = struct('Figure', [], 'AxesLateral', [], 'AxesLongitudinal', [], 'AxesMoment', [], ...
	'Lines', struct('Lateral', {}, 'Longitudinal', {}, 'Moment', {}));

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
	if isempty(options.FigNum)
		figHandle = figure;
	else
		figHandle = figure(options.FigNum);
	end
	clf(figHandle);
	set(figHandle, 'Name', 'Tire curves', 'NumberTitle', 'off');
	tiles = tiledlayout(figHandle, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
	if strlength(string(options.Title)) > 0
		title(tiles, options.Title, 'Interpreter', 'none');
	end

	axesLateral = nexttile(tiles);
	axesLongitudinal = nexttile(tiles);
	axesMoment = nexttile(tiles);
	allAxes = [axesLateral axesLongitudinal axesMoment];
	for ith_axes = 1:3
		hold(allAxes(ith_axes), 'on');
		grid(allAxes(ith_axes), 'on');
		box(allAxes(ith_axes), 'on');
	end

	% The friction limits on the two force panels
	for forceAxes = [axesLateral axesLongitudinal]
		fcn_INTERNAL_frictionLines(forceAxes, options.FrictionPeak, options.FrictionSliding);
	end

	% The curves, one color per curve, the same color on every panel
	curveColors = lines(max(numel(tireCurves), 1));
	lineHandles = struct('Lateral', cell(1, numel(tireCurves)), 'Longitudinal', [], 'Moment', []);
	for ith_curve = 1:numel(tireCurves)
		thisCurve = tireCurves(ith_curve);
		lineStyle = '-';
		if isfield(thisCurve, 'LineStyle') && ~isempty(thisCurve.LineStyle)
			lineStyle = thisCurve.LineStyle;
		end
		lineSettings = {lineStyle, 'Color', curveColors(ith_curve,:), 'LineWidth', 2, 'DisplayName', thisCurve.Name};
		if ~isempty(thisCurve.FyOverFz)
			lineHandles(ith_curve).Lateral = plot(axesLateral, thisCurve.SlipAngle, thisCurve.FyOverFz, lineSettings{:});
		end
		if ~isempty(thisCurve.FxOverFz)
			lineHandles(ith_curve).Longitudinal = plot(axesLongitudinal, thisCurve.SlipPercent, thisCurve.FxOverFz, lineSettings{:});
		end
		if ~isempty(thisCurve.MzOverFzPatch)
			lineHandles(ith_curve).Moment = plot(axesMoment, thisCurve.SlipAngle, thisCurve.MzOverFzPatch, lineSettings{:});
		end
	end

	% Axes, labels and the sign convention
	xline(axesLateral, 0, 'k-', 'HandleVisibility', 'off');
	yline(axesLateral, 0, 'k-', 'HandleVisibility', 'off');
	xlabel(axesLateral, 'Slip angle \alpha [rad]');
	ylabel(axesLateral, 'F_y / F_z');
	title(axesLateral, 'Lateral (ISO: F_y = -C_\alpha \alpha near 0)');

	xline(axesLongitudinal, 0, 'k-', 'HandleVisibility', 'off');
	yline(axesLongitudinal, 0, 'k-', 'HandleVisibility', 'off');
	xlim(axesLongitudinal, [-100 100]);
	xlabel(axesLongitudinal, {'Slip [%]', '\leftarrow braking: (V - R\omega)/V      traction: (R\omega - V)/(R\omega) \rightarrow'});
	ylabel(axesLongitudinal, 'F_x / F_z');
	title(axesLongitudinal, 'Longitudinal');

	xline(axesMoment, 0, 'k-', 'HandleVisibility', 'off');
	yline(axesMoment, 0, 'k-', 'HandleVisibility', 'off');
	xlabel(axesMoment, 'Slip angle \alpha [rad]');
	ylabel(axesMoment, 'M_z / (F_z L_p)    (L_p: contact patch length)');
	title(axesMoment, 'Aligning moment (ISO: sign of \alpha near 0)');

	% With a friction limit, the force panels show 1.6 times it, so a model
	% without a limit (linear) leaves the view instead of setting the scale
	if ~isempty(options.FrictionPeak)
		ylim(axesLateral, 1.6*options.FrictionPeak*[-1 1]);
		ylim(axesLongitudinal, 1.6*options.FrictionPeak*[-1 1]);
	end

	% One legend, below the middle panel (the same curves are on every panel)
	legend(axesLongitudinal, 'Location', 'southoutside', 'Interpreter', 'none');
	% The slip angles also in degrees, on top (card #44, D187); after the
	% legend, which changes the panels' size
	fcn_VD_plotAddDegreeAxis(axesLateral, Axis='x', Label='Slip angle \alpha [deg]', FigNum=-1);
	fcn_VD_plotAddDegreeAxis(axesMoment, Axis='x', Label='Slip angle \alpha [deg]', FigNum=-1);

	plotHandles.Figure = figHandle;
	plotHandles.AxesLateral = axesLateral;
	plotHandles.AxesLongitudinal = axesLongitudinal;
	plotHandles.AxesMoment = axesMoment;
	plotHandles.Lines = lineHandles;
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_checkPair
function fcn_INTERNAL_checkPair(xValues, yValues, xName, yName, curveIndex)
% An x and a y that go on one panel: both empty, or both numeric vectors
% of the same length
if isempty(xValues) && isempty(yValues)
	return
end
if ~isnumeric(xValues) || ~isnumeric(yValues) || ~isvector(xValues) || ~isvector(yValues) ...
		|| numel(xValues) ~= numel(yValues)
	error('fcn_VD_plotTireCurves:badPair', ...
		'Curve %d: %s and %s must be numeric vectors of the same length (or both empty).', curveIndex, xName, yName);
end
end % Ends fcn_INTERNAL_checkPair

%% fcn_INTERNAL_frictionLines
function fcn_INTERNAL_frictionLines(axesHandle, frictionPeak, frictionSliding)
% Horizontal lines at +/- the peak (light gray) and sliding (dark gray) friction
peakGray = [0.60 0.60 0.60];
slidingGray = [0.35 0.35 0.35];
if ~isempty(frictionPeak)
	yline(axesHandle, frictionPeak, '-', sprintf('peak \\mu = %.2f', frictionPeak), 'Color', peakGray, ...
		'LineWidth', 1, 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
	yline(axesHandle, -frictionPeak, '-', 'Color', peakGray, 'LineWidth', 1, 'HandleVisibility', 'off');
end
if ~isempty(frictionSliding) && ~isequal(frictionSliding, frictionPeak)
	yline(axesHandle, frictionSliding, '-', sprintf('sliding \\mu = %.2f', frictionSliding), 'Color', slidingGray, ...
		'LineWidth', 1, 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
	yline(axesHandle, -frictionSliding, '-', 'Color', slidingGray, 'LineWidth', 1, 'HandleVisibility', 'off');
end
end % Ends fcn_INTERNAL_frictionLines
