function results = fcn_VD_tireMeasureAnchors(anchor, curves, options)
%% fcn_VD_tireMeasureAnchors
% Measures, on one tire model's curves, each tire physics anchor
% (fcn_VD_tireAnchors; D197, D198) and says whether the model meets it:
% the zero-slip forces, the slopes at zero slip, the peaks and where they
% are, the sliding forces, the pneumatic trail and the aligning moment's
% zero crossing. This is how every tire model is held to the same anchors.
%
% Measured on the positive slip angles (lateral force and moment) and the
% braking slip ratios (longitudinal force), from the curves as given:
%   slope at zero    from zero to the smallest nonzero slip (so give a very small
%                    one, e.g. 1E-5, next to the zero)
%   peak             the largest |force| and its slip; when the largest
%                    value is at the last slip the force is still rising:
%                    "no peak" (measured NaN)
%   sliding          the force at the largest slip given (so give slips
%                    well past the peak, e.g. 1.2 rad and -0.99)
%   pneumatic trail  -dMz/dFy from zero to the smallest nonzero slip angle
%   zero crossing    the first slip angle past which Mz is no longer
%                    positive (the brush tire's moment reaches zero there
%                    and stays at zero)
%   moment peak      the slip angle of the largest Mz (D217; last, as the
%                    13th row, so the first 12 keep their places)
%
% FORMAT:
%
%      results = fcn_VD_tireMeasureAnchors(anchor, curves, (Tolerance=...), (FigNum=...))
%
% INPUTS:
%
%      anchor: ONE element of the output of fcn_VD_tireAnchors.
%
%      curves: the curves output of fcn_VD_tireFromAnchors (fields Name,
%      SlipAngle, Fy, Mz, SlipRatio, Fx, NormalForce). SlipAngle must hold
%      0 and positive values, SlipRatio 0 and negative values.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Tolerance: the largest relative error that still "meets" an
%      anchor. Default 0.05 (5 percent; the anchors are approximate).
%
%      FigNum: a figure number for a bar chart of the relative errors. -1
%      is fast mode: input checks are skipped and nothing is drawn.
%      Default []: no plot.
%
% OUTPUTS:
%
%      results: 13 x 1 structure array, one per anchor, with fields
%          Anchor (text), Units (text), Target, Measured, RelativeError
%          ((Measured - Target)/Target; for the zero-slip anchor, the
%          largest |force|/Fz or |moment|/(Fz x trail)), Verdict ("meets",
%          "misses", "no peak", "no zero crossing", "not modeled").
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      anchor = fcn_VD_tireAnchors(vehicleParameters, 3757, "front");
%      curves = fcn_VD_tireFromAnchors(anchor, "brush", [0; 1E-5; (0.001:0.001:1.2)'], [0; -1E-5; (-0.001:-0.001:-0.99)']);
%      results = fcn_VD_tireMeasureAnchors(anchor, curves, FigNum=1);
%      struct2table(results)
%
%     See the script: script_test_fcn_VD_tireMeasureAnchors
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMeasureAnchors
%   % * First write (card #2, D197, D198)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMeasureAnchors
%   % * A 13th row: the slip angle where the aligning moment peaks (D217,
%   %   TireAnchors 6.5)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMeasureAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	anchor
	curves
	options.Tolerance = 0.05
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
	if ~isstruct(anchor) || ~isscalar(anchor) || ~isfield(anchor, 'CorneringCoefficient')
		error('fcn_VD_tireMeasureAnchors:badAnchor', 'anchor must be ONE element of the output of fcn_VD_tireAnchors.');
	end
	requiredFields = {'SlipAngle','Fy','Mz','SlipRatio','Fx','NormalForce'};
	if ~isstruct(curves) || ~isscalar(curves) || any(~isfield(curves, requiredFields))
		error('fcn_VD_tireMeasureAnchors:badCurves', 'curves must be the curves output of fcn_VD_tireFromAnchors.');
	end
	if ~any(curves.SlipAngle == 0) || sum(curves.SlipAngle > 0) < 2
		error('fcn_VD_tireMeasureAnchors:badSlipAngles', 'curves.SlipAngle must hold 0 and at least two positive values.');
	end
	if ~isempty(curves.Fx) && (~any(curves.SlipRatio == 0) || sum(curves.SlipRatio < 0) < 2)
		error('fcn_VD_tireMeasureAnchors:badSlipRatios', 'curves.SlipRatio must hold 0 and at least two negative values.');
	end
	if ~isnumeric(options.Tolerance) || ~isscalar(options.Tolerance) || ~(options.Tolerance > 0)
		error('fcn_VD_tireMeasureAnchors:badTolerance', 'Tolerance must be one number more than 0.');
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
Fz = curves.NormalForce;
tolerance = options.Tolerance;

% The positive slip angles, in order, with zero first; the braking slip
% ratios as positive numbers |kappa|, in order
[lateralSlip, lateralForce, momentValues] = fcn_INTERNAL_oneSide(curves.SlipAngle, -curves.Fy, curves.Mz, +1);
[longitudinalSlip, longitudinalForce] = fcn_INTERNAL_oneSide(curves.SlipRatio, -curves.Fx, [], -1);
% lateralForce is -Fy (positive for a positive slip angle, ISO);
% longitudinalForce is -Fx (positive in braking)

rows = {};

% 1. Zero slip: zero forces and moment
zeroValues = abs(lateralForce(1))/Fz;
if ~isempty(longitudinalForce)
	zeroValues(end+1) = abs(longitudinalForce(1))/Fz;
end
if ~isempty(momentValues)
	zeroValues(end+1) = abs(momentValues(1))/(Fz*anchor.PneumaticTrail);
end
zeroMeasured = max(zeroValues);
rows(end+1,:) = {"Zero slip gives zero Fx, Fy, Mz", "-", 0, zeroMeasured, zeroMeasured, ...
	fcn_INTERNAL_verdict(zeroMeasured <= 1E-9)};

% 2. Cornering coefficient
measured = (lateralForce(2) - lateralForce(1))/lateralSlip(2)/Fz;   % a difference: a shifted curve is not zero at zero
rows(end+1,:) = fcn_INTERNAL_row("Cornering coefficient C_alpha/Fz", "1/rad", anchor.CorneringCoefficient, measured, tolerance);

% 3. Longitudinal stiffness coefficient
if isempty(longitudinalForce)
	rows(end+1,:) = fcn_INTERNAL_notModeled("Longitudinal stiffness coefficient C_x/Fz", "-", anchor.LongitudinalStiffnessCoefficient);
else
	measured = (longitudinalForce(2) - longitudinalForce(1))/longitudinalSlip(2)/Fz;
	rows(end+1,:) = fcn_INTERNAL_row("Longitudinal stiffness coefficient C_x/Fz", "-", anchor.LongitudinalStiffnessCoefficient, measured, tolerance);
end

% 4-6. Lateral peak, where it is, sliding
rows = [rows; fcn_INTERNAL_peakRows("Lateral", "Slip angle at lateral peak", "rad", lateralSlip, lateralForce, Fz, ...
	anchor.FrictionPeak, anchor.SlipAngleAtPeak, anchor.FrictionSliding, tolerance)];

% 7-9. Longitudinal peak, where it is, sliding
if isempty(longitudinalForce)
	rows(end+1,:) = fcn_INTERNAL_notModeled("Longitudinal peak force / Fz", "-", anchor.FrictionPeak);
	rows(end+1,:) = fcn_INTERNAL_notModeled("Slip ratio at longitudinal peak (braking)", "-", anchor.SlipRatioAtPeak);
	rows(end+1,:) = fcn_INTERNAL_notModeled("Longitudinal sliding force / Fz", "-", anchor.FrictionSliding);
else
	rows = [rows; fcn_INTERNAL_peakRows("Longitudinal", "Slip ratio at longitudinal peak (braking)", "-", ...
		longitudinalSlip, longitudinalForce, Fz, anchor.FrictionPeak, anchor.SlipRatioAtPeak, anchor.FrictionSliding, tolerance)];
end

% 10-11. Pneumatic trail; the moment's zero crossing
if isempty(momentValues)
	rows(end+1,:) = fcn_INTERNAL_notModeled("Pneumatic trail -Mz/Fy at zero slip", "m", anchor.PneumaticTrail);
	rows(end+1,:) = fcn_INTERNAL_notModeled("Aligning moment zero crossing", "rad", anchor.MomentZeroCrossing);
else
	measured = (momentValues(2) - momentValues(1))/(lateralForce(2) - lateralForce(1));
	rows(end+1,:) = fcn_INTERNAL_row("Pneumatic trail -Mz/Fy at zero slip", "m", anchor.PneumaticTrail, measured, tolerance);
	crossingIndex = find(lateralSlip > 0 & momentValues <= 0, 1, 'first');
	if isempty(crossingIndex)
		rows(end+1,:) = {"Aligning moment zero crossing", "rad", anchor.MomentZeroCrossing, NaN, NaN, "no zero crossing"};
	else
		% Between the last positive point and this one, linearly
		previous = crossingIndex - 1;
		crossing = lateralSlip(previous) + (lateralSlip(crossingIndex) - lateralSlip(previous)) ...
			*momentValues(previous)/(momentValues(previous) - momentValues(crossingIndex));
		rows(end+1,:) = fcn_INTERNAL_row("Aligning moment zero crossing", "rad", anchor.MomentZeroCrossing, crossing, tolerance);
	end
end

% 12. The steering moment about the kingpin axis near zero slip:
% M_steer = Mz - Fy x (mechanical trail), so its trail is the pneumatic
% trail plus the mechanical trail (D198, D201 anchor 11)
if isempty(momentValues)
	rows(end+1,:) = fcn_INTERNAL_notModeled("Steering trail (Mz - Fy t_m)/(-Fy) at zero slip", "m", anchor.SteeringTrail);
else
	steeringMoment = (momentValues(2) - momentValues(1)) + (lateralForce(2) - lateralForce(1))*anchor.MechanicalTrail;
	rows(end+1,:) = fcn_INTERNAL_row("Steering trail (Mz - Fy t_m)/(-Fy) at zero slip", "m", anchor.SteeringTrail, ...
		steeringMoment/(lateralForce(2) - lateralForce(1)), tolerance);
end

% 13. Where the aligning moment peaks (D217): the slip angle of the
% largest moment; at the last slip given, the moment is still rising
if ~isfield(anchor, 'SlipAngleAtMomentPeak')
	% An anchor made before D217: nothing to compare with
	rows(end+1,:) = {"Slip angle at aligning-moment peak", "rad", NaN, NaN, NaN, "not modeled"};
elseif isempty(momentValues)
	rows(end+1,:) = fcn_INTERNAL_notModeled("Slip angle at aligning-moment peak", "rad", anchor.SlipAngleAtMomentPeak);
else
	[~, peakIndex] = max(momentValues);
	if peakIndex == numel(momentValues)
		rows(end+1,:) = {"Slip angle at aligning-moment peak", "rad", anchor.SlipAngleAtMomentPeak, NaN, NaN, "no peak"};
	else
		rows(end+1,:) = fcn_INTERNAL_row("Slip angle at aligning-moment peak", "rad", anchor.SlipAngleAtMomentPeak, ...
			lateralSlip(peakIndex), tolerance);
	end
end

results = cell2struct(rows, {'Anchor','Units','Target','Measured','RelativeError','Verdict'}, 2);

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
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	errors = [results.RelativeError];
	errors(isnan(errors)) = 0;
	barHandle = barh(axesHandle, 100*errors);
	barHandle.FaceColor = 'flat';
	isMet = [results.Verdict] == "meets";
	barHandle.CData(isMet,:) = repmat([0.2 0.6 0.2], sum(isMet), 1);
	barHandle.CData(~isMet,:) = repmat([0.8 0.2 0.2], sum(~isMet), 1);
	yticks(axesHandle, 1:numel(results));
	yticklabels(axesHandle, strcat([results.Anchor], " (", [results.Verdict], ")"));
	set(axesHandle, 'TickLabelInterpreter', 'none', 'YDir', 'reverse');
	xline(axesHandle, 100*tolerance*[-1 1], 'k:');
	grid(axesHandle, 'on');
	xlabel(axesHandle, 'Error against the anchor [%] (green: meets; red: misses or not modeled)');
	title(axesHandle, sprintf('%s at F_z %.0f N', curves.Name, Fz), 'Interpreter', 'none');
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

%% fcn_INTERNAL_oneSide
function [slipMagnitude, force, moment] = fcn_INTERNAL_oneSide(slip, signedForce, signedMoment, side)
% Keeps zero and the slips on one side (+1: positive, -1: negative), as
% magnitudes in increasing order, with the matching values
if isempty(signedForce)
	slipMagnitude = [];
	force = [];
	moment = [];
	return
end
keep = side*slip >= 0;
[slipMagnitude, order] = sort(side*slip(keep));
force = signedForce(keep);
force = force(order);
moment = [];
if ~isempty(signedMoment)
	moment = signedMoment(keep);
	moment = moment(order);
end
end % Ends fcn_INTERNAL_oneSide

%% fcn_INTERNAL_verdict
function verdict = fcn_INTERNAL_verdict(isMet)
if isMet
	verdict = "meets";
else
	verdict = "misses";
end
end % Ends fcn_INTERNAL_verdict

%% fcn_INTERNAL_row
function row = fcn_INTERNAL_row(name, units, target, measured, tolerance)
relativeError = (measured - target)/target;
row = {name, units, target, measured, relativeError, fcn_INTERNAL_verdict(abs(relativeError) <= tolerance)};
end % Ends fcn_INTERNAL_row

%% fcn_INTERNAL_notModeled
function row = fcn_INTERNAL_notModeled(name, units, target)
row = {name, units, target, NaN, NaN, "not modeled"};
end % Ends fcn_INTERNAL_notModeled

%% fcn_INTERNAL_peakRows
function rows = fcn_INTERNAL_peakRows(label, slipName, slipUnits, slip, force, Fz, peakTarget, slipTarget, slidingTarget, tolerance)
% The peak force, its slip, and the sliding force (at the largest slip).
% The peak is the FIRST point that does not rise after it and is within
% 0.1 percent of the largest value (the grid samples each peak a little
% differently): the sine of Magic Formula stage 0 reaches the same peak
% again and again, and a flat (saturated) force reaches it at the start
% of the flat
largestForce = max(force);
isAtPeak = force >= largestForce - 1E-3*abs(largestForce);
isNotRising = [force(1:end-1) >= force(2:end); true];
peakIndex = find(isAtPeak & isNotRising, 1, 'first');
peakForce = force(peakIndex);
rows = cell(3, 6);
if peakIndex == numel(force)
	% Still rising at the largest slip given: no peak to measure
	rows(1,:) = fcn_INTERNAL_row(label + " peak force / Fz", "-", peakTarget, peakForce/Fz, tolerance);
	rows(1,6) = {"no peak"};
	rows(2,:) = {slipName, slipUnits, slipTarget, NaN, NaN, "no peak"};
else
	rows(1,:) = fcn_INTERNAL_row(label + " peak force / Fz", "-", peakTarget, peakForce/Fz, tolerance);
	rows(2,:) = fcn_INTERNAL_row(slipName, slipUnits, slipTarget, slip(peakIndex), tolerance);
end
rows(3,:) = fcn_INTERNAL_row(label + " sliding force / Fz (largest slip)", "-", slidingTarget, force(end)/Fz, tolerance);
end % Ends fcn_INTERNAL_peakRows
