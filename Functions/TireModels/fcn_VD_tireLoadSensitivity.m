function corneringCoefficients = fcn_VD_tireLoadSensitivity(lowLoadCoefficients, normalForces, loadSensitivityStarts, ratedLoads, ratedLoadFractions, options)
%% fcn_VD_tireLoadSensitivity
% The tire's load rule (D198, D204): the cornering coefficient
% c = C_alpha / Fz is "ratiometric 1:1" at low loads (constant), and falls
% in a straight line to a fraction r (0.8) of that at the tire's rated
% load (Sean, D197):
%
%      c(Fz) = c0                                              Fz <= F_start
%      c(Fz) = c0 (1 - (1 - r)(Fz - F_start)/(F_rated - F_start))   above
%
% extended in the same line above the rated load. The cornering
% stiffness is then C_alpha = c(Fz) Fz. If F_start is at or above the
% rated load, c stays c0. The one home of this rule: fcn_VD_tireAnchors
% and fcn_VD_tireModel both call it.
%
% By default the corner at F_start is rounded (Form="smooth", D217: a real
% tire's curve has no kink): the term max(Fz - F_start, 0) is replaced by
% w ln(1 + exp((Fz - F_start)/w)), a "softplus" that is 0 far below the
% start, the same straight line far above it, and smooth between. The
% width w is 5% of (F_rated - F_start) (BlendWidthFraction), so the curve
% is within 0.7% of the straight-line rule at the start, and on it
% (within 1E-8) at the rated load, and at zero load whenever the start is
% more than about 20 w above zero (the Prius: 50 w and more). Form=
% "piecewise" gives the sharp corner of D198.
%
% FORMAT:
%
%      corneringCoefficients = fcn_VD_tireLoadSensitivity(lowLoadCoefficients, ...
%          normalForces, loadSensitivityStarts, ratedLoads, ratedLoadFractions, ...
%          (Form=...), (BlendWidthFraction=...), (FigNum=...))
%
% INPUTS:
%
%      lowLoadCoefficients: c0 [1/rad], N x 1 or one number, more than 0.
%
%      normalForces: Fz [N], N x 1 (one row per tire), 0 or more.
%
%      loadSensitivityStarts: F_start [N], N x 1 or one number, 0 or more.
%
%      ratedLoads: F_rated [N], N x 1 or one number, more than 0.
%
%      ratedLoadFractions: r, N x 1 or one number, more than 0.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Form: "smooth" (default, D217) or "piecewise" (the sharp corner of
%      D198).
%
%      BlendWidthFraction: the smooth corner's width w as a fraction of
%      (F_rated - F_start), more than 0. Default 0.05.
%
%      FigNum: a figure number to plot c against Fz (from 0 to 1.2 x the
%      largest rated load), with the given tires marked. -1 is fast mode:
%      input checks are skipped and nothing is drawn. Default []: no plot.
%
% OUTPUTS:
%
%      corneringCoefficients: c(Fz) [1/rad], N x 1.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      % The Prius front tire: 8 per rad up to about its static load
%      % 4087 N, 0.8 x 8 = 6.4 per rad at the rated load 5690 N
%      c = fcn_VD_tireLoadSensitivity(8, [2000; 4087; 5690], 4087, 5690, 0.8, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireLoadSensitivity
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireLoadSensitivity
%   % * First write (card #2, D198, D204): the load rule in one place,
%   %   taken out of fcn_VD_tireAnchors
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireLoadSensitivity
%   % * The corner at the start of the drop is rounded by default
%   %   (Form="smooth", BlendWidthFraction=0.05; D217, TireAnchors 6.4);
%   %   Form="piecewise" keeps the old sharp corner
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireLoadSensitivity
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	lowLoadCoefficients
	normalForces
	loadSensitivityStarts
	ratedLoads
	ratedLoadFractions
	options.Form = "smooth"
	options.BlendWidthFraction = 0.05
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
	fcn_DebugTools_checkInputsToFunctions(normalForces, '1column_of_numbers');
	numberOfTires = numel(normalForces);
	if any(normalForces < 0)
		error('fcn_VD_tireLoadSensitivity:badLoad', 'normalForces must be 0 or more.');
	end
	inputValues = {lowLoadCoefficients, loadSensitivityStarts, ratedLoads, ratedLoadFractions};
	inputNames = {'lowLoadCoefficients', 'loadSensitivityStarts', 'ratedLoads', 'ratedLoadFractions'};
	for ith_input = 1:numel(inputValues)
		thisValue = inputValues{ith_input};
		if ~isnumeric(thisValue) || ~(isscalar(thisValue) || numel(thisValue) == numberOfTires) || any(~isfinite(thisValue(:))) ...
				|| any(thisValue(:) < 0) || (ith_input ~= 2 && any(thisValue(:) == 0))
			error('fcn_VD_tireLoadSensitivity:badParameter', ...
				'%s must be one number or one per tire, finite and more than 0 (the start may be 0).', inputNames{ith_input});
		end
	end
	if ~any(string(options.Form) == ["smooth","piecewise"])
		error('fcn_VD_tireLoadSensitivity:badForm', 'Form must be "smooth" or "piecewise".');
	end
	if ~isnumeric(options.BlendWidthFraction) || ~isscalar(options.BlendWidthFraction) ...
			|| ~(options.BlendWidthFraction > 0) || ~isfinite(options.BlendWidthFraction)
		error('fcn_VD_tireLoadSensitivity:badBlendWidth', 'BlendWidthFraction must be one finite number more than 0.');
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
normalForces = normalForces(:);
lowLoadCoefficients = lowLoadCoefficients(:) + 0*normalForces;
loadSensitivityStarts = loadSensitivityStarts(:) + 0*normalForces;
ratedLoads = ratedLoads(:) + 0*normalForces;
ratedLoadFractions = ratedLoadFractions(:) + 0*normalForces;

% The drop per newton above the start (none where the start is at or
% above the rated load)
hasDrop = loadSensitivityStarts < ratedLoads;
dropPerNewton = zeros(size(normalForces));
dropPerNewton(hasDrop) = (1 - ratedLoadFractions(hasDrop))./(ratedLoads(hasDrop) - loadSensitivityStarts(hasDrop));

% How far above the start each load is: a sharp corner (piecewise), or
% the same line with its corner rounded (smooth; the softplus written so
% that exp never overflows)
loadAboveStart = max(normalForces - loadSensitivityStarts, 0);
if string(options.Form) == "smooth"
	blendWidths = options.BlendWidthFraction*max(ratedLoads - loadSensitivityStarts, 0);
	isBlended = hasDrop & blendWidths > 0;
	scaledLoads = (normalForces(isBlended) - loadSensitivityStarts(isBlended))./blendWidths(isBlended);
	loadAboveStart(isBlended) = blendWidths(isBlended).*(max(scaledLoads, 0) + log1p(exp(-abs(scaledLoads))));
end
corneringCoefficients = lowLoadCoefficients.*(1 - dropPerNewton.*loadAboveStart);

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
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	loadGrid = linspace(0, 1.2*max(ratedLoads), 200)';
	for ith_tire = 1:numel(normalForces)
		curve = fcn_VD_tireLoadSensitivity(lowLoadCoefficients(ith_tire), loadGrid, loadSensitivityStarts(ith_tire), ...
			ratedLoads(ith_tire), ratedLoadFractions(ith_tire), Form=options.Form, ...
			BlendWidthFraction=options.BlendWidthFraction, FigNum=-1);
		plot(axesHandle, loadGrid, curve, 'LineWidth', 1.5, 'HandleVisibility', 'off');
	end
	plot(axesHandle, normalForces, corneringCoefficients, 'ko', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'the tires');
	xlabel(axesHandle, 'Normal force F_z [N]');
	ylabel(axesHandle, 'C_\alpha / F_z [1/rad]');
	title(axesHandle, sprintf('Tire load rule (D198, D217, %s): flat, then down to 0.8 at the rated load', options.Form));
	legend(axesHandle, 'Location', 'best');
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

% (none)
