function [longitudinalValues, lateralValues, momentValues] = fcn_VD_tireDugoff(slipAngles, slipRatios, corneringStiffness, ...
	longitudinalStiffness, frictionCoefficient, normalForce, options)
%% fcn_VD_tireDugoff
% The Dugoff tire (Dugoff, Fancher and Segel, 1970): a combined-slip tire
% model built from the linear tire. The force grows with slip at the
% linear tire's slopes (the cornering stiffness and the longitudinal
% stiffness), then bends over and levels off at the friction limit
% mu * Fz, and the longitudinal and lateral forces share that limit (the
% friction circle). It is popular in vehicle simulation and estimation
% because it has only these few parameters and no fitted shape factors.
%
%   lambda = mu Fz (1 - s) / (2 sqrt((Cx s)^2 + (Ca tan(alpha))^2))
%   f(lambda) = (2 - lambda) lambda   while lambda < 1,   1 beyond
%   X = Cx s / (1 - s) f(lambda)
%   Y = Ca tan(alpha) / (1 - s) f(lambda)
%
% with alpha the slip angle, s the slip ratio, Ca the cornering stiffness,
% Cx the longitudinal stiffness, mu the friction coefficient and Fz the
% normal force. The "speed reduction" factor of the original paper (a
% friction falling with sliding speed) is left out by default, as most
% textbooks do; option FrictionSliding puts it back in a speed-free form
% (below).
%
% Two options, both off by default (D201 (c), D203; card #2):
%   FrictionSliding: mu becomes the friction at zero slip (the peak) and
%      falls in a straight line with the slip magnitude
%      S = sqrt(s^2 + tan(alpha)^2) to FrictionSliding at S = SlidingSlip,
%      then stays there. This is the original paper's
%      mu = mu0 (1 - As u S) at one forward speed u (As u = the drop per
%      unit of S), the same form MSC Adams uses in its Fiala tire.
%   PneumaticTrail: an aligning moment M = t Y with a fixed trail t, as
%      the saturated linear tire has (the Dugoff tire has no moment of its
%      own; this one never returns to zero, D203).
%
% With the same Ca, Cx, mu and Fz it starts exactly as the linear tire and
% the brush tire do (the same slopes at zero slip), and levels off at the
% same mu Fz, so it sits between the two in the comparison of tire models
% (Documents/Documentation_VDClass_TireModels.md).
%
% Signs: like fcn_VD_tireMagicFormula and fcn_VD_tireSaturatedLinear,
% this function returns X and Y with no sign convention: Y has the sign
% of the slip angle and X the sign of the slip ratio. In VDClass (ISO,
% README C1, C2; D105) the lateral force is Fy = -Y and the longitudinal
% force Fx = +X; the caller sets that sign.
%
% FORMAT:
%
%      [longitudinalValues, lateralValues, momentValues] = fcn_VD_tireDugoff(slipAngles, ...
%          slipRatios, corneringStiffness, longitudinalStiffness, ...
%          frictionCoefficient, normalForce, (FrictionSliding=...), ...
%          (SlidingSlip=...), (PneumaticTrail=...), (FigNum=...))
%
% INPUTS:
%
%      slipAngles: N x 1 slip angles alpha, in rad, each between -pi/2
%      and pi/2.
%
%      slipRatios: N x 1 slip ratios s (0 rolling freely, -1 locked),
%      each above -1; or one number used with every slip angle.
%
%      corneringStiffness: Ca, in N/rad, one number, more than 0.
%
%      longitudinalStiffness: Cx, in N per unit slip, one number, more
%      than 0.
%
%      frictionCoefficient: mu, one number, more than 0.
%
%      normalForce: Fz, in N, one number, more than 0 (a tire carrying no
%      load gives no force; give 0 only in fast mode).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionSliding: the friction once sliding, one number, more than 0
%      and at most frictionCoefficient. Default []: mu stays
%      frictionCoefficient.
%
%      SlidingSlip: the slip magnitude S at which mu has fallen to
%      FrictionSliding. Default 1 (tan(alpha) = 1, or a locked wheel).
%
%      PneumaticTrail: the fixed trail t, in m. Default []: no moment
%      (momentValues is empty).
%
%      FigNum: a figure number to plot X and Y against the slip angle. -1
%      is fast mode: input checks are skipped and nothing is drawn.
%      Default []: no plot.
%
% OUTPUTS:
%
%      longitudinalValues: N x 1, X at each point, in N.
%
%      lateralValues: N x 1, Y at each point, in N.
%
%      momentValues: N x 1, M = t Y at each point, in N-m, with the
%      sign of Y (ISO: Mz = +M); empty when no PneumaticTrail is given.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      % Pure cornering of the Prius's front tire on a dry road
%      slipAngles = (-0.3:0.005:0.3)';
%      [X, Y] = fcn_VD_tireDugoff(slipAngles, 0, 41680, 93700, 0.75, 4086, FigNum=1);
%      Fy = -Y;   % ISO sign
%
%     See the script: script_test_fcn_VD_tireDugoff
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDugoff
%   % * First write (W079, unattended run D157): the Dugoff tire, matched
%   %   to the brush tire at small slip and at the peak (its test checks
%   %   both against fcn_VD_st5dofTireForcesBrush)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDugoff
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDugoff
%   % * The plot's slip angles also in degrees, on a top axis, by
%   %   fcn_VD_plotAddDegreeAxis (card #44, D187)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDugoff
%   % * Options FrictionSliding, SlidingSlip (friction falling with the
%   %   slip, the original paper's reduction in a speed-free form) and
%   %   PneumaticTrail (an aligning moment from a fixed trail), a third
%   %   output momentValues (D201 (c), D203, card #2); all off by
%   %   default, old results unchanged

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Put it on the template plot of the tire models (W079, W076)
% - Move it onto the tire family's one interface once Q023 and Q024 are
%   % answered (W016)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	slipAngles
	slipRatios
	corneringStiffness
	longitudinalStiffness
	frictionCoefficient
	normalForce
	options.FrictionSliding = []
	options.SlidingSlip = 1
	options.PneumaticTrail = []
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
	fcn_DebugTools_checkInputsToFunctions(slipAngles, '1column_of_numbers');
	if ~isscalar(slipRatios)
		fcn_DebugTools_checkInputsToFunctions(slipRatios, '1column_of_numbers', numel(slipAngles));
	end
	if any(abs(slipAngles) >= pi/2)
		error('fcn_VD_tireDugoff:slipAngles', 'Every slip angle must be between -pi/2 and pi/2 (rad).');
	end
	if any(slipRatios <= -1)
		error('fcn_VD_tireDugoff:slipRatios', 'Every slip ratio must be above -1 (-1 is a locked wheel).');
	end
	for oneParameter = {corneringStiffness, longitudinalStiffness, frictionCoefficient, normalForce}
		if ~isnumeric(oneParameter{1}) || ~isscalar(oneParameter{1}) || ~(oneParameter{1} > 0) || ~isfinite(oneParameter{1})
			error('fcn_VD_tireDugoff:parameters', ['corneringStiffness, longitudinalStiffness, frictionCoefficient ' ...
				'and normalForce must each be one finite number more than 0.']);
		end
	end
	if ~isempty(options.FrictionSliding) && (~isnumeric(options.FrictionSliding) || ~isscalar(options.FrictionSliding) ...
			|| ~(options.FrictionSliding > 0) || options.FrictionSliding > frictionCoefficient)
		error('fcn_VD_tireDugoff:badFrictionSliding', 'FrictionSliding must be one number, more than 0 and at most frictionCoefficient.');
	end
	if ~isnumeric(options.SlidingSlip) || ~isscalar(options.SlidingSlip) || ~(options.SlidingSlip > 0)
		error('fcn_VD_tireDugoff:badSlidingSlip', 'SlidingSlip must be one number more than 0.');
	end
	if ~isempty(options.PneumaticTrail) && (~isnumeric(options.PneumaticTrail) || ~isscalar(options.PneumaticTrail) ...
			|| ~(options.PneumaticTrail > 0))
		error('fcn_VD_tireDugoff:badTrail', 'PneumaticTrail must be one number more than 0.');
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
slipRatios = slipRatios + zeros(size(slipAngles));   % one slip ratio for every angle, if one was given
tangentAlpha = tan(slipAngles);

% The friction at each point: one value, or (option FrictionSliding)
% falling in a straight line with the slip magnitude to the sliding value
frictionValues = frictionCoefficient*ones(size(slipAngles));
if ~isempty(options.FrictionSliding)
	slipMagnitude = sqrt(slipRatios.^2 + tangentAlpha.^2);
	fractionSlid = min(slipMagnitude/options.SlidingSlip, 1);
	frictionValues = frictionCoefficient - (frictionCoefficient - options.FrictionSliding)*fractionSlid;
end

% How far below the friction limit the linear forces are: lambda < 1 means
% the linear forces would ask for more than mu Fz, and f bends them over
linearSize = sqrt((longitudinalStiffness*slipRatios).^2 + (corneringStiffness*tangentAlpha).^2);
lambda = inf(size(slipAngles));    % no slip at all: the linear forces are zero, f = 1
hasSlip = linearSize > 0;
lambda(hasSlip) = frictionValues(hasSlip)*normalForce.*(1 - slipRatios(hasSlip))./(2*linearSize(hasSlip));
reduction = ones(size(slipAngles));
isSaturating = lambda < 1;
reduction(isSaturating) = (2 - lambda(isSaturating)).*lambda(isSaturating);

longitudinalValues = longitudinalStiffness*slipRatios./(1 - slipRatios).*reduction;
lateralValues = corneringStiffness*tangentAlpha./(1 - slipRatios).*reduction;

% The aligning moment (option): a fixed trail times Y
momentValues = [];
if ~isempty(options.PneumaticTrail)
	momentValues = options.PneumaticTrail*lateralValues;
end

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
	plot(axesHandle, slipAngles, lateralValues, 'LineWidth', 2, 'DisplayName', 'Y (lateral)');
	plot(axesHandle, slipAngles, longitudinalValues, '--', 'LineWidth', 2, 'DisplayName', 'X (longitudinal)');
	yline(axesHandle, frictionCoefficient*normalForce*[-1 1], 'k:', 'HandleVisibility', 'off');
	xlabel(axesHandle, 'Slip angle [rad]');
	ylabel(axesHandle, 'Force [N] (no sign convention)');
	title(axesHandle, sprintf('Dugoff tire, \\mu %.2f, F_z %.0f N (dotted: \\pm\\mu F_z)', frictionCoefficient, normalForce));
	legend(axesHandle, 'Location', 'best');
	% The slip angles also in degrees, on top (card #44, D187)
	fcn_VD_plotAddDegreeAxis(axesHandle, Axis='x', FigNum=-1);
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
