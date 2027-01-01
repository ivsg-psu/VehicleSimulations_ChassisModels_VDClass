function [curveValues, momentValues] = fcn_VD_tireSaturatedLinear(slipValues, stiffness, saturationValue, options)
%% fcn_VD_tireSaturatedLinear
% The saturated linear tire: the linear tire, cut off at the force the
% tire gives in a full skid.
%
%   Y = stiffness * X,           while |stiffness * X| <= saturationValue
%   Y = +/- saturationValue,     beyond that (same sign as X)
%
% and, when a pneumatic trail t is given, the aligning moment is the force
% times that fixed trail:
%
%   M = t * Y
%
% This is a poor model of a real tire: the real force bends over smoothly
% before its peak, and the real aligning moment falls back toward zero as
% the tire slides (the trail shrinks), while here it stays at its largest
% value. It is used anyway, mostly in control design, because it is easy
% to write into an optimization: two straight lines, or a linear model
% with a bound on the force.
%
% Signs: like fcn_VD_tireMagicFormula, this function returns Y with no
% sign convention. In VDClass (ISO, README C1, C2; D105) the lateral force
% is Fy = -Y(slip angle) and the aligning moment is Mz = +M(slip angle);
% the longitudinal force is Fx = +Y(slip). The caller sets that sign.
%
% FORMAT:
%
%      [curveValues, momentValues] = fcn_VD_tireSaturatedLinear(slipValues, ...
%          stiffness, saturationValue, (PneumaticTrail=...), (FigNum=...))
%
% INPUTS:
%
%      slipValues: N x 1 slip values X (a slip angle in rad, or a slip
%      ratio).
%
%      stiffness: the slope at zero slip, one number, 0 or more, in the
%      units of Y per unit of X (for example N/rad for a cornering
%      stiffness, or 1/rad for a cornering coefficient when Y is a force
%      divided by the normal force).
%
%      saturationValue: the largest |Y|, one number, 0 or more: the force
%      in a full skid, friction coefficient times normal force (or the
%      friction coefficient itself when Y is divided by the normal force).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      PneumaticTrail: the fixed trail t, in m, one number, 0 or more. The
%      brush tire's trail at zero slip is a/3, with a half the contact
%      patch length (Documents/Documentation_VDClass_TireCurves.md).
%      Default []: no moment is computed.
%
%      FigNum: a figure number to plot Y (and M) against X in. -1 is fast
%      mode: input checks are skipped and nothing is drawn. Default []: no
%      plot.
%
% OUTPUTS:
%
%      curveValues: N x 1, Y at each slip value.
%
%      momentValues: N x 1, M = t*Y at each slip value; empty when no
%      PneumaticTrail is given.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      slipAngles = (-0.3:0.005:0.3)';
%      [Y, M] = fcn_VD_tireSaturatedLinear(slipAngles, 10.2, 1.0, ...
%          PneumaticTrail=0.03, FigNum=1);
%      FyOverFz = -Y;   MzOverFz = M;   % ISO signs
%
%     See the script: script_test_fcn_VD_tireSaturatedLinear
%     for a full test suite.
%
% This function was written on 2026_12_09 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireSaturatedLinear
%   % * First write (W083; Sean 2026-12-09 10:06 AM: "It's simply the
%   %   linear tire up to the force value that is equivalent to full skid.
%   %   The moment diagram would come simply from the multiplication of
%   %   the lateral force times the pneumatic trail value.")
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireSaturatedLinear
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	slipValues
	stiffness
	saturationValue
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
	fcn_DebugTools_checkInputsToFunctions(slipValues, '1column_of_numbers');
	fcn_DebugTools_checkInputsToFunctions(stiffness, 'positive_1column_of_numbers', 1);
	fcn_DebugTools_checkInputsToFunctions(saturationValue, 'positive_1column_of_numbers', 1);
	if ~isempty(options.PneumaticTrail)
		fcn_DebugTools_checkInputsToFunctions(options.PneumaticTrail, 'positive_1column_of_numbers', 1);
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
% The straight line, then clipped at +/- the full-skid value
curveValues = stiffness*slipValues;
curveValues = min(max(curveValues, -saturationValue), saturationValue);

% The moment: a fixed trail times the force, so it saturates with the
% force instead of falling back toward zero
if isempty(options.PneumaticTrail)
	momentValues = [];
else
	momentValues = options.PneumaticTrail*curveValues;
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
	if isempty(momentValues)
		axesHandles = axes(figHandle);
	else
		axesHandles = [subplot(1,2,1,'Parent',figHandle) subplot(1,2,2,'Parent',figHandle)];
	end
	plot(axesHandles(1), slipValues, curveValues, 'LineWidth', 2);
	grid(axesHandles(1), 'on');
	xlabel(axesHandles(1), 'Slip X');
	ylabel(axesHandles(1), 'Y');
	title(axesHandles(1), 'Saturated linear (no sign convention)');
	if ~isempty(momentValues)
		plot(axesHandles(2), slipValues, momentValues, 'LineWidth', 2);
		grid(axesHandles(2), 'on');
		xlabel(axesHandles(2), 'Slip X');
		ylabel(axesHandles(2), 'M = t Y');
		title(axesHandles(2), sprintf('Moment, trail %.4g m', options.PneumaticTrail));
	end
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
