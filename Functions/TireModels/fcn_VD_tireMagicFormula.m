function curveValues = fcn_VD_tireMagicFormula(slipValues, coefficients, options)
%% fcn_VD_tireMagicFormula
% The Magic Formula tire curve, built up in stages, so each new term can
% be seen doing its job on the curve's shape:
%
%   Stage 0, sine:      Y = D sin(B X)
%   Stage 1, shape:     Y = D sin(C arctan(B X))
%   Stage 2, curvature: Y = D sin(C arctan(B Phi)),
%                       Phi = (1 - E) X + (E/B) arctan(B X)
%   Stage 3, shifts:    as stage 2, with X replaced by X + Sh, and Sv
%                       added to Y
%
% What each coefficient does:
%   D  the peak value of Y.
%   B  the stiffness factor: the slope at zero slip is B*D in stage 0
%      and B*C*D from stage 1 on.
%   C  the shape factor: how much of the sine is used. At large slip Y
%      settles at D sin(C pi/2), so C sets the sliding value. Typical C
%      (Lesson 26): about 1.65 for Fx, 1.30 for Fy, 2.40 for Mz.
%   E  the curvature factor: bends the curve near the peak without
%      changing the slope at zero or the peak value. E < 1.
%   Sh, Sv  horizontal and vertical shifts (ply steer, conicity,
%      rolling resistance).
% Each stage gives the stage before it when its new terms are zero
% (E = 0 gives stage 1 from stage 2; Sh = Sv = 0 gives stage 2 from
% stage 3); the test script checks this. Stage 0 is the one exception:
% it is the plain sine the formula started from.
%
% Signs: this function returns the formula's Y with no sign convention.
% In VDClass (ISO, README C1, C2; D105) the lateral force is
% Fy = -Y(slip angle) and the aligning moment is Mz = +Y(slip angle);
% the longitudinal force is Fx = +Y(slip). The caller sets that sign.
%
% The load-dependent stages (coefficients as functions of the normal
% force: the 1989 coefficient set and MF 5.2/6.x, D111) are separate
% functions, still to come (W077).
%
% FORMAT:
%
%      curveValues = fcn_VD_tireMagicFormula(slipValues, coefficients, ...
%          (Stage=...), (FigNum=...))
%
% INPUTS:
%
%      slipValues: N x 1 slip values X (a slip angle in rad, or a slip
%      ratio). The coefficient B must be in the matching units (per rad,
%      or per unit of slip).
%
%      coefficients: a structure with the fields B, C, D, and optionally
%      E, Sh, Sv (each one number; a missing E, Sh or Sv counts as 0).
%      Stage 0 uses only B and D.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Stage: 0, 1, 2 or 3, as above. Default 3 (the whole formula).
%
%      FigNum: a figure number to plot Y against X in. -1 is fast mode:
%      input checks are skipped and nothing is drawn. Default []: no
%      plot.
%
% OUTPUTS:
%
%      curveValues: N x 1, the formula's Y at each slip value.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      slipAngles = (-0.3:0.005:0.3)';
%      coefficients = struct('B', 10.2/1.3, 'C', 1.3, 'D', 1.0, 'E', -0.5);
%      FyOverFz = -fcn_VD_tireMagicFormula(slipAngles, coefficients, Stage=2, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireMagicFormula
%     for a full test suite.
%
% REFERENCES:
%
%      S. Brennan, "Tire Modeling 1: the Magic Tire Model", Lesson 26,
%      Vehicle Dynamics (2026): the stages above, in this order.
%
%      R. van Gaal, "Pacejka's Magic Formula", Racer reference page,
%      http://www.racer.nl/reference/pacejka.htm (the 1989 coefficient
%      set and MF 5.2 code).
%
%      A. Schmeitz, "MF-Tyre/MF-Swift", TNO presentation, 2013,
%      https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf
%
%      H. B. Pacejka, Tire and Vehicle Dynamics, 3rd ed.,
%      Butterworth-Heinemann, 2012, chapter 4.
%
% This function was written on 2026_12_09 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMagicFormula
%   % * First write (W077): stages 0 to 3 of the Magic Formula, from
%   %   Lesson 26 (Sean 2026-12-09 12:25 AM: each intermediate stage coded,
%   %   "as it could teach students more directly what the terms in the
%   %   model actually do in terms of the curve's shape")
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMagicFormula
%   % * TO-DO on the load stages closed: their functions are retired to
%   %   Archive (W086)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMagicFormula
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	slipValues
	coefficients struct
	options.Stage = 3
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
	if ~isscalar(options.Stage) || ~ismember(options.Stage, [0 1 2 3])
		error('fcn_VD_tireMagicFormula:badStage', 'Stage must be 0, 1, 2 or 3.');
	end
	requiredFields = {'B','D'};
	if options.Stage >= 1
		requiredFields = {'B','C','D'};
	end
	missingFields = requiredFields(~isfield(coefficients, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_tireMagicFormula:missingCoefficients', ...
			'coefficients is missing the field(s): %s.', strjoin(missingFields, ', '));
	end
	allFields = {'B','C','D','E','Sh','Sv'};
	for ith_field = 1:numel(allFields)
		thisField = allFields{ith_field};
		if isfield(coefficients, thisField)
			thisValue = coefficients.(thisField);
			if ~isnumeric(thisValue) || ~isscalar(thisValue) || ~isfinite(thisValue)
				error('fcn_VD_tireMagicFormula:badCoefficient', 'coefficients.%s must be one finite number.', thisField);
			end
		end
	end
	if isfield(coefficients, 'E') && coefficients.E >= 1
		error('fcn_VD_tireMagicFormula:badCurvature', 'coefficients.E must be less than 1.');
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
B = coefficients.B;
D = coefficients.D;
C = fcn_INTERNAL_fieldOrZero(coefficients, 'C');
E = fcn_INTERNAL_fieldOrZero(coefficients, 'E');
Sh = fcn_INTERNAL_fieldOrZero(coefficients, 'Sh');
Sv = fcn_INTERNAL_fieldOrZero(coefficients, 'Sv');

switch options.Stage
	case 0
		% The plain sine: right peak and slope, but it falls back to zero
		% (and below) at large slip
		curveValues = D*sin(B*slipValues);
	case 1
		% The shape factor C: arctan squeezes all slip into +/- pi/2, so the
		% sine never runs past C*pi/2
		curveValues = D*sin(C*atan(B*slipValues));
	case 2
		curveValues = D*sin(C*atan(B*fcn_INTERNAL_curvedSlip(slipValues, B, E)));
	case 3
		shiftedSlip = slipValues + Sh;
		curveValues = D*sin(C*atan(B*fcn_INTERNAL_curvedSlip(shiftedSlip, B, E))) + Sv;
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
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, slipValues, curveValues, 'LineWidth', 2, ...
		'DisplayName', sprintf('Stage %d', options.Stage));
	xlabel(axesHandle, 'Slip X');
	ylabel(axesHandle, 'Y');
	title(axesHandle, 'Magic Formula (no sign convention)');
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

%% fcn_INTERNAL_fieldOrZero
function fieldValue = fcn_INTERNAL_fieldOrZero(coefficients, fieldName)
% A coefficient that was not given counts as zero
fieldValue = 0;
if isfield(coefficients, fieldName) && ~isempty(coefficients.(fieldName))
	fieldValue = coefficients.(fieldName);
end
end % Ends fcn_INTERNAL_fieldOrZero

%% fcn_INTERNAL_curvedSlip
function curvedSlip = fcn_INTERNAL_curvedSlip(slipValues, B, E)
% Phi = (1 - E) X + (E/B) arctan(B X). Near zero slip arctan(B X) is
% about B X, so Phi is about X: the slope at zero is unchanged by E.
% With B = 0 the formula gives 0 everywhere, so Phi does not matter.
if B == 0
	curvedSlip = slipValues;
else
	curvedSlip = (1 - E)*slipValues + (E/B)*atan(B*slipValues);
end
end % Ends fcn_INTERNAL_curvedSlip
