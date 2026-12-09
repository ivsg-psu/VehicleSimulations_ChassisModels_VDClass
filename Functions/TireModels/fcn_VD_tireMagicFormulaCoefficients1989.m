function coefficients = fcn_VD_tireMagicFormulaCoefficients1989(normalForce, loadCoefficients, kind, options)
%% fcn_VD_tireMagicFormulaCoefficients1989
% The Magic Formula's load stage in its first published form (Bakker,
% Nyborg and Pacejka 1987; the 1989 coefficient set used by Racer): the
% factors B, C, D, E, Sh, Sv of fcn_VD_tireMagicFormula as functions of
% the normal force Fz. With them, the curve's peak, stiffness and
% curvature change with load.
%
% Units of this form (as published): Fz in kN inside the formulas; slip
% angle in DEGREES (lateral, moment); longitudinal slip in PERCENT
% (100 times the slip ratio); D in N (forces) or N-m (moment). The input
% here is in N and is converted to kN.
%
%   kind "lateral" (a0..a8; Lesson 26, stage 4):
%      C = a0;  D = a1 Fz^2 + a2 Fz;  B*C*D = a3 sin(a4 arctan(a5 Fz));
%      E = a6 Fz^2 + a7 Fz + a8;  Sh = Sv = 0
%   kind "longitudinal" (b0..b10; Racer page):
%      C = b0;  D = (b1 Fz + b2) Fz;  B*C*D = (b3 Fz^2 + b4 Fz) exp(-b5 Fz);
%      E = b6 Fz^2 + b7 Fz + b8;  Sh = b9 Fz + b10;  Sv = 0
%   kind "moment" (c0..c17; Racer page), with zero camber:
%      C = c0;  D = c1 Fz^2 + c2 Fz;  B*C*D = (c3 Fz^2 + c4 Fz) exp(-c5 Fz);
%      E = c7 Fz^2 + c8 Fz + c9;  Sh = c12 Fz + c13;  Sv = c16 Fz + c17
% In every case B = (B*C*D)/(C*D).
%
% Camber: VDClass has none yet, so the camber terms (c6, c10, c11, c14,
% c15) are left out; they multiply a zero camber angle.
%
% Signs: the factors are those of the published form. With positive a3
% the lateral Y is positive for a positive slip angle, so in VDClass (ISO,
% D105) Fy = -Y; Fx = +Y; Mz = +Y when D is positive.
%
% FORMAT:
%
%      coefficients = fcn_VD_tireMagicFormulaCoefficients1989(normalForce, ...
%          loadCoefficients, kind, (FigNum=...))
%
% INPUTS:
%
%      normalForce: the normal force Fz on the tire [N], one number,
%      positive.
%
%      loadCoefficients: a vector of the published coefficients, starting
%      at index 0: [a0 ... a8] (9 values) for "lateral", [b0 ... b10] (11)
%      for "longitudinal", [c0 ... c17] (18) for "moment".
%
%      kind: "lateral", "longitudinal" or "moment".
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn:
%      draw the curve with fcn_VD_tireMagicFormula. Default [].
%
% OUTPUTS:
%
%      coefficients: a structure with fields B, C, D, E, Sh, Sv, for
%      fcn_VD_tireMagicFormula(..., Stage=3), and Units (text naming the
%      units of the slip and of Y).
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      % Racer's example b0..b10 (from Genta's book), at a 4 kN load
%      bCoefficients = [1.65 0 1688 0 229 0 0 0 -10 0 0];
%      coefficients = fcn_VD_tireMagicFormulaCoefficients1989(4000, bCoefficients, "longitudinal");
%      slipPercent = (-30:0.5:30)';
%      Fx = fcn_VD_tireMagicFormula(slipPercent, coefficients, Stage=3);
%
%     See the script: script_test_fcn_VD_tireMagicFormulaCoefficients1989
%     for a full test suite.
%
% REFERENCES:
%
%      S. Brennan, "Tire Modeling 1: the Magic Tire Model", Lesson 26,
%      Vehicle Dynamics (2026), stage 4 (the lateral form).
%
%      R. van Gaal, "Pacejka's Magic Formula", Racer reference page,
%      http://www.racer.nl/reference/pacejka.htm (the longitudinal b0..b10
%      and moment c0..c17 forms, and the example b values from G. Genta,
%      Motor Vehicle Dynamics, 1997).
%
%      A. Schmeitz, "MF-Tyre/MF-Swift", TNO presentation, 2013,
%      https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf
%      (the later load form: fcn_VD_tireMagicFormulaCoefficientsMF52).
%
%      E. Bakker, L. Nyborg and H. B. Pacejka, "Tyre modelling for use in
%      vehicle dynamics studies", SAE 870421, 1987.
%
% This function was written on 2026_12_09 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMagicFormulaCoefficients1989
%   % * First write (W077, D111): the first load stage

% TO-DO:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu
% - Camber terms, when VDClass has a camber angle.

arguments
	normalForce
	loadCoefficients
	kind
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

numberNeeded = struct('lateral', 9, 'longitudinal', 11, 'moment', 18);
if flag_check_inputs
	fcn_DebugTools_checkInputsToFunctions(normalForce, 'strictlypositive_1column_of_numbers', 1);
	if ~(ischar(kind) || isstring(kind)) || ~isfield(numberNeeded, char(kind))
		error('fcn_VD_tireMagicFormulaCoefficients1989:badKind', 'kind must be "lateral", "longitudinal" or "moment".');
	end
	if ~isnumeric(loadCoefficients) || ~isvector(loadCoefficients) || numel(loadCoefficients) ~= numberNeeded.(char(kind)) ...
			|| any(~isfinite(loadCoefficients))
		error('fcn_VD_tireMagicFormulaCoefficients1989:badCoefficients', ...
			'For kind "%s", loadCoefficients must be %d finite numbers (index 0 first).', char(kind), numberNeeded.(char(kind)));
	end
end

%% Main code starts here
Fz = normalForce/1000;   % the published form uses kN
% k(n) is the published coefficient number n (the list starts at 0)
k = @(n) loadCoefficients(n+1);

switch char(kind)
	case 'lateral'
		C = k(0);
		D = k(1)*Fz^2 + k(2)*Fz;
		BCD = k(3)*sin(k(4)*atan(k(5)*Fz));
		E = k(6)*Fz^2 + k(7)*Fz + k(8);
		Sh = 0;
		Sv = 0;
		units = 'slip angle in degrees; Y in N';
	case 'longitudinal'
		C = k(0);
		D = (k(1)*Fz + k(2))*Fz;
		BCD = (k(3)*Fz^2 + k(4)*Fz)*exp(-k(5)*Fz);
		E = k(6)*Fz^2 + k(7)*Fz + k(8);
		Sh = k(9)*Fz + k(10);
		Sv = 0;
		units = 'slip in percent (100 x slip ratio); Y in N';
	case 'moment'
		C = k(0);
		D = k(1)*Fz^2 + k(2)*Fz;
		BCD = (k(3)*Fz^2 + k(4)*Fz)*exp(-k(5)*Fz);
		E = k(7)*Fz^2 + k(8)*Fz + k(9);
		Sh = k(12)*Fz + k(13);
		Sv = k(16)*Fz + k(17);
		units = 'slip angle in degrees; Y in N-m';
end

% B from the stiffness B*C*D; with no peak (C or D zero) there is no
% curve, and B is set to 0 so the formula gives 0 instead of dividing by 0
if C == 0 || D == 0
	B = 0;
else
	B = BCD/(C*D);
end

coefficients = struct('B', B, 'C', C, 'D', D, 'E', E, 'Sh', Sh, 'Sv', Sv, 'Units', units);

%% Plot the results
% Nothing to plot: draw the curve with fcn_VD_tireMagicFormula

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
