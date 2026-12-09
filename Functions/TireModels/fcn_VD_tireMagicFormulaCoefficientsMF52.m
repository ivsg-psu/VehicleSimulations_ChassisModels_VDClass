function coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(normalForce, tireParameters, kind, options)
%% fcn_VD_tireMagicFormulaCoefficientsMF52
% The Magic Formula's load stage in its later form (MF-Tyre 5.2, the
% basis of today's MF 6.x): the factors B, C, D, E, Sh, Sv of
% fcn_VD_tireMagicFormula as functions of the normal force, through the
% normalized load increment
%
%      dfz = (Fz - Fz0)/Fz0,    Fz0 the tire's nominal load.
%
% Pure slip only (no combined slip), zero camber, and all scaling
% factors (lambda) equal to 1. Units are SI: slip ratio (not percent),
% slip angle in rad, forces in N.
%
%   kind "longitudinal":
%      C = pCx1;  mu = pDx1 + pDx2 dfz;  D = mu Fz;
%      B*C*D = Kx = Fz (pKx1 + pKx2 dfz) exp(pKx3 dfz);
%      E = pEx1 + pEx2 dfz + pEx3 dfz^2   (at most 1);
%      Sh = pHx1 + pHx2 dfz;  Sv = Fz (pVx1 + pVx2 dfz)
%   kind "lateral":
%      C = pCy1;  mu = pDy1 + pDy2 dfz;  D = mu Fz;
%      B*C*D = Ky = pKy1 Fz0 sin(2 arctan(Fz/(pKy2 Fz0)));
%      E = pEy1 + pEy2 dfz   (at most 1);
%      Sh = pHy1 + pHy2 dfz;  Sv = Fz (pVy1 + pVy2 dfz)
% In both B = (B*C*D)/(C*D). The cornering stiffness Ky rises with load
% and levels off (its peak, pKy1 Fz0, comes at Fz = pKy2 Fz0); the friction
% coefficient falls with load when pDx2, pDy2 are negative.
%
% Not here yet: the terms that depend on the sign of the slip (pEx4,
% pEy3) and the aligning moment, whose MF 5.2 form is a trail times the
% lateral force plus a residual moment and needs its own q-coefficients.
% A parameter set with pEx4 or pEy3 not zero is refused.
%
% Signs: the factors carry the sign convention of the parameter set.
% MF-Tyre sets are usually in "adapted ISO", where pKy1 is negative, so
% Y is the lateral force Fy directly (negative for a positive slip
% angle), as in VDClass's ISO convention (D105). Check each set.
%
% FORMAT:
%
%      coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(normalForce, ...
%          tireParameters, kind, (FigNum=...))
%
% INPUTS:
%
%      normalForce: the normal force Fz on the tire [N], one number,
%      positive.
%
%      tireParameters: a structure with FNOMIN (Fz0 [N]) and the
%      coefficients by their MF-Tyre names (PCX1, PDX1, ... for
%      "longitudinal"; PCY1, PDY1, ... for "lateral"). A missing
%      coefficient counts as 0, except PCX1/PCY1, PDX1/PDY1 and
%      PKX1/PKY1, PKY2, which are needed.
%
%      kind: "longitudinal" or "lateral".
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn.
%      Default [].
%
% OUTPUTS:
%
%      coefficients: a structure with fields B, C, D, E, Sh, Sv, for
%      fcn_VD_tireMagicFormula(..., Stage=3), and Units.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      tireParameters = struct('FNOMIN', 4000, 'PCX1', 1.5676, 'PDX1', 1.1887, ...
%          'PDX2', -0.0665, 'PKX1', 21.13, 'PKX2', 0.3673);
%      coefficients = fcn_VD_tireMagicFormulaCoefficientsMF52(5000, tireParameters, "longitudinal");
%      Fx = fcn_VD_tireMagicFormula((-0.3:0.005:0.3)', coefficients, Stage=3);
%
%     See the script: script_test_fcn_VD_tireMagicFormulaCoefficientsMF52
%     for a full test suite.
%
% REFERENCES:
%
%      A. Schmeitz, "MF-Tyre/MF-Swift", TNO presentation, 2013,
%      https://publications.tno.nl/publication/34606988/ORSVMS/schmeitz-2013-mftyre-presentatie.pdf
%      (the pure longitudinal equations with dfz, and a fitted set).
%
%      R. van Gaal, "Pacejka's Magic Formula", Racer reference page,
%      http://www.racer.nl/reference/pacejka.htm (MF 5.2 source code for
%      Fx, Fy and Mz).
%
%      H. B. Pacejka, Tire and Vehicle Dynamics, 3rd ed.,
%      Butterworth-Heinemann, 2012, chapter 4 and Appendix 3.
%
%      S. Brennan, "Tire Modeling 1: the Magic Tire Model", Lesson 26,
%      Vehicle Dynamics (2026) (the stages before the load stage).
%
% This function was written on 2026_12_09 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireMagicFormulaCoefficientsMF52
%   % * First write (W077, D111): the second load stage, pure slip

% TO-DO:
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu
% - The aligning moment (trail and residual moment, q-coefficients).
% - Slip-sign terms pEx4, pEy3 (E then differs on the two sides).
% - Camber, combined slip, scaling factors.

arguments
	normalForce
	tireParameters struct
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

if flag_check_inputs
	fcn_DebugTools_checkInputsToFunctions(normalForce, 'strictlypositive_1column_of_numbers', 1);
	if ~(ischar(kind) || isstring(kind)) || ~ismember(char(kind), {'longitudinal','lateral'})
		error('fcn_VD_tireMagicFormulaCoefficientsMF52:badKind', 'kind must be "longitudinal" or "lateral".');
	end
	if strcmp(char(kind), 'longitudinal')
		requiredFields = {'FNOMIN','PCX1','PDX1','PKX1'};
		signTerm = 'PEX4';
	else
		requiredFields = {'FNOMIN','PCY1','PDY1','PKY1','PKY2'};
		signTerm = 'PEY3';
	end
	missingFields = requiredFields(~isfield(tireParameters, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_tireMagicFormulaCoefficientsMF52:missingParameters', ...
			'tireParameters is missing: %s.', strjoin(missingFields, ', '));
	end
	if tireParameters.FNOMIN <= 0
		error('fcn_VD_tireMagicFormulaCoefficientsMF52:badNominalLoad', 'FNOMIN must be positive.');
	end
	if isfield(tireParameters, signTerm) && tireParameters.(signTerm) ~= 0
		error('fcn_VD_tireMagicFormulaCoefficientsMF52:signTermNotSupported', ...
			'%s is not zero: the slip-sign term is not supported yet (TO-DO).', signTerm);
	end
end

%% Main code starts here
Fz = normalForce;
Fz0 = tireParameters.FNOMIN;
dfz = (Fz - Fz0)/Fz0;
p = @(name) fcn_INTERNAL_parameterOrZero(tireParameters, name);

switch char(kind)
	case 'longitudinal'
		C = p('PCX1');
		mu = p('PDX1') + p('PDX2')*dfz;
		D = mu*Fz;
		BCD = Fz*(p('PKX1') + p('PKX2')*dfz)*exp(p('PKX3')*dfz);
		E = min(p('PEX1') + p('PEX2')*dfz + p('PEX3')*dfz^2, 1);
		Sh = p('PHX1') + p('PHX2')*dfz;
		Sv = Fz*(p('PVX1') + p('PVX2')*dfz);
		units = 'slip ratio; Y in N';
	case 'lateral'
		C = p('PCY1');
		mu = p('PDY1') + p('PDY2')*dfz;
		D = mu*Fz;
		BCD = p('PKY1')*Fz0*sin(2*atan(Fz/(p('PKY2')*Fz0)));
		E = min(p('PEY1') + p('PEY2')*dfz, 1);
		Sh = p('PHY1') + p('PHY2')*dfz;
		Sv = Fz*(p('PVY1') + p('PVY2')*dfz);
		units = 'slip angle in rad; Y in N';
end

% B from the stiffness B*C*D. A near-zero C*D is guarded as in the Racer
% MF 5.2 code ("Low velocity trouble"): 0.001 is added to it
if abs(C*D) < 1E-3
	B = BCD/(C*D + 1E-3);
else
	B = BCD/(C*D);
end

% fcn_VD_tireMagicFormula needs E below 1; the published limiter is E <= 1
E = min(E, 1 - eps);

coefficients = struct('B', B, 'C', C, 'D', D, 'E', E, 'Sh', Sh, 'Sv', Sv, 'Units', units);

%% Plot the results
% Nothing to plot: draw the curve with fcn_VD_tireMagicFormula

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

%% fcn_INTERNAL_parameterOrZero
function parameterValue = fcn_INTERNAL_parameterOrZero(tireParameters, parameterName)
% A coefficient the parameter set does not give counts as zero
parameterValue = 0;
if isfield(tireParameters, parameterName) && ~isempty(tireParameters.(parameterName))
	parameterValue = tireParameters.(parameterName);
end
end % Ends fcn_INTERNAL_parameterOrZero
