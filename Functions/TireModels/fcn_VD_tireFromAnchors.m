function [curves, parameters] = fcn_VD_tireFromAnchors(anchor, modelName, slipAngles, slipRatios, options)
%% fcn_VD_tireFromAnchors
% One tire model, with its parameters set from the tire physics anchors
% (fcn_VD_tireAnchors; D197, D198), evaluated in pure slip: the lateral
% force Fy and aligning moment Mz against the slip angle (no slip ratio),
% and the longitudinal force Fx against the slip ratio (no slip angle).
% Every model gets the SAME anchors, so what differs between the curves
% is the model's form, not its parameters (D197).
%
% How each model's parameters come from the anchors (each model is given
% the anchors it has room for; the rest it misses, and
% fcn_VD_tireMeasureAnchors says by how much):
%
%   "linear"           Fy = -C_alpha alpha, Fx = C_x kappa,
%                      Mz = t C_alpha alpha (t: pneumatic trail).
%   "saturatedLinear"  the linear tire clipped at the SLIDING force mu Fz
%                      (fcn_VD_tireSaturatedLinear), Mz = -t Fy.
%   "brush"            the combined-slip brush tire of st5dof/dt7dof
%                      (fcn_VD_st5dofTireForcesBrush,
%                      fcn_VD_dt7dofAligningMomentsBrush) with C_alpha,
%                      C_x, ONE friction coefficient (sliding mu) and a
%                      contact patch of length 6 t, so its trail at zero
%                      slip, a/3 with a the half length, is t.
%   "dugoff"           fcn_VD_tireDugoff with C_alpha, C_x and sliding mu;
%                      no aligning moment.
%   "mfSine", "mfShape", "mfCurvature", "mfShifts"
%                      the Magic Formula stages 0 to 3
%                      (fcn_VD_tireMagicFormula). D = peak force; C from
%                      sliding/peak = sin(C pi/2); B from the slope
%                      B C D = stiffness; E (stage 2 and 3) so the peak is
%                      at the anchor's slip; the shifts of stage 3 are 0
%                      (any shift breaks the zero-slip anchor). Stage 0
%                      uses only B and D. Aligning moment: C = 2.4
%                      (typical, Lesson 26), B so that Mz crosses zero at
%                      the anchor's angle, D from the slope t C_alpha;
%                      E = 0 (stage 0: D sin(B alpha), B = pi/angle).
%   "mf1989"           the 1989 load form of the lateral force
%                      (fcn_VD_tireMagicFormulaCoefficients1989), ONE set
%                      of coefficients a0..a8 for every load, fitted to
%                      the anchors over loads 0.1 to 1.2 x rated: a0 = C,
%                      a1 = 0 and a2 = peak friction (D = mu_peak Fz),
%                      a3..a5 by least squares to C_alpha(Fz), a6..a8 by a
%                      quadratic through the E each load needs. Lateral
%                      force only.
%
% Signs: ISO (README C1, C2; D105): Fy = -C_alpha alpha and
% Mz = +t C_alpha alpha near zero; Fx = +C_x kappa.
%
% FORMAT:
%
%      [curves, parameters] = fcn_VD_tireFromAnchors(anchor, modelName, ...
%          slipAngles, slipRatios, (FigNum=...))
%
%      modelNames = fcn_VD_tireFromAnchors([], "list")
%
% INPUTS:
%
%      anchor: ONE element of the output of fcn_VD_tireAnchors.
%
%      modelName: one of the names above (the list is the EDIT HERE block
%      in fcn_INTERNAL_modelNames). "list" returns the names instead.
%
%      slipAngles: N x 1 slip angles, in rad, each between -pi/2 and pi/2.
%
%      slipRatios: M x 1 slip ratios kappa = (R omega - V)/V, each above
%      -1 (-1 is a locked wheel).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to draw the three curves in. -1 is fast
%      mode: input checks are skipped and nothing is drawn. Default []:
%      no plot.
%
% OUTPUTS:
%
%      curves: a structure with fields Name, SlipAngle (N x 1), Fy (N x 1,
%      N), Mz (N x 1, N-m; empty if the model has no moment), SlipRatio
%      (M x 1), Fx (M x 1, N; empty if the model has no longitudinal
%      force), NormalForce [N].
%
%      parameters: a structure with the parameters the model was given
%      (its fields differ by model).
%
%      With modelName "list", curves is a string array of the model names
%      and parameters is empty.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_tireSaturatedLinear, fcn_VD_tireDugoff,
%      fcn_VD_tireMagicFormula, fcn_VD_tireMagicFormulaCoefficients1989,
%      fcn_VD_st5dofTireForcesBrush, fcn_VD_dt7dofAligningMomentsBrush
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      anchor = fcn_VD_tireAnchors(vehicleParameters, 3757, "front");
%      curves = fcn_VD_tireFromAnchors(anchor, "mfCurvature", (0:0.005:0.6)', (-0.9:0.01:0)', FigNum=1);
%
%     See the script: script_test_fcn_VD_tireFromAnchors
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * First write (card #2, D197, D198): every tire model in the repo
%   %   with its parameters set from the same anchors

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - MF 5.2 (fcn_VD_tireMagicFormulaCoefficientsMF52) fitted to the
%   % anchors, and the 1989 form's longitudinal force and moment
% - LuGre, once the repo has a LuGre tire


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	anchor
	modelName
	slipAngles = []
	slipRatios = []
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

modelName = string(modelName);
allModelNames = fcn_INTERNAL_modelNames();
if modelName == "list"
	curves = allModelNames;
	parameters = [];
	return
end

if flag_check_inputs
	if ~isscalar(modelName) || ~ismember(modelName, allModelNames)
		error('fcn_VD_tireFromAnchors:badModel', 'modelName must be one of: %s (or "list").', strjoin(allModelNames, ', '));
	end
	requiredFields = {'NormalForce','CorneringStiffness','LongitudinalStiffness','FrictionSliding', ...
		'FrictionPeak','SlipAngleAtPeak','SlipRatioAtPeak','MomentZeroCrossing','PneumaticTrail', ...
		'AligningStiffness','RatedLoad','CorneringCoefficientOfLoad'};
	if ~isstruct(anchor) || ~isscalar(anchor) || any(~isfield(anchor, requiredFields))
		error('fcn_VD_tireFromAnchors:badAnchor', 'anchor must be ONE element of the output of fcn_VD_tireAnchors.');
	end
	fcn_DebugTools_checkInputsToFunctions(slipAngles, '1column_of_numbers');
	fcn_DebugTools_checkInputsToFunctions(slipRatios, '1column_of_numbers');
	if any(abs(slipAngles) >= pi/2)
		error('fcn_VD_tireFromAnchors:slipAngles', 'Every slip angle must be between -pi/2 and pi/2 (rad).');
	end
	if any(slipRatios <= -1)
		error('fcn_VD_tireFromAnchors:slipRatios', 'Every slip ratio must be above -1 (-1 is a locked wheel).');
	end
end

%% Main code starts here
Fz = anchor.NormalForce;
Ca = anchor.CorneringStiffness;
Cx = anchor.LongitudinalStiffness;
muSliding = anchor.FrictionSliding;
trail = anchor.PneumaticTrail;

curves = struct('Name', modelName, 'SlipAngle', slipAngles, 'Fy', [], 'Mz', [], ...
	'SlipRatio', slipRatios, 'Fx', [], 'NormalForce', Fz);
parameters = struct();

switch char(modelName)
	case 'linear'
		curves.Fy = -Ca*slipAngles;
		curves.Mz = trail*Ca*slipAngles;
		curves.Fx = Cx*slipRatios;
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, 'PneumaticTrail', trail);

	case 'saturatedLinear'
		[lateralValues, momentValues] = fcn_VD_tireSaturatedLinear(slipAngles, Ca, muSliding*Fz, ...
			PneumaticTrail=trail, FigNum=-1);
		curves.Fy = -lateralValues;
		curves.Mz = momentValues;
		curves.Fx = fcn_VD_tireSaturatedLinear(slipRatios, Cx, muSliding*Fz, FigNum=-1);
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, ...
			'SaturationForce', muSliding*Fz, 'PneumaticTrail', trail);

	case 'brush'
		patchLength = 6*trail;
		[curves.Fy, curves.Mz, curves.Fx] = fcn_INTERNAL_brush(slipAngles, slipRatios, Ca, Cx, muSliding, Fz, patchLength);
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, ...
			'FrictionCoefficient', muSliding, 'ContactPatchLength', patchLength, 'FrictionRatio', 1);

	case 'dugoff'
		[~, lateralValues] = fcn_VD_tireDugoff(slipAngles, 0, Ca, Cx, muSliding, Fz, FigNum=-1);
		longitudinalValues = fcn_VD_tireDugoff(zeros(size(slipRatios)), slipRatios, Ca, Cx, muSliding, Fz, FigNum=-1);
		curves.Fy = -lateralValues;
		curves.Fx = longitudinalValues;
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, 'FrictionCoefficient', muSliding);

	case {'mfSine','mfShape','mfCurvature','mfShifts'}
		stage = find(strcmp(char(modelName), {'mfSine','mfShape','mfCurvature','mfShifts'})) - 1;
		lateralCoefficients = fcn_INTERNAL_mfForce(Ca, anchor.FrictionPeak*Fz, muSliding*Fz, anchor.SlipAngleAtPeak, stage);
		longitudinalCoefficients = fcn_INTERNAL_mfForce(Cx, anchor.FrictionPeak*Fz, muSliding*Fz, anchor.SlipRatioAtPeak, stage);
		momentCoefficients = fcn_INTERNAL_mfMoment(anchor.AligningStiffness, anchor.MomentZeroCrossing, stage);
		curves.Fy = -fcn_VD_tireMagicFormula(slipAngles, lateralCoefficients, Stage=stage, FigNum=-1);
		curves.Fx = fcn_VD_tireMagicFormula(slipRatios, longitudinalCoefficients, Stage=stage, FigNum=-1);
		curves.Mz = fcn_VD_tireMagicFormula(slipAngles, momentCoefficients, Stage=stage, FigNum=-1);
		parameters = struct('Stage', stage, 'Lateral', lateralCoefficients, ...
			'Longitudinal', longitudinalCoefficients, 'Moment', momentCoefficients);

	case 'mf1989'
		loadCoefficients = fcn_INTERNAL_fit1989(anchor);
		coefficients = fcn_VD_tireMagicFormulaCoefficients1989(Fz, loadCoefficients, "lateral", FigNum=-1);
		% The 1989 form takes the slip angle in degrees
		curves.Fy = -fcn_VD_tireMagicFormula(slipAngles*180/pi, coefficients, Stage=3, FigNum=-1);
		parameters = struct('LoadCoefficients', loadCoefficients, 'AtThisLoad', coefficients);
end

%% Plot the results
flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 1, 3, 'TileSpacing', 'compact');
	title(tiles, sprintf('%s, fitted to the anchors, F_z %.0f N', modelName, Fz));
	axesLateral = nexttile(tiles);
	plot(axesLateral, slipAngles, curves.Fy/Fz, 'LineWidth', 2);
	grid(axesLateral, 'on');
	xlabel(axesLateral, 'Slip angle [rad]');
	ylabel(axesLateral, 'F_y / F_z');
	axesLongitudinal = nexttile(tiles);
	if ~isempty(curves.Fx)
		plot(axesLongitudinal, slipRatios, curves.Fx/Fz, 'LineWidth', 2);
	end
	grid(axesLongitudinal, 'on');
	xlabel(axesLongitudinal, 'Slip ratio \kappa');
	ylabel(axesLongitudinal, 'F_x / F_z');
	axesMoment = nexttile(tiles);
	if ~isempty(curves.Mz)
		plot(axesMoment, slipAngles, curves.Mz, 'LineWidth', 2);
	end
	grid(axesMoment, 'on');
	xlabel(axesMoment, 'Slip angle [rad]');
	ylabel(axesMoment, 'M_z [N m]');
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

%% fcn_INTERNAL_modelNames
function modelNames = fcn_INTERNAL_modelNames()
% The tire models this function knows, in the order they are compared.
% EDIT HERE: one list in one place; a new model gets a name here and a
% case in the main switch.
modelNames = ["linear", "saturatedLinear", "brush", "dugoff", ...
	"mfSine", "mfShape", "mfCurvature", "mfShifts", "mf1989"];
end % Ends fcn_INTERNAL_modelNames

%% fcn_INTERNAL_brush
function [Fy, Mz, Fx] = fcn_INTERNAL_brush(slipAngles, slipRatios, Ca, Cx, mu, Fz, patchLength)
% The repo's brush tire, called as the vehicle models call it. Those
% functions take one value per wheel (2 for st5dof, 4 for dt7dof), so the
% slips are fed through two (or four) at a time.
pairVehicle = struct('Ca', [Ca; Ca], 'Cx', [Cx; Cx]);
quadVehicle = struct('Ca', Ca*ones(4,1), 'contact_patch_length', patchLength*ones(4,1), 'friction_ratio', 1);

Fy = zeros(size(slipAngles));
for ith_pair = 1:2:numel(slipAngles)
	indices = min([ith_pair; ith_pair+1], numel(slipAngles));
	tireForce = fcn_VD_st5dofTireForcesBrush(slipAngles(indices), [0; 0], [Fz; Fz], [mu; mu], pairVehicle);
	Fy(indices) = tireForce(:,2);   % already ISO: negative for a positive slip angle
end

Fx = zeros(size(slipRatios));
for ith_pair = 1:2:numel(slipRatios)
	indices = min([ith_pair; ith_pair+1], numel(slipRatios));
	tireForce = fcn_VD_st5dofTireForcesBrush([0; 0], slipRatios(indices), [Fz; Fz], [mu; mu], pairVehicle);
	Fx(indices) = tireForce(:,1);
end

Mz = zeros(size(slipAngles));
for ith_quad = 1:4:numel(slipAngles)
	indices = min(ith_quad + (0:3)', numel(slipAngles));
	Mz(indices) = fcn_VD_dt7dofAligningMomentsBrush(slipAngles(indices), Fz*ones(4,1), mu*ones(4,1), quadVehicle);
end
end % Ends fcn_INTERNAL_brush

%% fcn_INTERNAL_mfForce
function coefficients = fcn_INTERNAL_mfForce(stiffness, peakForce, slidingForce, slipAtPeak, stage)
% The Magic Formula's B, C, D, E for a force, from the anchors:
%   D = the peak;  sin(C pi/2) = sliding/peak (C between 1 and 2);
%   B C D = the slope at zero;  E puts the peak at slipAtPeak: the peak is
%   where C arctan(B Phi) = pi/2, so B Phi(slipAtPeak) = tan(pi/(2C)).
% Stage 0 (D sin(B X)) has no C: B D = the slope.
D = peakForce;
if stage == 0
	coefficients = struct('B', stiffness/D, 'D', D);
	return
end
C = 2 - (2/pi)*asin(min(slidingForce/peakForce, 1));
B = stiffness/(C*D);
coefficients = struct('B', B, 'C', C, 'D', D, 'E', 0, 'Sh', 0, 'Sv', 0);
if stage >= 2
	BX = B*slipAtPeak;
	coefficients.E = (BX - tan(pi/(2*C)))/(BX - atan(BX));
end
end % Ends fcn_INTERNAL_mfForce

%% fcn_INTERNAL_mfMoment
function coefficients = fcn_INTERNAL_mfMoment(aligningStiffness, zeroCrossing, stage)
% The aligning moment's B, C, D (E = 0): it crosses zero where
% C arctan(B alpha) = pi, so B = tan(pi/C)/zeroCrossing; and
% B C D = the aligning stiffness t C_alpha. C = 2.4 is the typical value
% for the moment (Lesson 26; fcn_VD_tireMagicFormula's header). Stage 0,
% D sin(B alpha), crosses zero at B alpha = pi.
if stage == 0
	B = pi/zeroCrossing;
	coefficients = struct('B', B, 'D', aligningStiffness/B);
	return
end
C = 2.4;
B = tan(pi/C)/zeroCrossing;
coefficients = struct('B', B, 'C', C, 'D', aligningStiffness/(B*C), 'E', 0, 'Sh', 0, 'Sv', 0);
end % Ends fcn_INTERNAL_mfMoment

%% fcn_INTERNAL_fit1989
function loadCoefficients = fcn_INTERNAL_fit1989(anchor)
% One set a0..a8 of the 1989 lateral form for every load, fitted to the
% anchors over 0.1 to 1.2 x the rated load. The form uses Fz in kN and
% the slip angle in degrees, so the stiffness is in N/deg.
loadsN = linspace(0.1, 1.2, 45)'*anchor.RatedLoad;
loadsKN = loadsN/1000;
stiffnessPerDegree = anchor.CorneringCoefficientOfLoad(loadsN).*loadsN*pi/180;

% Peak and sliding: both straight lines through zero in Fz, so C is the
% same at every load and D = mu_peak Fz (a1 = 0, a2 = 1000 mu_peak)
C = 2 - (2/pi)*asin(anchor.FrictionSliding/anchor.FrictionPeak);
a1 = 0;
a2 = 1000*anchor.FrictionPeak;

% B C D = a3 sin(a4 arctan(a5 Fz)): least squares on the relative error,
% from a start where the stiffness would peak at twice the rated load
startGuess = [max(stiffnessPerDegree)*1.5, 2, 1/(2*anchor.RatedLoad/1000)];
stiffnessModel = @(a, Fz) a(1)*sin(a(2)*atan(a(3)*Fz));
relativeError = @(a) sum(((stiffnessModel(a, loadsKN) - stiffnessPerDegree)./stiffnessPerDegree).^2);
searchOptions = optimset('Display', 'off', 'MaxFunEvals', 20000, 'MaxIter', 20000, 'TolX', 1E-10, 'TolFun', 1E-14);
fittedStiffness = fminsearch(relativeError, startGuess, searchOptions);

% E at each load, so the peak is at the anchor's slip angle (in degrees),
% then a quadratic in Fz through them
D = a2*loadsKN;
B = stiffnessModel(fittedStiffness, loadsKN)./(C*D);
BX = B*anchor.SlipAngleAtPeak*180/pi;
neededE = (BX - tan(pi/(2*C)))./(BX - atan(BX));
quadraticE = polyfit(loadsKN, neededE, 2);

loadCoefficients = [C, a1, a2, fittedStiffness, quadraticE];
end % Ends fcn_INTERNAL_fit1989
