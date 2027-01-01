function [curves, parameters] = fcn_VD_tireFromAnchors(anchor, modelName, slipAngles, slipRatios, options)
%% fcn_VD_tireFromAnchors
% One tire model, with its parameters set from the tire physics anchors
% (fcn_VD_tireAnchors; D197, D198), evaluated in pure slip: the lateral
% force Fy and aligning moment Mz against the slip angle (no slip ratio),
% and the longitudinal force Fx against the slip ratio (no slip angle).
% Every model gets the SAME anchors, so what differs between the curves
% is the model's form, not its parameters (D197).
%
% The models are Sean's five (D203), and how each one's parameters come
% from the anchors follows his grid (D201: per model, which anchors set
% its parameters, "fit", and which a test must only find met, "check");
% fcn_VD_tireMeasureAnchors measures them all:
%
%   "linear"           Fy = -C_alpha alpha, Fx = C_x kappa,
%                      Mz = t C_alpha alpha (t: pneumatic trail).
%   "saturatedLinear"  the linear tire clipped at the PEAK force
%                      (fcn_VD_tireSaturatedLinear; D201 (a): with the
%                      slope and the peak set, where it saturates follows,
%                      1.15 mu / (C_alpha/Fz)); Mz = -t Fy with a FIXED
%                      trail, so the moment saturates and never returns to
%                      zero (D203).
%   "dugoff"           fcn_VD_tireDugoff with C_alpha, C_x and ONE friction,
%                      the sliding one (the textbook form, D245, Q311 A:
%                      the force rises toward mu Fz and never passes it,
%                      so the peak anchor is a miss by its form); Mz = -t
%                      Fy with a fixed trail (D203: its zero crossing is a
%                      miss).
%   "mfSimple"         Magic Formula, B C D E (stage 2 of
%                      fcn_VD_tireMagicFormula), every coefficient from
%                      the anchors: D = peak force; C from sliding/peak =
%                      sin(C pi/2); B from the slope B C D = stiffness; E
%                      so the peak is at the anchor's slip. Aligning
%                      moment: B and C so that Mz peaks at the anchor's
%                      MomentPeakFraction of its zero crossing and crosses
%                      zero at the anchor's angle (D217; 0.25 gives
%                      C = 2.55, near the typical 2.4 of Lesson 26), D from
%                      the slope t C_alpha, E = 0.
%   "brush"            the combined-slip brush tire of st5dof/dt7dof
%                      (fcn_VD_tireBrushForces,
%                      fcn_VD_tireBrushAligningMoments) with C_alpha,
%                      C_x, and a friction that falls with the sliding
%                      speed toward mu, so the braking curve peaks at the
%                      anchor's height (fcn_VD_tireBrush, PeakOverSliding;
%                      Svendenius 2003, eq. 4.14, p. 74), and a contact patch of length
%                      6 t, so its trail at zero slip, a/3 with a the half
%                      length, is t. It stands in for "LuGre brush type"
%                      in steady state (D199; how far that holds:
%                      Documents/Documentation_VDClass_TireAnchors.md).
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
%      N), Mz (N x 1, N-m), SlipRatio (M x 1), Fx (M x 1, N), NormalForce
%      [N].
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
%      fcn_VD_tireMagicFormula,
%      fcn_VD_tireBrush
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      anchor = fcn_VD_tireAnchors(vehicleParameters, 3757, "front");
%      curves = fcn_VD_tireFromAnchors(anchor, "mfSimple", (0:0.005:0.6)', (-0.9:0.01:0)', FigNum=1);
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
%   % * The models and their fits follow Sean's grid (D199, D201)
%   % * Sean's final scope (D203): only linear, saturated linear, Dugoff,
%   %   Magic Formula simple (mfSimple) and the brush tire. Fixed trails
%   %   for saturated linear and Dugoff; the Magic Formula stages 0, 1, 3,
%   %   the published "hard" sets, the fitted 1989 set and the
%   %   steady-state LuGre curve taken out (they are in commit be0815c)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * The Magic Formula moment's C now comes from the anchor's
%   %   MomentPeakFraction (D217, TireAnchors 6.5) instead of a fixed 2.4
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * Dugoff in its textbook form: the sliding friction alone (D245,
%   %   Q311 A; was the peak falling to sliding, D201 (c))
%   % * The brush tire gets a static friction so its peak meets anchor 6
%   %   (Svendenius 2003, eq. 4.11; D247, Q317 A), through
%   %   fcn_VD_tireBrush instead of its own copy of that code
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * The brush tire's friction falls with sliding speed (fcn_VD_tireBrush,
%   %   Svendenius 2003, eq. 4.14) in place of a static friction (Q321 A)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireFromAnchors
%   % * Comments name the shared wheel and brush-tire functions (W017)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Magic Formula "hard" and LuGre (Someday, D203)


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
	if ~isscalar(modelName) || ~ismember(modelName, allModelNames)
		error('fcn_VD_tireFromAnchors:badModel', 'modelName must be one of: %s (or "list").', strjoin(allModelNames, ', '));
	end
	requiredFields = {'NormalForce','CorneringStiffness','LongitudinalStiffness','FrictionSliding', ...
		'FrictionPeak','SlipAngleAtPeak','SlipRatioAtPeak','MomentZeroCrossing','PneumaticTrail', ...
		'AligningStiffness'};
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
		% Saturates at the PEAK (D201: it fits anchor 6); the slips where it
		% saturates follow from the slopes (D201 (a)); a fixed trail (D203)
		peakForce = anchor.FrictionPeak*Fz;
		[lateralValues, momentValues] = fcn_VD_tireSaturatedLinear(slipAngles, Ca, peakForce, ...
			PneumaticTrail=trail, FigNum=-1);
		curves.Fy = -lateralValues;
		curves.Mz = momentValues;
		curves.Fx = fcn_VD_tireSaturatedLinear(slipRatios, Cx, peakForce, FigNum=-1);
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, ...
			'SaturationForce', peakForce, 'PneumaticTrail', trail);

	case 'dugoff'
		% The textbook form (D245, Q311 A): one friction, the SLIDING one;
		% the force rises toward mu Fz and never passes it, so the peak
		% anchor is out of its reach; a fixed trail (D203)
		[~, lateralValues, momentValues] = fcn_VD_tireDugoff(slipAngles, 0, Ca, Cx, muSliding, Fz, ...
			'PneumaticTrail', trail, 'FigNum', -1);
		longitudinalValues = fcn_VD_tireDugoff(zeros(size(slipRatios)), slipRatios, Ca, Cx, muSliding, Fz, 'FigNum', -1);
		curves.Fy = -lateralValues;
		curves.Mz = momentValues;
		curves.Fx = longitudinalValues;
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, ...
			'FrictionSliding', muSliding, 'PneumaticTrail', trail);

	case 'mfSimple'
		lateralCoefficients = fcn_INTERNAL_mfForce(Ca, anchor.FrictionPeak*Fz, muSliding*Fz, anchor.SlipAngleAtPeak);
		longitudinalCoefficients = fcn_INTERNAL_mfForce(Cx, anchor.FrictionPeak*Fz, muSliding*Fz, anchor.SlipRatioAtPeak);
		momentPeakFraction = 0.25;   % D217; an anchor made before then has no such field
		if isfield(anchor, 'MomentPeakFraction')
			momentPeakFraction = anchor.MomentPeakFraction;
		end
		momentCoefficients = fcn_INTERNAL_mfMoment(anchor.AligningStiffness, anchor.MomentZeroCrossing, momentPeakFraction);
		curves.Fy = -fcn_VD_tireMagicFormula(slipAngles, lateralCoefficients, Stage=2, FigNum=-1);
		curves.Fx = fcn_VD_tireMagicFormula(slipRatios, longitudinalCoefficients, Stage=2, FigNum=-1);
		curves.Mz = fcn_VD_tireMagicFormula(slipAngles, momentCoefficients, Stage=2, FigNum=-1);
		parameters = struct('Lateral', lateralCoefficients, ...
			'Longitudinal', longitudinalCoefficients, 'Moment', momentCoefficients);

	case 'brush'
		patchLength = 6*trail;
		% Friction falling with sliding, so the braking peak meets anchor 6 (Q321 A)
		peakOverSliding = anchor.FrictionPeak/muSliding;
		[curves.Fy, curves.Mz, curves.Fx] = fcn_INTERNAL_brush(slipAngles, slipRatios, Ca, Cx, muSliding, Fz, patchLength, peakOverSliding);
		parameters = struct('CorneringStiffness', Ca, 'LongitudinalStiffness', Cx, ...
			'FrictionCoefficient', muSliding, 'ContactPatchLength', patchLength, 'PeakOverSliding', peakOverSliding);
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
	tiles = tiledlayout(figHandle, 1, 3, 'TileSpacing', 'compact');
	title(tiles, sprintf('%s, fitted to the anchors, F_z %.0f N', modelName, Fz));
	axesLateral = nexttile(tiles);
	plot(axesLateral, slipAngles, curves.Fy/Fz, 'LineWidth', 2);
	grid(axesLateral, 'on');
	xlabel(axesLateral, 'Slip angle [rad]');
	ylabel(axesLateral, 'F_y / F_z');
	axesLongitudinal = nexttile(tiles);
	plot(axesLongitudinal, slipRatios, curves.Fx/Fz, 'LineWidth', 2);
	grid(axesLongitudinal, 'on');
	xlabel(axesLongitudinal, 'Slip ratio \kappa');
	ylabel(axesLongitudinal, 'F_x / F_z');
	axesMoment = nexttile(tiles);
	plot(axesMoment, slipAngles, curves.Mz, 'LineWidth', 2);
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
% The tire models this function knows, in Sean's order (D203).
% EDIT HERE: one list in one place; a new model gets a name here and a
% case in the main switch.
modelNames = ["linear", "saturatedLinear", "dugoff", "mfSimple", "brush"];
end % Ends fcn_INTERNAL_modelNames

%% fcn_INTERNAL_brush
function [Fy, Mz, Fx] = fcn_INTERNAL_brush(slipAngles, slipRatios, Ca, Cx, mu, Fz, patchLength, peakOverSliding)
% The repo's brush tire through fcn_VD_tireBrush (the vehicle models' own
% code), with friction that falls with sliding speed so the braking curve
% peaks at peakOverSliding x the sliding force (Svendenius 2003, eq. 4.14)
lateralForces = fcn_VD_tireBrush([slipAngles zeros(size(slipAngles))], Ca, Cx, mu, Fz*ones(size(slipAngles)), ...
	PatchLengths=patchLength, PeakOverSliding=peakOverSliding, FigNum=-1);
Fy = lateralForces(:,2);   % already ISO: negative for a positive slip angle
Mz = lateralForces(:,3);
longitudinalForces = fcn_VD_tireBrush([zeros(size(slipRatios)) slipRatios], Ca, Cx, mu, Fz*ones(size(slipRatios)), ...
	PeakOverSliding=peakOverSliding, FigNum=-1);
Fx = longitudinalForces(:,1);
end % Ends fcn_INTERNAL_brush

%% fcn_INTERNAL_mfForce
function coefficients = fcn_INTERNAL_mfForce(stiffness, peakForce, slidingForce, slipAtPeak)
% The Magic Formula's B, C, D, E for a force, from the anchors:
%   D = the peak;  sin(C pi/2) = sliding/peak (C between 1 and 2);
%   B C D = the slope at zero;  E puts the peak at slipAtPeak: the peak is
%   where C arctan(B Phi) = pi/2, so B Phi(slipAtPeak) = tan(pi/(2C)).
D = peakForce;
C = 2 - (2/pi)*asin(min(slidingForce/peakForce, 1));
B = stiffness/(C*D);
BX = B*slipAtPeak;
E = (BX - tan(pi/(2*C)))/(BX - atan(BX));
coefficients = struct('B', B, 'C', C, 'D', D, 'E', E, 'Sh', 0, 'Sv', 0);
end % Ends fcn_INTERNAL_mfForce

%% fcn_INTERNAL_mfMoment
function coefficients = fcn_INTERNAL_mfMoment(aligningStiffness, zeroCrossing, peakFraction)
% The aligning moment's B, C, D (E = 0). It peaks where
% C arctan(B alpha) = pi/2 and crosses zero where C arctan(B alpha) = pi,
% so with x = B zeroCrossing: arctan(peakFraction x) = arctan(x)/2, solved
% for x (one root for peakFraction below 1/2); then C = pi/arctan(x),
% B = x/zeroCrossing, and B C D = the aligning stiffness t C_alpha (D217).
% peakFraction 0.25 gives x = 2 sqrt(2) and C = 2.55, close to the
% typical 2.4 for the moment (Lesson 26).
if peakFraction >= 0.5
	error('fcn_VD_tireFromAnchors:badMomentPeak', ...
		'The simple Magic Formula moment (E = 0) can peak only before half its zero crossing; MomentPeakFraction is %.3f.', peakFraction);
end
gapFunction = @(x) atan(peakFraction*x) - atan(x)/2;
x = fzero(gapFunction, [1E-6 1E6]);
C = pi/atan(x);
B = x/zeroCrossing;
coefficients = struct('B', B, 'C', C, 'D', aligningStiffness/(B*C), 'E', 0, 'Sh', 0, 'Sv', 0);
end % Ends fcn_INTERNAL_mfMoment
