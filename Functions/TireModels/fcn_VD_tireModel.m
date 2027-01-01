function [tireForces, nextTireStates, tireOutputs] = fcn_VD_tireModel(tireModelName, tireSlips, normalForces, ...
	frictionCoefficients, tireParameters, options)
%% fcn_VD_tireModel
% The tire models' one interface: one function, the tire family chosen
% by name (Documents/Documentation_VDClass_TireModels.md, sections 2 to
% 4; D204). A vehicle model, a homework or a demo gives the slips, normal
% forces and friction of N tires (one row per tire) and gets back each
% tire's [Fx Fy Mz]; changing the family is changing one name.
%
% The families (the EDIT HERE block in fcn_INTERNAL_families), each with
% its parameters set as in the tire anchors (Documents/
% Documentation_VDClass_TireAnchors.md; D201, D203):
%
%   "linear"         Fx = C_x kappa, Fy = -C_alpha alpha, Mz = -t Fy.
%                    No friction limit (fcn_VD_tireLinear).
%   "saturatedLinear" the linear forces, cut back to the friction circle
%                    of radius (peak friction) Fz; Mz = -t Fy with a fixed
%                    trail (fcn_VD_tireSaturatedLinear's form, D203).
%   "dugoff"         Dugoff, Fancher and Segel (fcn_VD_tireDugoff), combined
%                    slip, the textbook form: the sliding friction alone
%                    (D245), so the force rises toward mu Fz and never
%                    passes it; Mz = -t Fy, fixed trail.
%   "magicFormula"   the simple Magic Formula, B C D E from the anchors, in
%                    pure slip (fcn_VD_tireFromAnchors "mfSimple"); with
%                    both slips, Bakker's 1989 method (Svendenius 2003,
%                    pp. 48-49): the force peaks, falls toward sliding, and
%                    turns to point against the sliding velocity.
%   "brush"          the combined-slip brush tire (fcn_VD_tireBrush: the
%                    vehicle models' own brush code); the road's mu slides,
%                    the friction is higher at low sliding speed, so the
%                    braking curve peaks at PeakOverSliding x mu Fz
%                    (Svendenius 2003, eq. 4.14, p. 74). The contact patch
%                    is 6 t long, so its trail is t.
%
% The stiffnesses follow the load (D198, D204): C_alpha = c(Fz) Fz, with
% c(Fz) from fcn_VD_tireLoadSensitivity (flat at low load, falling in a
% straight line to RatedLoadFraction of it at RatedLoad); C_x = (C_x/Fz) Fz.
%
% FORMAT:
%
%      tireInfo  = fcn_VD_tireModel(tireModelName)     % what a family needs
%      allModels = fcn_VD_tireModel('list')            % the family names
%
%      [tireForces, nextTireStates, tireOutputs] = fcn_VD_tireModel(tireModelName, ...
%          tireSlips, normalForces, frictionCoefficients, tireParameters, ...
%          (TireStates=...), (DeltaT=...), (FigNum=...))
%
% INPUTS:
%
%      tireModelName: one of the names above.
%
%      tireSlips: N x 2, [slipAngle slipRatio] for each tire: alpha in rad
%      (between -pi/2 and pi/2), kappa = (R omega - V)/V (above -1;
%      positive when driving). Rows: front, rear (single track) or FL RL
%      RR FR (double track, README C5); the function takes any N.
%
%      normalForces: N x 1, Fz [N] on each tire. Fz <= 0 (in the air)
%      gives zero force.
%
%      frictionCoefficients: N x 1 (or one number), the road's friction
%      mu under each tire: the SLIDING friction. The peak is
%      PeakOverSliding x mu.
%
%      tireParameters: a structure (one for every tire) or an N x 1
%      structure array (one per tire), with the fields the family's
%      ParameterNames list (from tireInfo):
%          CorneringCoefficient [1/rad], LongitudinalStiffnessCoefficient
%          [-], LoadSensitivityStart [N], RatedLoad [N], RatedLoadFraction
%          [-], PneumaticTrail [m], PeakOverSliding [-], SlipAngleAtPeak
%          [rad], SlipRatioAtPeak [-], MomentZeroCrossing [rad].
%      The vehicle file holds them as vehicleParameters.TireFront and
%      .TireRear (D205).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      TireStates: N x NumStates, the states the last call returned. None
%      of these families has states (N x 0); kept for LuGre later.
%      Default [].
%
%      DeltaT: the time step [s], for families with states. Default [].
%
%      FigNum: a figure number to draw each tire's force in the friction
%      circle. -1 is fast mode: input checks are skipped and nothing is
%      drawn. Default []: no plot.
%
% OUTPUTS:
%
%      tireForces: N x 3, [Fx Fy Mz] in each tire's own axes (ISO, README
%      C1; D105) [N, N, N-m].
%
%      nextTireStates: N x 0 (no family here has states).
%
%      tireOutputs: a structure with CorneringStiffness (N x 1, C_alpha
%      after the load rule, N/rad), FrictionUsed (N x 1, |[Fx Fy]|/(mu Fz):
%      1 at the sliding force, up to PeakOverSliding at the peak) and
%      IsSliding (N x 1, true where the force has reached the sliding
%      force mu Fz).
%
%      With a name only: tireInfo, a structure with Type, ParameterNames,
%      NumStates, StateNames, InitialStates, Description. With 'list': a
%      cell array of the family names.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_tireLoadSensitivity, fcn_VD_tireLinear, fcn_VD_tireBrush,
%      fcn_VD_tireDugoff, fcn_VD_tireFromAnchors
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      tireSlips = [0.05 0; 0.04 0];                 % front, rear
%      normalForces = [4086; 2682];
%      tireParameters = [vehicleParameters.TireFront; vehicleParameters.TireRear];
%      tireForces = fcn_VD_tireModel('brush', tireSlips, normalForces, 0.75, tireParameters, FigNum=1);
%
%     See the script: script_test_fcn_VD_tireModel
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireModel
%   % * First write (card #2, W032, D204): the five families of D203 on
%   %   the interface of Documentation_VDClass_TireModels.md; the load
%   %   rule of D198 in place of Q023's options
%
% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireModel
%   % * Dugoff in its textbook form: the sliding friction alone (D245,
%   %   Q311 A); PeakOverSliding is no longer one of its parameters
%   % * The brush tire peaks at PeakOverSliding x the sliding force, by a
%   %   static friction (Svendenius 2003, eq. 4.11; D247, Q317 A)
%   % * The Magic Formula with both slips: one combined slip drives the
%   %   force and moment curves (D248, Q319 A). Was: each force alone, cut
%   %   to the peak circle, so the total force never fell toward sliding
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireModel
%   % * The Magic Formula with both slips: Bakker's 1989 method in place of
%   %   D248's own, so a sliding tire's force points against the sliding
%   %   velocity. A locked wheel's lateral force was 25 percent too small
%   % * The brush tire: friction falling with sliding speed (Q321 A)
%   % * Fixed: with one tire in the air, the brush gave zero force for
%   %   the last tire on the ground (B015)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - The shared slip helper fcn_VD_tireSlips (design section 3)
% - LuGre, with states (Someday, D203)
% - The vehicle models onto this interface (code layout card, D205)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	tireModelName
	tireSlips = []
	normalForces = []
	frictionCoefficients = []
	tireParameters = []
	options.TireStates = []
	options.DeltaT = []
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

families = fcn_INTERNAL_families();
tireModelName = char(tireModelName);

% A name only: the list, or one family's info
if nargin == 1
	if strcmp(tireModelName, 'list')
		tireForces = {families.Type};
	else
		familyIndex = find(strcmp({families.Type}, tireModelName), 1);
		if isempty(familyIndex)
			error('fcn_VD_tireModel:badName', 'tireModelName must be one of: %s (or ''list'').', strjoin({families.Type}, ', '));
		end
		tireForces = families(familyIndex);
	end
	nextTireStates = [];
	tireOutputs = [];
	return
end

familyIndex = find(strcmp({families.Type}, tireModelName), 1);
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
	if isempty(familyIndex)
		error('fcn_VD_tireModel:badName', 'tireModelName must be one of: %s.', strjoin({families.Type}, ', '));
	end
	fcn_DebugTools_checkInputsToFunctions(tireSlips, '2column_of_numbers');
	numberOfTires = size(tireSlips, 1);
	fcn_DebugTools_checkInputsToFunctions(normalForces, '1column_of_numbers', numberOfTires);
	if any(abs(tireSlips(:,1)) >= pi/2) || any(tireSlips(:,2) <= -1)
		error('fcn_VD_tireModel:badSlips', 'Slip angles must be between -pi/2 and pi/2 (rad), slip ratios above -1.');
	end
	if ~isnumeric(frictionCoefficients) || ~(isscalar(frictionCoefficients) || numel(frictionCoefficients) == numberOfTires) ...
			|| any(frictionCoefficients(:) < 0) || any(~isfinite(frictionCoefficients(:)))
		error('fcn_VD_tireModel:badFriction', 'frictionCoefficients must be one number or one per tire, 0 or more.');
	end
	if ~isstruct(tireParameters) || ~(isscalar(tireParameters) || numel(tireParameters) == numberOfTires)
		error('fcn_VD_tireModel:badParameters', 'tireParameters must be one structure, or one per tire.');
	end
	missingFields = families(familyIndex).ParameterNames(~isfield(tireParameters, families(familyIndex).ParameterNames));
	if ~isempty(missingFields)
		error('fcn_VD_tireModel:missingParameters', 'tireParameters is missing, for %s: %s.', tireModelName, strjoin(missingFields, ', '));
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
numberOfTires = size(tireSlips, 1);
normalForces = normalForces(:);
frictionCoefficients = frictionCoefficients(:) + zeros(numberOfTires, 1);
if isscalar(tireParameters)
	tireParameters = repmat(tireParameters, numberOfTires, 1);
end
slipAngles = tireSlips(:,1);
slipRatios = tireSlips(:,2);

% Each tire's parameters as columns; the stiffnesses after the load rule
fieldValue = @(name) fcn_INTERNAL_field(tireParameters, name);
corneringCoefficients = fcn_VD_tireLoadSensitivity(fieldValue('CorneringCoefficient'), max(normalForces, 0), ...
	fieldValue('LoadSensitivityStart'), fieldValue('RatedLoad'), fieldValue('RatedLoadFraction'), FigNum=-1);
corneringStiffnesses = corneringCoefficients.*max(normalForces, 0);
longitudinalStiffnesses = fieldValue('LongitudinalStiffnessCoefficient').*max(normalForces, 0);
trails = fieldValue('PneumaticTrail');

tireForces = zeros(numberOfTires, 3);
onGround = normalForces > 0 & frictionCoefficients > 0;
if strcmp(tireModelName, 'linear')
	onGround = normalForces > 0;   % the linear tire knows no friction
end

switch tireModelName
	case 'linear'
		tireForces(onGround,:) = fcn_VD_tireLinear(tireSlips(onGround,:), corneringStiffnesses(onGround), ...
			longitudinalStiffnesses(onGround), PneumaticTrails=trails(onGround), FigNum=-1);

	case 'saturatedLinear'
		linearForces = fcn_VD_tireLinear(tireSlips, corneringStiffnesses, longitudinalStiffnesses, FigNum=-1);
		peakForces = fieldValue('PeakOverSliding').*frictionCoefficients.*max(normalForces, 0);
		tireForces(:,1:2) = fcn_INTERNAL_frictionCircle(linearForces(:,1:2), peakForces);
		tireForces(:,3) = -trails.*tireForces(:,2);

	case 'dugoff'
		% The textbook form (D245, Q311 A): the road's sliding friction alone
		for ith_tire = find(onGround)'
			[X, Y, M] = fcn_VD_tireDugoff(slipAngles(ith_tire), slipRatios(ith_tire), corneringStiffnesses(ith_tire), ...
				longitudinalStiffnesses(ith_tire), frictionCoefficients(ith_tire), normalForces(ith_tire), ...
				PneumaticTrail=trails(ith_tire), FigNum=-1);
			tireForces(ith_tire,:) = [X, -Y, M];   % ISO: Fy = -Y, Mz = +M
		end

	case 'magicFormula'
		peakOverSliding = fieldValue('PeakOverSliding');
		slipAngleAtPeak = fieldValue('SlipAngleAtPeak');
		slipRatioAtPeak = fieldValue('SlipRatioAtPeak');
		momentZeroCrossing = fieldValue('MomentZeroCrossing');
		for ith_tire = find(onGround)'
			% The anchors of this one tire, as fcn_VD_tireFromAnchors wants them
			Fz = normalForces(ith_tire);
			anchor = struct('NormalForce', Fz, 'CorneringStiffness', corneringStiffnesses(ith_tire), ...
				'LongitudinalStiffness', longitudinalStiffnesses(ith_tire), 'FrictionSliding', frictionCoefficients(ith_tire), ...
				'FrictionPeak', peakOverSliding(ith_tire)*frictionCoefficients(ith_tire), ...
				'SlipAngleAtPeak', slipAngleAtPeak(ith_tire), 'SlipRatioAtPeak', slipRatioAtPeak(ith_tire), ...
				'MomentZeroCrossing', momentZeroCrossing(ith_tire), 'PneumaticTrail', trails(ith_tire), ...
				'AligningStiffness', trails(ith_tire)*corneringStiffnesses(ith_tire));
			% Both slips at once: Bakker et al. (1989), as printed in
			% Svendenius's 2003 thesis, (3.68), (3.70), (3.71), pp. 48-49.
			% Sizes first, signs last (there, braking slip is positive)
			sigmaX = slipRatios(ith_tire)/(1 + slipRatios(ith_tire));        % (2.6a), p. 14
			sigmaY = tan(slipAngles(ith_tire))/(1 + slipRatios(ith_tire));
			slipSign = 1 - 2*(slipRatios(ith_tire) < 0);                     % braking or traction
			sigmaXAtPeak = slipRatioAtPeak(ith_tire)/(1 + slipSign*slipRatioAtPeak(ith_tire));
			sigmaYAtPeak = tan(slipAngleAtPeak(ith_tire));
			normalizedSlip = hypot(sigmaX/sigmaXAtPeak, sigmaY/sigmaYAtPeak);   % sigma_N, (3.68)
			if normalizedSlip > 0
				% The pure curves at the pure slips of the same normalized slip
				% (each inverse of (2.6a); a traction slip is kept finite)
				pureSigmaX = normalizedSlip*sigmaXAtPeak;
				if slipSign > 0
					pureSigmaX = min(pureSigmaX, 0.999);
				end
				pureSlipRatio = slipSign*pureSigmaX/(1 - slipSign*pureSigmaX);
				pureSlipAngle = atan(normalizedSlip*sigmaYAtPeak);
				curves = fcn_VD_tireFromAnchors(anchor, "mfSimple", pureSlipAngle, pureSlipRatio, FigNum=-1);
				pureFx = abs(curves.Fx);
				pureFy = abs(curves.Fy);
				% The force's direction turns from beta* (elastic: each slip in
				% units of its peak slip) to beta (sliding: straight against the
				% sliding velocity) as the slip grows; q1 sets how fast
				q1 = 1;   % (E, estimated): halfway at the peak, 99 percent at 8 x the peak slip
				betaElastic = atan2(abs(sigmaY)/sigmaYAtPeak, abs(sigmaX)/sigmaXAtPeak);
				betaSliding = atan2(abs(sigmaY), abs(sigmaX));                  % (2.4), p. 13
				turnedShare = (2/pi)*atan(q1*normalizedSlip^2);                 % theta, p. 49
				saturation = min(normalizedSlip, 1);                            % sat(sigma_N)
				blendedFx = pureFx - saturation*(pureFx - pureFy)*sin(betaElastic)^2;   % (3.71a)
				blendedFy = pureFy + saturation*(pureFx - pureFy)*cos(betaElastic)^2;   % (3.71b)
				forceAngle = (1 - turnedShare)*betaElastic + turnedShare*betaSliding;   % (3.70)
				tireForces(ith_tire,:) = [slipSign*cos(forceAngle)*blendedFx, ...
					-sign(sigmaY)*sin(forceAngle)*blendedFy, ...
					sign(sigmaY)*sin(betaElastic)*curves.Mz];   % the moment: not in the thesis; the slip angle's share (D248)
			end
		end

	case 'brush'
		% Friction that falls with the sliding speed, so the braking curve
		% peaks at PeakOverSliding x the sliding force (Svendenius 2003, eq.
		% 4.14); tires with the same peak ratio go through together
		peakOverSliding = fieldValue('PeakOverSliding');
		for thisPeak = unique(peakOverSliding(onGround))'
			rows = onGround & peakOverSliding == thisPeak;   % a mask over ALL tires (B015)
			tireForces(rows,:) = fcn_VD_tireBrush(tireSlips(rows,:), corneringStiffnesses(rows), ...
				longitudinalStiffnesses(rows), frictionCoefficients(rows), normalForces(rows), ...
				PatchLengths=6*trails(rows), PeakOverSliding=thisPeak, FigNum=-1);
		end
end

nextTireStates = zeros(numberOfTires, 0);

% The extras
forceSizes = sqrt(tireForces(:,1).^2 + tireForces(:,2).^2);
slidingForces = frictionCoefficients.*max(normalForces, 0);
frictionUsed = zeros(numberOfTires, 1);
hasLimit = slidingForces > 0;
frictionUsed(hasLimit) = forceSizes(hasLimit)./slidingForces(hasLimit);
tireOutputs = struct('CorneringStiffness', corneringStiffnesses, 'FrictionUsed', frictionUsed, ...
	'IsSliding', hasLimit & frictionUsed >= 1 - 1E-6);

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
	axis(axesHandle, 'equal');
	circleAngles = linspace(0, 2*pi, 181);
	plot(axesHandle, cos(circleAngles), sin(circleAngles), 'k--', 'DisplayName', '\mu F_z (sliding)');
	scaledForces = tireForces(:,1:2)./max(slidingForces, eps);
	plot(axesHandle, scaledForces(:,2), scaledForces(:,1), 'o', 'MarkerSize', 8, 'LineWidth', 2, 'DisplayName', 'the tires');
	xlabel(axesHandle, 'F_y / (\mu F_z)');
	ylabel(axesHandle, 'F_x / (\mu F_z)');
	title(axesHandle, sprintf('Tire model "%s": each tire in its friction circle', tireModelName));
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

%% fcn_INTERNAL_families
function families = fcn_INTERNAL_families()
% EDIT HERE: one list in one place. Each family: its name, the parameter
% fields it reads, its states (none yet) and one line saying what it is.
% A new family is one row here and one case in the main switch.
loadFields = {'CorneringCoefficient', 'LongitudinalStiffnessCoefficient', 'LoadSensitivityStart', ...
	'RatedLoad', 'RatedLoadFraction', 'PneumaticTrail'};
families = struct('Type', {}, 'ParameterNames', {}, 'NumStates', {}, 'StateNames', {}, ...
	'InitialStates', {}, 'Description', {});
families(end+1) = fcn_INTERNAL_family('linear', loadFields, ...
	'Force = stiffness x slip, no friction limit; Mz = trail x force');
families(end+1) = fcn_INTERNAL_family('saturatedLinear', [loadFields {'PeakOverSliding'}], ...
	'The linear forces cut back to the peak friction circle; Mz = fixed trail x force');
families(end+1) = fcn_INTERNAL_family('dugoff', loadFields, ...
	'Dugoff: linear forces bent over toward the sliding friction limit; Mz = fixed trail x force');
families(end+1) = fcn_INTERNAL_family('magicFormula', [loadFields {'PeakOverSliding', 'SlipAngleAtPeak', ...
	'SlipRatioAtPeak', 'MomentZeroCrossing'}], ...
	'Simple Magic Formula (B C D E from the anchors); both slips act as one combined slip, each over its own peak slip');
families(end+1) = fcn_INTERNAL_family('brush', [loadFields {'PeakOverSliding'}], ...
	'Combined-slip brush tire (Svendenius): friction falls with sliding speed so the braking curve peaks at PeakOverSliding x sliding; patch 6 x trail long');
end % Ends fcn_INTERNAL_families

%% fcn_INTERNAL_family
function family = fcn_INTERNAL_family(type, parameterNames, description)
family = struct('Type', type, 'ParameterNames', {parameterNames}, 'NumStates', 0, 'StateNames', {{}}, ...
	'InitialStates', zeros(1, 0), 'Description', description);
end % Ends fcn_INTERNAL_family

%% fcn_INTERNAL_field
function values = fcn_INTERNAL_field(tireParameters, name)
% One parameter of every tire, as a column
values = reshape([tireParameters.(name)], [], 1);
end % Ends fcn_INTERNAL_field

%% fcn_INTERNAL_frictionCircle
function forces = fcn_INTERNAL_frictionCircle(forces, limits)
% Cut each row's [Fx Fy] back to a circle of radius limits (same
% direction); rows inside the circle are unchanged
forceSizes = sqrt(forces(:,1).^2 + forces(:,2).^2);
scale = ones(size(forceSizes));
tooBig = forceSizes > limits;
scale(tooBig) = limits(tooBig)./forceSizes(tooBig);
forces = forces.*scale;
end % Ends fcn_INTERNAL_frictionCircle
