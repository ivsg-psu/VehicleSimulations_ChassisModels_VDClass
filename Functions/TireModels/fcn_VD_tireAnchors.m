function anchors = fcn_VD_tireAnchors(vehicleParameters, normalForces, axles, options)
%% fcn_VD_tireAnchors
% The tire "physics anchors" (D197, D198): the few numbers every tire
% model in VDClass is fitted to, so that the variations left between
% the curves illustrate how the models differ. There is no truth model
% (nothing here is validated); these are the physics every tire should
% show, with values that are approximately right for the 2013 Prius.
%
% For each tire (one normal force and its axle), the anchors are:
%
%   1. Zero slip gives zero Fx, Fy and Mz.
%   2. The slope of the lateral force at zero slip angle is the cornering
%      stiffness, C_alpha = (cornering coefficient) x Fz. The coefficient
%      is the parameter file's value (8 front, 11 rear, 1/rad, D209) at
%      low loads ("ratiometric 1:1"), and falls linearly to 0.8 of that
%      at the tire's rated load (load sensitivity; Sean, D197):
%
%         c(Fz) = c0                                  Fz <= Fstart
%         c(Fz) = c0 (1 - (1-r)(Fz-Fstart)/(Frated-Fstart))   above
%
%      with r = 0.8 and Fstart the axle's static load per tire (the load
%      the file's coefficient was set for, D052). Above the rated load the
%      line is extended.
%   3. The slope of the longitudinal force at zero slip is the
%      longitudinal stiffness, C_x = (longitudinal coefficient) x Fz (no
%      load sensitivity given). The coefficient follows the vehicle's own
%      rule (D051, D054; D217): the axle's cornering coefficient x the
%      contact patch's width / length, as fcn_VD_brushModelParameters sets
%      the brush tire of st5dof and dt7dof, so the tire library and the
%      vehicle models agree (the Prius: 17.96 front, 35.48 rear). A
%      vehicle without the fields that rule needs gets D198's 22.9.
%   4. Sliding force = mu Fz, with mu = 0.75 (sliding friction).
%   5. Peak force = 1.15 x sliding force (lateral and longitudinal).
%   6. The lateral force peaks at slip angle 0.16 rad (D209).
%   7. The longitudinal force peaks at slip ratio 0.12.
%   8. The aligning moment crosses zero at slip angle 0.16 rad (moved
%      with the peak; Claude's assumption, D209), and peaks at a quarter
%      of that slip angle, 0.04 rad (D217: the brush tire's own result,
%      Mz ~ s (1-s)^3 in the sliding fraction s, peaks at s = 1/4 of the
%      zero crossing).
%   9. Near zero slip, Mz = -Fy x (pneumatic trail), trail 0.030 m from
%      the parameter file (fields TireFrontPneumaticTrail,
%      TireRearPneumaticTrail). About the steering (kingpin) axis the
%      trail is pneumatic + mechanical (field SteeringMechanicalTrail):
%      that one is for the steering moment, not the tire models.
%
% Signs (ISO; README C1, C2; D105): Fy = -C_alpha * alpha and
% Mz = +t * C_alpha * alpha near zero slip; Fx = +C_x * kappa.
%
% FORMAT:
%
%      anchors = fcn_VD_tireAnchors(vehicleParameters, normalForces, axles, ...
%          (RatedLoad=...), (RatedLoadFraction=...), (LoadSensitivityStart=...), ...
%          (FrictionSliding=...), (PeakOverSliding=...), (SlipAngleAtPeak=...), ...
%          (SlipRatioAtPeak=...), (MomentZeroCrossing=...), ...
%          (MomentPeakFraction=...), (LongitudinalStiffnessCoefficient=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard VDClass parameter structure (for
%      example from Data/vehicleParameters_2013ToyotaPriusFour.mat). Used:
%      Mass, DistancesWheelbase, DistancesCGFromRearAxle,
%      TireFrontCorneringCoefficient, TireRearCorneringCoefficient,
%      TireFrontPneumaticTrail, TireRearPneumaticTrail,
%      SteeringMechanicalTrail.
%
%      normalForces: N x 1 normal forces Fz on single tires, in N, each
%      more than 0.
%
%      axles: "front" or "rear", one for all tires, or an N x 1 string
%      array, one per tire.
%
%      (OPTIONAL INPUTS, Name=Value; defaults are D198's values)
%
%      RatedLoad: the tire's rated load, in N. Default 5690 (load index
%      89, from the sidewall, D209).
%
%      RatedLoadFraction: the cornering coefficient at the rated load, as
%      a fraction of the low-load value. Default 0.8.
%
%      LoadSensitivityStart: the load in N up to which the coefficient is
%      constant, one number for every axle. Default []: each axle's static
%      load per tire, from Mass and the CG position.
%
%      FrictionSliding: the sliding friction coefficient. Default 0.75.
%
%      PeakOverSliding: peak force over sliding force. Default 1.15.
%
%      SlipAngleAtPeak: rad. Default 0.16.
%
%      SlipRatioAtPeak: Default 0.12.
%
%      MomentZeroCrossing: rad. Default 0.298: where the library's brush
%      tire (front, static load) slides over its whole patch, so its
%      lever arm is gone (D255). Not from tire data.
%
%      MomentPeakFraction: where the aligning moment peaks, as a fraction
%      of MomentZeroCrossing, between 0 and 1. Default 0.25 (D217).
%
%      LongitudinalStiffnessCoefficient: C_x/Fz, one number for both axles.
%      Default []: per axle, by the vehicle's patch rule (anchor 3), or
%      22.9 when the vehicle lacks the fields that rule needs.
%
%      FigNum: a figure number to plot the cornering coefficient against
%      the load, with the given tires marked. -1 is fast mode: input
%      checks are skipped and nothing is drawn. Default []: no plot.
%
% OUTPUTS:
%
%      anchors: N x 1 structure array, one element per tire, with fields
%          Axle, NormalForce [N], StaticLoad [N], RatedLoad [N],
%          RatedLoadFraction [-],
%          CorneringCoefficientLowLoad [1/rad], CorneringCoefficient
%          [1/rad], CorneringStiffness [N/rad],
%          LongitudinalStiffnessCoefficient [-], LongitudinalStiffness [N],
%          FrictionSliding, FrictionPeak, PeakOverSliding, SlidingForce
%          [N], PeakForce [N],
%          SlipAngleAtPeak [rad], SlipRatioAtPeak [-],
%          MomentZeroCrossing [rad], MomentPeakFraction [-],
%          SlipAngleAtMomentPeak [rad], PneumaticTrail [m],
%          MechanicalTrail [m], SteeringTrail [m] (pneumatic +
%          mechanical), AligningStiffness [N-m/rad] (pneumatic trail x
%          C_alpha), SteeringAxisStiffness [N-m/rad] (steering trail x
%          C_alpha), and CorneringCoefficientOfLoad (a function handle
%          c(Fz) for this axle, for fits across loads).
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_tireLoadSensitivity
%      fcn_VD_brushModelParameters
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      anchors = fcn_VD_tireAnchors(vehicleParameters, [3757; 5690], "front", FigNum=1);
%      anchors(2).CorneringCoefficient   % 0.8 x 8 = 6.4 1/rad at the rated load
%
%     See the script: script_test_fcn_VD_tireAnchors
%     for a full test suite.
%
% NOTE: the Prius file's sidewall is "P195/65R15 89S": load index 89 is
% 580 kg = 5690 N, not the 6033 N (index 91) assumed in D198. The default
% follows the sidewall since D209 (Sean, Q249 default).
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * First write (card #2, D197, D198): the anchors every tire model
%   %   is fitted to
%   % * The load rule now lives in fcn_VD_tireLoadSensitivity (D204)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * Anchors moved per D209: rated load 5690 N (load index 89),
%   %   slip angle at peak 0.16 rad, aligning-moment zero crossing 0.16 rad
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * The longitudinal stiffness coefficient follows the vehicle's patch
%   %   rule per axle (D051, D054), from fcn_VD_brushModelParameters, so
%   %   the anchors and the vehicle models agree (D217, TireAnchors 6.2,
%   %   6.7); 22.9 only for a vehicle without a tire size
%   % * New anchor: the aligning moment peaks at MomentPeakFraction (0.25)
%   %   of its zero crossing (D217, TireAnchors 6.5)
%   % * The load rule's corner is now smooth (fcn_VD_tireLoadSensitivity)

% 2026_12_21 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * Header reworded: the variations left between the models illustrate
%   %   how they differ (D249); no code changed
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireAnchors
%   % * The aligning moment's zero crossing moves from 0.16 to 0.298 rad
%   %   (Sean, Q326, D255), where the brush tire's whole patch slides

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - Move the anchor values (mu, peak ratio, peak slips, rated load) into
%   % the parameter file once Sean settles them (D198 "approximately")


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	vehicleParameters
	normalForces
	axles
	options.RatedLoad = 5690
	options.RatedLoadFraction = 0.8
	options.LoadSensitivityStart = []
	options.FrictionSliding = 0.75
	options.PeakOverSliding = 1.15
	options.SlipAngleAtPeak = 0.16
	options.SlipRatioAtPeak = 0.12
	options.MomentZeroCrossing = 0.298
	options.MomentPeakFraction = 0.25
	options.LongitudinalStiffnessCoefficient = []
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

axles = lower(string(axles));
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
	requiredFields = {'Mass','DistancesWheelbase','DistancesCGFromRearAxle', ...
		'TireFrontCorneringCoefficient','TireRearCorneringCoefficient', ...
		'TireFrontPneumaticTrail','TireRearPneumaticTrail','SteeringMechanicalTrail'};
	if ~isstruct(vehicleParameters)
		error('fcn_VD_tireAnchors:notStruct', 'vehicleParameters must be the standard parameter structure.');
	end
	missingFields = requiredFields(~isfield(vehicleParameters, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_tireAnchors:missingFields', 'vehicleParameters is missing: %s.', strjoin(missingFields, ', '));
	end
	fcn_DebugTools_checkInputsToFunctions(normalForces, 'positive_1column_of_numbers');
	if ~(isscalar(axles) || numel(axles) == numel(normalForces)) || any(~ismember(axles, ["front","rear"]))
		error('fcn_VD_tireAnchors:badAxles', 'axles must be "front" or "rear", one for all tires or one per tire.');
	end
	positiveScalars = {'RatedLoad','FrictionSliding','PeakOverSliding','SlipAngleAtPeak', ...
		'SlipRatioAtPeak','MomentZeroCrossing','RatedLoadFraction','MomentPeakFraction'};
	if ~isempty(options.LongitudinalStiffnessCoefficient)
		positiveScalars{end+1} = 'LongitudinalStiffnessCoefficient';
	end
	if ~(options.MomentPeakFraction < 1)
		error('fcn_VD_tireAnchors:badMomentPeak', 'MomentPeakFraction must be between 0 and 1 (the peak comes before the zero crossing).');
	end
	for ith_option = 1:numel(positiveScalars)
		thisValue = options.(positiveScalars{ith_option});
		if ~isnumeric(thisValue) || ~isscalar(thisValue) || ~(thisValue > 0) || ~isfinite(thisValue)
			error('fcn_VD_tireAnchors:badOption', '%s must be one finite number more than 0.', positiveScalars{ith_option});
		end
	end
	if options.PeakOverSliding < 1
		error('fcn_VD_tireAnchors:badPeak', 'PeakOverSliding must be 1 or more (the peak is never below sliding).');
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
if isscalar(axles)
	axles = repmat(axles, numel(normalForces), 1);
end
axles = axles(:);

% Static load on one tire of each axle: the axle's share of the weight,
% split over its two wheels (the same loads fcn_VD_brushModelParameters
% sets its stiffnesses at, D052)
g = 9.81;
wheelbase = vehicleParameters.DistancesWheelbase;
cgFromRear = vehicleParameters.DistancesCGFromRearAxle;
staticLoad.front = vehicleParameters.Mass*g*cgFromRear/wheelbase/2;
staticLoad.rear = vehicleParameters.Mass*g*(wheelbase - cgFromRear)/wheelbase/2;
lowLoadCoefficient.front = vehicleParameters.TireFrontCorneringCoefficient;
lowLoadCoefficient.rear = vehicleParameters.TireRearCorneringCoefficient;
pneumaticTrail.front = vehicleParameters.TireFrontPneumaticTrail;
pneumaticTrail.rear = vehicleParameters.TireRearPneumaticTrail;
mechanicalTrail = vehicleParameters.SteeringMechanicalTrail;

% The longitudinal stiffness coefficient of each axle (anchor 3)
if isempty(options.LongitudinalStiffnessCoefficient)
	longitudinalCoefficient = fcn_INTERNAL_longitudinalCoefficients(vehicleParameters);
else
	longitudinalCoefficient.front = options.LongitudinalStiffnessCoefficient;
	longitudinalCoefficient.rear = options.LongitudinalStiffnessCoefficient;
end

frictionPeak = options.PeakOverSliding*options.FrictionSliding;

anchors = struct([]);
for ith_tire = 1:numel(normalForces)
	thisAxle = char(axles(ith_tire));
	Fz = normalForces(ith_tire);
	if isempty(options.LoadSensitivityStart)
		loadStart = staticLoad.(thisAxle);
	else
		loadStart = options.LoadSensitivityStart;
	end
	coefficientOfLoad = fcn_INTERNAL_coefficientOfLoad(lowLoadCoefficient.(thisAxle), loadStart, ...
		options.RatedLoad, options.RatedLoadFraction);
	corneringCoefficient = coefficientOfLoad(Fz);

	thisAnchor = struct();
	thisAnchor.Axle = string(thisAxle);
	thisAnchor.NormalForce = Fz;
	thisAnchor.StaticLoad = staticLoad.(thisAxle);
	thisAnchor.RatedLoad = options.RatedLoad;
	thisAnchor.RatedLoadFraction = options.RatedLoadFraction;
	thisAnchor.CorneringCoefficientLowLoad = lowLoadCoefficient.(thisAxle);
	thisAnchor.CorneringCoefficient = corneringCoefficient;
	thisAnchor.CorneringStiffness = corneringCoefficient*Fz;
	thisAnchor.LongitudinalStiffnessCoefficient = longitudinalCoefficient.(thisAxle);
	thisAnchor.LongitudinalStiffness = longitudinalCoefficient.(thisAxle)*Fz;
	thisAnchor.FrictionSliding = options.FrictionSliding;
	thisAnchor.FrictionPeak = frictionPeak;
	thisAnchor.PeakOverSliding = options.PeakOverSliding;
	thisAnchor.SlidingForce = options.FrictionSliding*Fz;
	thisAnchor.PeakForce = frictionPeak*Fz;
	thisAnchor.SlipAngleAtPeak = options.SlipAngleAtPeak;
	thisAnchor.SlipRatioAtPeak = options.SlipRatioAtPeak;
	thisAnchor.MomentZeroCrossing = options.MomentZeroCrossing;
	thisAnchor.MomentPeakFraction = options.MomentPeakFraction;
	thisAnchor.SlipAngleAtMomentPeak = options.MomentPeakFraction*options.MomentZeroCrossing;
	thisAnchor.PneumaticTrail = pneumaticTrail.(thisAxle);
	thisAnchor.MechanicalTrail = mechanicalTrail;
	thisAnchor.SteeringTrail = pneumaticTrail.(thisAxle) + mechanicalTrail;
	thisAnchor.AligningStiffness = pneumaticTrail.(thisAxle)*thisAnchor.CorneringStiffness;
	thisAnchor.SteeringAxisStiffness = thisAnchor.SteeringTrail*thisAnchor.CorneringStiffness;
	thisAnchor.CorneringCoefficientOfLoad = coefficientOfLoad;
	if isempty(anchors)
		anchors = thisAnchor;
	else
		anchors(ith_tire,1) = thisAnchor;
	end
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
	loadGrid = linspace(0, 1.2*options.RatedLoad, 200)';
	axleNames = ["front","rear"];
	axleStyles = {'-','--'};
	for ith_axle = 1:2
		thisAxle = char(axleNames(ith_axle));
		if isempty(options.LoadSensitivityStart)
			loadStart = staticLoad.(thisAxle);
		else
			loadStart = options.LoadSensitivityStart;
		end
		coefficientOfLoad = fcn_INTERNAL_coefficientOfLoad(lowLoadCoefficient.(thisAxle), loadStart, ...
			options.RatedLoad, options.RatedLoadFraction);
		plot(axesHandle, loadGrid, coefficientOfLoad(loadGrid), axleStyles{ith_axle}, 'LineWidth', 2, ...
			'Color', [0 0 0], 'DisplayName', sprintf('%s: c(F_z)', thisAxle));
	end
	plot(axesHandle, [anchors.NormalForce], [anchors.CorneringCoefficient], 'o', 'MarkerSize', 8, ...
		'LineWidth', 2, 'DisplayName', 'the tires asked for');
	xline(axesHandle, options.RatedLoad, ':', 'rated load', 'HandleVisibility', 'off');
	xlabel(axesHandle, 'Normal force F_z [N]');
	ylabel(axesHandle, 'Cornering coefficient C_\alpha / F_z [1/rad]');
	title(axesHandle, 'Tire anchors: cornering coefficient against load (D197, D198)');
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

%% fcn_INTERNAL_coefficientOfLoad
function coefficientOfLoad = fcn_INTERNAL_coefficientOfLoad(lowLoadCoefficient, loadStart, ratedLoad, ratedFraction)
% c(Fz) as a function handle, by the one load rule
% (fcn_VD_tireLoadSensitivity): constant up to loadStart, then a straight
% line down to ratedFraction x the low-load value at the rated load
coefficientOfLoad = @(Fz) fcn_VD_tireLoadSensitivity(lowLoadCoefficient, Fz(:), loadStart, ratedLoad, ratedFraction, FigNum=-1);
end % Ends fcn_INTERNAL_coefficientOfLoad

%% fcn_INTERNAL_longitudinalCoefficients
function longitudinalCoefficient = fcn_INTERNAL_longitudinalCoefficients(vehicleParameters)
% C_x/Fz per axle by the vehicle's own rule (D051, D054): the cornering
% coefficient x the contact patch's width / length. The rule lives in
% fcn_VD_brushModelParameters (one home), so it is asked for the brush
% tire's stiffnesses and their ratio is used. A vehicle without the
% fields that function needs gets D198's 22.9 for both axles.
brushFields = {'Mass','Izz','DistancesWheelbase','DistancesCGFromRearAxle','DistancesCGAboveGround', ...
	'DistancesFrontTrack','DistancesRearTrack','TireSidewallMarkings', ...
	'TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
hasFields = all(isfield(vehicleParameters, brushFields));
if hasFields
	hasFields = ~isempty(vehicleParameters.TireSidewallMarkings) && ~isempty(vehicleParameters.Izz) ...
		&& ~isempty(vehicleParameters.DistancesCGAboveGround) && ~isempty(vehicleParameters.DistancesFrontTrack) ...
		&& ~isempty(vehicleParameters.DistancesRearTrack);
end
if hasFields
	% st5dof: one "wheel" per axle, front then rear; Cx/Ca = width/length
	brushVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
	patchRatio = brushVehicle.Cx(:)./brushVehicle.Ca(:);
	longitudinalCoefficient.front = vehicleParameters.TireFrontCorneringCoefficient*patchRatio(1);
	longitudinalCoefficient.rear = vehicleParameters.TireRearCorneringCoefficient*patchRatio(2);
else
	longitudinalCoefficient.front = 22.9;
	longitudinalCoefficient.rear = 22.9;
end
end % Ends fcn_INTERNAL_longitudinalCoefficients
