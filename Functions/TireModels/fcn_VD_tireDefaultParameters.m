function [tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters, options)
%% fcn_VD_tireDefaultParameters
% The default tire parameters of a vehicle, for fcn_VD_tireModel: one
% structure for a front tire and one for a rear tire (Q024 A, D205: they
% live in the vehicle file as vehicleParameters.TireFront and .TireRear).
% They come from the vehicle's own fields and the tire physics anchors
% (D198):
%
%   CorneringCoefficient    TireFrontCorneringCoefficient /
%                           TireRearCorneringCoefficient [1/rad]
%   PneumaticTrail          TireFrontPneumaticTrail / TireRearPneumaticTrail
%                           [m] (0.030 if the vehicle has no such field)
%   LoadSensitivityStart    the axle's static load per tire [N], from Mass
%                           and DistancesCGFromRearAxle (where the file's
%                           cornering coefficient is measured, D052)
%   LongitudinalStiffnessCoefficient  per axle, the cornering coefficient
%                           x the contact patch's width / length (the
%                           vehicle's own rule, D051, D054, D217; 22.9 for
%                           a vehicle without a tire size)
%   RatedLoad 5690 N (load index 89, from the sidewall, D209),
%   RatedLoadFraction 0.8, PeakOverSliding 1.15, SlipAngleAtPeak 0.16 rad
%   (D209), SlipRatioAtPeak 0.12, MomentZeroCrossing 0.298 rad (the brush
%   tire's full slide, D255): taken from fcn_VD_tireAnchors at
%   each axle's static load, so the values have one home.
%
% FORMAT:
%
%      [tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters, (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard VDClass vehicle structure. Needed:
%      Mass, DistancesWheelbase, DistancesCGFromRearAxle,
%      TireFrontCorneringCoefficient, TireRearCorneringCoefficient.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode (input checks skipped). Nothing is drawn.
%      Default [].
%
% OUTPUTS:
%
%      tireFront, tireRear: structures with the fields fcn_VD_tireModel's
%      families read (CorneringCoefficient, LongitudinalStiffnessCoefficient,
%      LoadSensitivityStart, RatedLoad, RatedLoadFraction, PneumaticTrail,
%      PeakOverSliding, SlipAngleAtPeak, SlipRatioAtPeak,
%      MomentZeroCrossing).
%
% DEPENDENCIES:
%
%      fcn_VD_tireAnchors
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      [tireFront, tireRear] = fcn_VD_tireDefaultParameters(vehicleParameters);
%
%     See the script: script_test_fcn_VD_tireDefaultParameters
%     for a full test suite.
%
% This function was written on 2026_12_17 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDefaultParameters
%   % * First write (card #2, Q024 A, D205 (b)): the one home of the
%   %   default tire parameters (used by fcn_VD_getStudentVehicle and to
%   %   fill the Prius file)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDefaultParameters
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDefaultParameters
%   % * Anchors moved per D209: rated load 5690 N (load index 89),
%   %   slip angle at peak 0.16 rad, aligning-moment zero crossing 0.16 rad
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDefaultParameters
%   % * The anchor values now come from fcn_VD_tireAnchors (one home);
%   %   the longitudinal coefficient is per axle by the patch rule (D217)
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireDefaultParameters
%   % * Moment zero crossing 0.298 rad, was 0.16 (D255); header only, the
%   %   value comes from fcn_VD_tireAnchors

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - The anchors' open questions (Documentation_VDClass_TireAnchors.md,
%   % section 6) may change these defaults


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below,
% which can be skipped with FigNum=-1 or with the
% MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
	vehicleParameters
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
	requiredFields = {'Mass','DistancesWheelbase','DistancesCGFromRearAxle', ...
		'TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
	if ~isstruct(vehicleParameters) || any(~isfield(vehicleParameters, requiredFields))
		error('fcn_VD_tireDefaultParameters:badVehicle', 'vehicleParameters must hold: %s.', strjoin(requiredFields, ', '));
	end
	for ith_field = 1:numel(requiredFields)
		thisValue = vehicleParameters.(requiredFields{ith_field});
		if ~isnumeric(thisValue) || ~isscalar(thisValue) || ~(thisValue > 0)
			error('fcn_VD_tireDefaultParameters:missingValue', '%s must be filled in (one number more than 0).', requiredFields{ith_field});
		end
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
% The static load on one tire of each axle (half the axle's share)
g = 9.81;
wheelbase = vehicleParameters.DistancesWheelbase;
cgFromRear = vehicleParameters.DistancesCGFromRearAxle;
staticLoads = vehicleParameters.Mass*g*[cgFromRear; wheelbase - cgFromRear]/wheelbase/2;

% The anchors at each axle's static load, from fcn_VD_tireAnchors (the one
% home of the anchor values, D198, D209, D217). A vehicle without trails
% yet gets 0.030 m (D196) and no mechanical trail, only for this call.
anchorVehicle = vehicleParameters;
anchorVehicle.TireFrontPneumaticTrail = fcn_INTERNAL_trail(vehicleParameters, 'TireFrontPneumaticTrail');
anchorVehicle.TireRearPneumaticTrail = fcn_INTERNAL_trail(vehicleParameters, 'TireRearPneumaticTrail');
if ~isfield(anchorVehicle, 'SteeringMechanicalTrail') || isempty(anchorVehicle.SteeringMechanicalTrail)
	anchorVehicle.SteeringMechanicalTrail = 0;
end
anchors = fcn_VD_tireAnchors(anchorVehicle, staticLoads, ["front"; "rear"], FigNum=-1);

tireFront = fcn_INTERNAL_oneTire(vehicleParameters.TireFrontCorneringCoefficient, ...
	anchorVehicle.TireFrontPneumaticTrail, staticLoads(1), anchors(1));
tireRear = fcn_INTERNAL_oneTire(vehicleParameters.TireRearCorneringCoefficient, ...
	anchorVehicle.TireRearPneumaticTrail, staticLoads(2), anchors(2));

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
% Nothing to plot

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

%% fcn_INTERNAL_oneTire
function tire = fcn_INTERNAL_oneTire(corneringCoefficient, pneumaticTrail, staticLoad, anchors)
% One tire's parameters, in the order fcn_VD_tireModel lists them
tire = struct( ...
	'CorneringCoefficient', corneringCoefficient, ...
	'LongitudinalStiffnessCoefficient', anchors.LongitudinalStiffnessCoefficient, ...
	'LoadSensitivityStart', staticLoad, ...
	'RatedLoad', anchors.RatedLoad, ...
	'RatedLoadFraction', anchors.RatedLoadFraction, ...
	'PneumaticTrail', pneumaticTrail, ...
	'PeakOverSliding', anchors.PeakOverSliding, ...
	'SlipAngleAtPeak', anchors.SlipAngleAtPeak, ...
	'SlipRatioAtPeak', anchors.SlipRatioAtPeak, ...
	'MomentZeroCrossing', anchors.MomentZeroCrossing);
end % Ends fcn_INTERNAL_oneTire

%% fcn_INTERNAL_trail
function trail = fcn_INTERNAL_trail(vehicleParameters, fieldName)
% The vehicle's pneumatic trail, or 0.030 m (D196) if it has none yet
trail = 0.030;
if isfield(vehicleParameters, fieldName) && isnumeric(vehicleParameters.(fieldName)) ...
		&& isscalar(vehicleParameters.(fieldName)) && vehicleParameters.(fieldName) > 0
	trail = vehicleParameters.(fieldName);
end
end % Ends fcn_INTERNAL_trail
