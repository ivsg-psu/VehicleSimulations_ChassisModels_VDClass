function corners = fcn_VD_fillSuspensionCorners(bodyMasses, options)
%% fcn_VD_fillSuspensionCorners
% Fills one structure with the springs, dampers, wheels and tires of a car's
% corners, one row per wheel. The shared suspension functions
% (fcn_VD_suspensionForces, fcn_VD_suspensionTireForces and
% fcn_VD_suspensionWheelAccelerations) read it, so a car with 1, 2, 4 or more
% wheels uses the same functions with more rows.
%
% The spring and the damper can be given in two ways:
%
%      by how the body should behave: its natural frequency fn (Hz) and its
%      damping ratio zeta on this corner alone,
%          k = m*(2*pi*fn)^2      c = 2*zeta*m*(2*pi*fn)
%      or directly, as SpringRates and DamperRates.
%
% FORMAT:
%
%      corners = fcn_VD_fillSuspensionCorners(bodyMasses, ...
%          (NaturalFrequencies=...), (DampingRatios=...), (SpringRates=...), (DamperRates=...), ...
%          (WheelMasses=...), (TireStiffnesses=...), (TireDampingRatios=...), (TireRadii=...), ...
%          (TravelLimits=...), (FigNum=...))
%
% INPUTS:
%
%      bodyMasses: N x 1, the part of the body each wheel carries at rest, kg.
%      For four wheels in the order FL RL RR FR (README C5).
%
%      (OPTIONAL INPUTS, Name=Value: one value for all wheels, or N x 1)
%
%      NaturalFrequencies: Hz, default 1.5 (Sean, D320).
%
%      DampingRatios: default 0.45 (Sean, D320).
%
%      SpringRates, DamperRates: N/m and N*s/m. Default [], from the two
%      above. If given, they are used instead.
%
%      WheelMasses: tire, wheel and hub together, kg. Default 39 (Sean,
%      Q430): with the 1224 kg body the whole car then weighs its 1380 kg,
%      and the wheel hops at about 12 Hz.
%
%      TireStiffnesses: N/m, default 200000 (Sean, D326).
%
%      TireDampingRatios: of the wheel alone on its tire, default 0.04
%      (Sean, D326): ct = 2*ratio*sqrt(kt*mt).
%
%      TireRadii: m, of a tire that carries no load. Default 0.3.
%
%      TravelLimits: N x 2 or 1 x 2, [shortest longest] elongation of the
%      spring from rest, m, where the rubber stops begin. Default
%      [-0.11 0.11] (Sean, D323). [-Inf Inf] is no stops.
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      corners: a structure; every field has one row per wheel
%          BodyMasses, WheelMasses       : kg
%          SpringRates, DamperRates      : N/m, N*s/m
%          TravelLimits                  : m, [shortest longest]
%          StopStiffnesses, StopDamperRates : of the rubber stops, N/m and
%                                          N*s/m: 1E6 and 2000 (estimates)
%          TireStiffnesses, TireDamperRates : N/m, N*s/m
%          TireRadii                     : m
%          SuspensionRestForces          : N, the spring's push at rest: the
%                                          body's weight
%          TireRestForces                : N, the tire's push at rest: the
%                                          weight of body and wheel
%          TireRestCompressions          : m, how far that weight squeezes
%                                          the tire
%      and Gravity, one number, m/s^2.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % One corner, with the default spring, damper and tire
%      corner = fcn_VD_fillSuspensionCorners(306);
%
%      % Four corners, with stiffer springs in front (order FL RL RR FR)
%      corners = fcn_VD_fillSuspensionCorners([340; 270; 270; 340], SpringRates=[30000; 24000; 24000; 30000]);
%
%     See the script: script_test_fcn_VD_fillSuspensionCorners
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillSuspensionCorners
%   % * First write (W190, D336), from the values inside
%   %   fcn_VD_suspensionQuarterCarFlexibleTire
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillSuspensionCorners
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu
% - Sourced values per vehicle (W037)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	bodyMasses
	options.NaturalFrequencies = 1.5
	options.DampingRatios = 0.45
	options.SpringRates = []
	options.DamperRates = []
	options.WheelMasses = 39
	options.TireStiffnesses = 200000
	options.TireDampingRatios = 0.04
	options.TireRadii = 0.3
	options.TravelLimits = [-0.11 0.11]
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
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
	fcn_INTERNAL_checkInputs(bodyMasses, options);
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
corners.Gravity = 9.81;                                      % m/s^2
ones_N = ones(numel(bodyMasses), 1);
corners.BodyMasses = bodyMasses;
corners.WheelMasses = options.WheelMasses.*ones_N;

% Spring and damper: as given, or from how the body should behave
naturalRates = 2*pi*options.NaturalFrequencies;              % rad/s
if isempty(options.SpringRates)
	corners.SpringRates = bodyMasses.*naturalRates.^2;
else
	corners.SpringRates = options.SpringRates.*ones_N;
end
if isempty(options.DamperRates)
	corners.DamperRates = 2*options.DampingRatios.*bodyMasses.*naturalRates;
else
	corners.DamperRates = options.DamperRates.*ones_N;
end
corners.TravelLimits = options.TravelLimits.*ones_N;
corners.StopStiffnesses = 1E6*ones_N;                        % an estimate
corners.StopDamperRates = 2000*ones_N;                       % an estimate

% The tire
corners.TireStiffnesses = options.TireStiffnesses.*ones_N;
corners.TireDamperRates = 2*options.TireDampingRatios.*sqrt(corners.TireStiffnesses.*corners.WheelMasses);
corners.TireRadii = options.TireRadii.*ones_N;

% What everything carries at rest
corners.SuspensionRestForces = corners.BodyMasses*corners.Gravity;
corners.TireRestForces = (corners.BodyMasses + corners.WheelMasses)*corners.Gravity;
corners.TireRestCompressions = corners.TireRestForces./corners.TireStiffnesses;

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
% (nothing to plot)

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

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(bodyMasses, options)
% Every check, with a message that says what is expected
stopWith = @(id, message) error(['fcn_VD_fillSuspensionCorners:' id], message);
if ~isnumeric(bodyMasses) || ~iscolumn(bodyMasses) || isempty(bodyMasses) || ~all(isfinite(bodyMasses)) || any(bodyMasses <= 0)
	stopWith('bodyMasses', 'bodyMasses must be a column of masses in kg, each more than 0, one per wheel.');
end
numWheels = numel(bodyMasses);
isPerWheel = @(value) isnumeric(value) && (isscalar(value) || isequal(size(value), [numWheels 1])) && all(isfinite(value));
for positiveName = ["NaturalFrequencies" "TireStiffnesses" "TireRadii" "SpringRates"]
	value = options.(positiveName);
	isLeftOut = positiveName == "SpringRates" && isempty(value);
	if ~isLeftOut && (~isPerWheel(value) || any(value <= 0))
		stopWith('positive', char(positiveName + " must be more than 0: one value, or a column with one per wheel."));
	end
end
for zeroOrMoreName = ["DampingRatios" "TireDampingRatios" "WheelMasses" "DamperRates"]
	value = options.(zeroOrMoreName);
	isLeftOut = zeroOrMoreName == "DamperRates" && isempty(value);
	if ~isLeftOut && (~isPerWheel(value) || any(value < 0))
		stopWith('zeroOrMore', char(zeroOrMoreName + " must be 0 or more: one value, or a column with one per wheel."));
	end
end
limits = options.TravelLimits;
if ~isnumeric(limits) || size(limits,2) ~= 2 || ~any(size(limits,1) == [1 numWheels]) || any(isnan(limits(:))) || any(limits(:,1) >= 0) || any(limits(:,2) <= 0)
	stopWith('travelLimits', 'TravelLimits must be rows [shortest longest] in m, the first below 0 and the second above: one row, or one per wheel.');
end
end % Ends fcn_INTERNAL_checkInputs
