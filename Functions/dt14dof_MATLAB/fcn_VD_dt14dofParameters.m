function car = fcn_VD_dt14dofParameters(vehicleParameters, options)
%% fcn_VD_dt14dofParameters
% Fills one structure with everything the four-wheel car on its suspension
% (dt14dof) needs, from the standard vehicle parameter structure: the brush
% tires and wheels of dt7dof, the springs, dampers and wheels of the suspension
% models, and the body that stands on them.
%
% The whole car's mass is the body's plus the four wheels'. The body's center of
% mass is right above or below the whole car's, at the height hb that puts the
% whole car's at its own height hc:
%
%      m*hc = mb*hb + (the wheels' masses)*(their radius)
%
% FORMAT:
%
%      car = fcn_VD_dt14dofParameters(vehicleParameters, ...
%          (WheelMasses=...), (RollInertia=...), (PitchInertia=...), ...
%          (NaturalFrequencies=...), (DampingRatios=...), (AntiRollStiffnesses=...), ...
%          (TireStiffnesses=...), (TireDampingRatios=...), (TireRadii=...), ...
%          (TravelLimits=...), (ArmPivots=...), (AxleKinds=...), ...
%          (RollCenterHeights=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard structure (see
%      fcn_VD_brushModelParameters), or a brush-model structure that function
%      made with Model="dt7dof".
%
%      (OPTIONAL INPUTS, Name=Value. Per-wheel values are one for all wheels, or
%      4 x 1 in README C5's order FL RL RR FR)
%
%      WheelMasses: tire, wheel and hub together, kg. Default 39 (Sean, D348).
%      The body gets the rest of the car's mass: 1224 kg of the Prius' 1380.
%
%      RollInertia, PitchInertia: of the body, about its own center of mass,
%      kg*m^2. Defaults 310 and 1508: the vehicle file's 350 and 1700, for the
%      whole car, times the body's share of the mass. Estimates.
%
%      NaturalFrequencies, DampingRatios, TireStiffnesses, TireDampingRatios,
%      TireRadii, TravelLimits: as in fcn_VD_fillSuspensionCorners, with its
%      defaults: 1.5 Hz, 0.45, 200000 N/m, 0.04, 0.3 m, [-0.11 0.11] m.
%
%      AntiRollStiffnesses: of a bar between left and right wheel, N/m, one for
%      both axles or [front rear] (fcn_VD_suspensionAntiRollForces). Default 0,
%      no bar.
%
%      ArmPivots: where each axle's suspension arm swings about, seen from the side,
%      m: [d e] of the front axle; [d e] of the rear axle. d is the distance from
%      the axle to the pivot, toward the middle of the car, and e the pivot's
%      height above the road. A row of NaN gives that axle no arms. Default []: no
%      arms at all. When the car brakes or accelerates, an arm pushes or pulls the
%      body by the tire's force times a ratio, which this function works out:
%
%          braking, brakes at the wheels      e/d
%          accelerating, solid axle           e/d
%          accelerating, independent          (e - r)/d, r the wheel's rolling radius
%
%      AxleKinds: "independent" (default) or "solid", one for both axles or
%      [front rear]. It only sets which of these ratios an accelerating axle has:
%      the two wheels of a solid axle still move up and down on their own.
%
%      RollCenterHeights: how high above the road each axle's roll center is, m, one
%      for both axles or [front rear]: the point, seen from the rear, where the arms
%      pass the tires' side forces to the body. Both together are the roll axis.
%      Default 0, on the road.
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      car: a structure with fields
%          Vehicle : the brush-model structure of dt7dof (mass m, Izz, a, b, d,
%                    h_cg, wheel spin inertia Iw, rolling radius Re, Ca, Cx ...)
%          Layout  : where each wheel is (fcn_VD_wheelsLayout)
%          Corners : springs, dampers, wheels, tires (fcn_VD_fillSuspensionCorners)
%          Body    : Mass, RollInertia, PitchInertia, HeightOfMassCenter (hb),
%                    AntiRollStiffnesses (1 x 2)
%          Arms    : Pivots and AxleKinds as given, and the ratios above, 4 x 1:
%                    BrakingRatios, DrivingRatios (0 without arms); and
%                    RollCenterHeights, 4 x 1
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters
%      fcn_VD_wheelsLayout
%      fcn_VD_fillSuspensionCorners
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      car = fcn_VD_dt14dofParameters(vehicleParameters);
%
%     See the script: script_test_fcn_VD_dt14dofParameters
%     for a full test suite.
%
% This function was written on 2026_12_30 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofParameters
%   % * First write (W156, D347 to D349)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofParameters
%   % * Added ArmPivots and AxleKinds, the suspension's swing arms (W157, Q441)
%   % * Added RollCenterHeights, the roll axis (W197)

% TO-DO:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu
% - Sourced values per vehicle (W037)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	vehicleParameters
	options.WheelMasses = 39
	options.RollInertia = 310
	options.PitchInertia = 1508
	options.NaturalFrequencies = 1.5
	options.DampingRatios = 0.45
	options.AntiRollStiffnesses = 0
	options.TireStiffnesses = 200000
	options.TireDampingRatios = 0.04
	options.TireRadii = 0.3
	options.TravelLimits = [-0.11 0.11]
	options.ArmPivots = []
	options.AxleKinds = "independent"
	options.RollCenterHeights = 0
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
	isPositive = @(value) isnumeric(value) && isscalar(value) && isfinite(value) && value > 0;
	if ~isstruct(vehicleParameters) || ~isscalar(vehicleParameters)
		error('fcn_VD_dt14dofParameters:vehicleParameters', 'vehicleParameters must be the standard parameter structure, or one from fcn_VD_brushModelParameters with Model="dt7dof".');
	end
	if ~isPositive(options.RollInertia) || ~isPositive(options.PitchInertia)
		error('fcn_VD_dt14dofParameters:inertia', 'RollInertia and PitchInertia must each be one number of kg*m^2, more than 0.');
	end
	if ~isnumeric(options.WheelMasses) || ~(isscalar(options.WheelMasses) || isequal(size(options.WheelMasses), [4 1])) || ~all(isfinite(options.WheelMasses)) || any(options.WheelMasses <= 0)
		error('fcn_VD_dt14dofParameters:wheelMasses', 'WheelMasses must be more than 0, in kg: one value, or 4 x 1 in the order FL RL RR FR.');
	end
	barStiffnesses = options.AntiRollStiffnesses;
	if ~isnumeric(barStiffnesses) || ~any(numel(barStiffnesses) == [1 2]) || ~all(isfinite(barStiffnesses)) || any(barStiffnesses < 0)
		error('fcn_VD_dt14dofParameters:antiRollStiffnesses', 'AntiRollStiffnesses must be 0 (no bar) or more, in N/m: one value, or [front rear].');
	end
	pivots = options.ArmPivots;
	if ~isempty(pivots) && (~isnumeric(pivots) || ~isequal(size(pivots), [2 2]) || any(isinf(pivots(:))) || any(isnan(pivots(:,1)) ~= isnan(pivots(:,2))) || any(pivots(:,1) <= 0))
		error('fcn_VD_dt14dofParameters:armPivots', 'ArmPivots must be [] or 2 x 2, [d e] of the front and of the rear axle in m, with d more than 0. A row of NaN gives no arms.');
	end
	if ~(ischar(options.AxleKinds) || isstring(options.AxleKinds)) || ~any(numel(string(options.AxleKinds)) == [1 2]) || ~all(ismember(string(options.AxleKinds), ["independent" "solid"]))
		error('fcn_VD_dt14dofParameters:axleKinds', 'AxleKinds must be "independent" or "solid": one value, or [front rear].');
	end
	centerHeights = options.RollCenterHeights;
	if ~isnumeric(centerHeights) || ~any(numel(centerHeights) == [1 2]) || ~all(isfinite(centerHeights))
		error('fcn_VD_dt14dofParameters:rollCenterHeights', 'RollCenterHeights must be finite, in m: one value, or [front rear].');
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
% The part dt7dof has too: the whole car, its tires, and where the wheels are
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
end
if flag_check_inputs && numel(vehicle.Re) ~= 4
	error('fcn_VD_dt14dofParameters:model', 'This brush-model structure is for another model; make it with fcn_VD_brushModelParameters(..., Model="dt7dof").');
end
layout = fcn_VD_wheelsLayout(4, vehicle, FigNum=-1);

% The body: what the wheels do not weigh
wheelMasses = options.WheelMasses.*ones(4,1);
body.Mass = vehicle.m - sum(wheelMasses);
if body.Mass <= 0
	error('fcn_VD_dt14dofParameters:bodyMass', 'The four wheels (%.0f kg) weigh as much as the whole car (%.0f kg) or more.', sum(wheelMasses), vehicle.m);
end
body.RollInertia = options.RollInertia;
body.PitchInertia = options.PitchInertia;
body.HeightOfMassCenter = (vehicle.m*vehicle.h_cg - sum(wheelMasses.*options.TireRadii))/body.Mass;
body.AntiRollStiffnesses = reshape(options.AntiRollStiffnesses, 1, []).*[1 1];

% The springs carry the body in balance: b/L of it in front, a/L in the rear
bodyMasses = body.Mass*(layout.Front*vehicle.b + layout.Rear*vehicle.a)/(2*vehicle.L);
corners = fcn_VD_fillSuspensionCorners(bodyMasses, NaturalFrequencies=options.NaturalFrequencies, DampingRatios=options.DampingRatios, ...
	WheelMasses=wheelMasses, TireStiffnesses=options.TireStiffnesses, TireDampingRatios=options.TireDampingRatios, ...
	TireRadii=options.TireRadii, TravelLimits=options.TravelLimits, FigNum=figNum);

% The arms: from each axle's pivot, how much of a tire's force along the car they
% turn into a push on the body. In braking the brakes hold on to the arm, so the
% force works as if applied at the road; so does the driving force of a solid axle,
% whose gears sit in it. An independent wheel is turned by a shaft from the body:
% its driving force works as if applied at the wheel's center
axleKinds = repmat(reshape(string(options.AxleKinds), 1, []), 1, 2);
arms = struct('Pivots', options.ArmPivots, 'AxleKinds', axleKinds(1:2), 'BrakingRatios', zeros(4,1), 'DrivingRatios', zeros(4,1), ...
	'RollCenterHeights', layout.Front(:)*options.RollCenterHeights(1) + layout.Rear(:)*options.RollCenterHeights(end));
if ~isempty(options.ArmPivots)
	axles = 2 - (layout.Front(:) > 0);                      % each wheel's axle: 1 front, 2 rear
	distances = options.ArmPivots(axles,1);
	heights = options.ArmPivots(axles,2);
	isIndependent = reshape(arms.AxleKinds(axles) == "independent", 4, 1);
	hasArms = ~isnan(distances);
	arms.BrakingRatios(hasArms) = heights(hasArms)./distances(hasArms);
	drivingHeights = heights - isIndependent.*vehicle.Re(:);
	arms.DrivingRatios(hasArms) = drivingHeights(hasArms)./distances(hasArms);
end

car = struct('Vehicle', vehicle, 'Layout', layout, 'Corners', corners, 'Body', body, 'Arms', arms);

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
