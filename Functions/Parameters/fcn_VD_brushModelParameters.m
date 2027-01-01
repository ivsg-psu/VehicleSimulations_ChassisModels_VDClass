function [vehicle, tireGeometry] = fcn_VD_brushModelParameters(vehicleParameters, options)
%% fcn_VD_brushModelParameters
% Makes the parameter structure that the brush-tire models (st5dof,
% dt7dof) use, from the standard vehicle parameter structure (for example
% Data/vehicleParameters_2013ToyotaPriusFour.mat).
%
% The brush models were written with short field names (m, Izz, Iw, Re,
% a, b, L, d, h_cg, Ca, Cx) and need values the standard structure does
% not hold yet (wheel inertia, rolling radius, longitudinal stiffness).
% This function works them out, each by the rule recorded in README
% "Vehicle and road parameters" (decisions D048 to D054):
%   * Static load per wheel from the CG position: m g b/L/2 front,
%     m g a/L/2 rear.
%   * Tire size, contact patch and radii from the sidewall markings, the
%     wheel load and the inflation pressure: fcn_VD_tireGeometryFromSidewall
%     (D049). Re is the effective rolling radius.
%   * Wheel spin inertia: a solid disk, 1/2 m R0^2, of the wheel-plus-tire
%     mass (D048).
%   * Cornering stiffness: cornering coefficient x static load (D052).
%   * Longitudinal stiffness: cornering stiffness x (patch width / patch
%     length) (D051, D054).
%   * Drag: 1/2 rho Cd A, and rolling resistance coefficient (D052).
% For the single-track model (st5dof) each "wheel" is a whole axle, so
% loads, stiffnesses and inertias are two wheels' worth; for the
% double-track model (dt7dof) they are per wheel.
%
% FORMAT:
%
%      [vehicle, tireGeometry] = fcn_VD_brushModelParameters( ...
%          vehicleParameters, (Model=...), (WheelMass=...), ...
%          (TirePressureFront=...), (TirePressureRear=...), ...
%          (TreadWidthFraction=...), (DragCoefficient=...), ...
%          (FrontalArea=...), (AirDensity=...), ...
%          (RollingResistanceCoefficient=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: the standard structure. Fields used: Mass, Izz,
%      DistancesWheelbase, DistancesCGFromRearAxle, DistancesCGAboveGround,
%      DistancesFrontTrack, DistancesRearTrack, TireSidewallMarkings,
%      TireFrontCorneringCoefficient, TireRearCorneringCoefficient.
%
%      (OPTIONAL INPUTS, Name=Value; defaults are the 2013 Prius values of
%      README "Vehicle and road parameters")
%
%      Model: "st5dof" (default; values per axle, 2 x 1) or "dt7dof"
%      (values per wheel, 4 x 1 in README C5's order: front left, rear
%      left, rear right, front right; before 2026-12-19 it was FL FR RL RR).
%
%      WheelMass: one wheel plus tire, kg. Default 16.56 (36.5 lb, D048).
%
%      TirePressureFront, TirePressureRear: Pa. Defaults 35 and 33 psi
%      (241.3 and 227.5 kPa; estimates, D054).
%
%      TreadWidthFraction: contact patch width / section width. Default 1.
%
%      DragCoefficient: Cd. Default 0.25 (Toyota).
%
%      FrontalArea: m^2. Default 2.2 (estimate).
%
%      AirDensity: kg/m^3. Default 1.2 (sea level, about 20 C).
%
%      RollingResistanceCoefficient: Default 0.0116 (estimate).
%
%      FigNum: a figure number to plot the tires (through
%      fcn_VD_tireGeometryFromSidewall). -1 skips input checks (fast
%      mode). Default [] (no plot).
%
% OUTPUTS:
%
%      vehicle: the brush-model structure, with fields m, Izz, a, b, L, d
%      (mean track), h_cg, Iw, Re, Ca, Cx, contact_patch_length (the
%      patch's full length, front to back, m), friction_ratio (1), AeroDragFactor (N per (m/s)^2),
%      RollingResistanceCoefficient, and Model.
%
%      tireGeometry: the output of fcn_VD_tireGeometryFromSidewall for the
%      front and rear wheels (one wheel each).
%
% DEPENDENCIES:
%
%      fcn_VD_tireGeometryFromSidewall
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      vehicle = fcn_VD_brushModelParameters(vehicleParameters);
%
%     See the script: script_test_fcn_VD_brushModelParameters
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushModelParameters
%   % * First write (W036; D048 to D054)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushModelParameters
%   % * contact_patch_length documented as the patch's full length.
%   %   (B008: the brush moment code now halves it itself, D119.)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushModelParameters
%   % * dt7dof's per-wheel values in README C5's order FL RL RR FR
%   %   (W018, D223, D226)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushModelParameters
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - When the standard structure gets these fields (W037), read them from
%   there and keep these rules only as fallbacks.

arguments
	vehicleParameters
	options.Model = "st5dof"
	options.WheelMass = 16.56
	options.TirePressureFront = 35*6894.76
	options.TirePressureRear = 33*6894.76
	options.TreadWidthFraction = 1
	options.DragCoefficient = 0.25
	options.FrontalArea = 2.2
	options.AirDensity = 1.2
	options.RollingResistanceCoefficient = 0.0116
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

modelName = lower(string(options.Model));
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
	requiredFields = {'Mass','Izz','DistancesWheelbase','DistancesCGFromRearAxle','DistancesCGAboveGround', ...
		'DistancesFrontTrack','DistancesRearTrack','TireSidewallMarkings', ...
		'TireFrontCorneringCoefficient','TireRearCorneringCoefficient'};
	if ~isstruct(vehicleParameters)
		error('fcn_VD_brushModelParameters:notStruct', 'vehicleParameters must be the standard parameter structure.');
	end
	missingFields = requiredFields(~isfield(vehicleParameters, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_brushModelParameters:missingFields', 'vehicleParameters is missing: %s.', strjoin(missingFields, ', '));
	end
	if ~any(modelName == ["st5dof","dt7dof"])
		error('fcn_VD_brushModelParameters:badModel', 'Model must be "st5dof" or "dt7dof".');
	end
end

if flag_max_speed
	tireFigNum = -1;
else
	tireFigNum = options.FigNum;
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
g = 9.81;
m = vehicleParameters.Mass;
L = vehicleParameters.DistancesWheelbase;
b = vehicleParameters.DistancesCGFromRearAxle;
a = L - b;

% Static load on ONE wheel, front and rear
wheelLoads = m*g*[b; a]/L/2;

% Tire geometry for one front and one rear wheel
[tireGeometry] = fcn_VD_tireGeometryFromSidewall(vehicleParameters.TireSidewallMarkings, wheelLoads, ...
	[options.TirePressureFront; options.TirePressureRear], ...
	TreadWidthFraction=options.TreadWidthFraction, WheelMass=options.WheelMass, FigNum=tireFigNum);

% Per-wheel values, front and rear
wheelInertia = tireGeometry.WheelSpinInertia*[1; 1];
rollingRadius = tireGeometry.EffectiveRollingRadius;
corneringStiffness = [vehicleParameters.TireFrontCorneringCoefficient; vehicleParameters.TireRearCorneringCoefficient].*wheelLoads;
longitudinalStiffness = corneringStiffness.*(tireGeometry.ContactPatchWidth./tireGeometry.ContactPatchLength);
% The contact patch's FULL length, front to back (the brush moment and
% friction estimators halve it themselves: B008, D119)
patchLength = tireGeometry.ContactPatchLength;

vehicle = struct();
vehicle.Model = char(modelName);
vehicle.m = m;
vehicle.Izz = vehicleParameters.Izz;
vehicle.a = a;
vehicle.b = b;
vehicle.L = L;
vehicle.d = mean([vehicleParameters.DistancesFrontTrack vehicleParameters.DistancesRearTrack]);
vehicle.h_cg = vehicleParameters.DistancesCGAboveGround;
if modelName == "st5dof"
	% Each "wheel" of the single-track model is a whole axle: two wheels
	vehicle.Iw = 2*wheelInertia;
	vehicle.Re = rollingRadius;
	vehicle.Ca = 2*corneringStiffness;
	vehicle.Cx = 2*longitudinalStiffness;
	vehicle.contact_patch_length = patchLength;
else
	% Double track, README C5's order: [front left; rear left; rear right;
	% front right] (1 = the front axle's value, 2 = the rear's; W018)
	perWheel = [1; 2; 2; 1];
	vehicle.Iw = wheelInertia(perWheel);
	vehicle.Re = rollingRadius(perWheel);
	vehicle.Ca = corneringStiffness(perWheel);
	vehicle.Cx = longitudinalStiffness(perWheel);
	vehicle.contact_patch_length = patchLength(perWheel);
end
vehicle.friction_ratio = 1;   % sliding / static friction in the brush model
vehicle.AeroDragFactor = 0.5*options.AirDensity*options.DragCoefficient*options.FrontalArea;
vehicle.RollingResistanceCoefficient = options.RollingResistanceCoefficient;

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
% Nothing more is plotted here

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
