function vehicleParameters = fcn_VD_vehicleParameterTemplate(options)
%% fcn_VD_vehicleParameterTemplate
% The empty vehicle-parameter structure: every field a VDClass vehicle file
% holds, empty, each with its companions _Text (what it means),
% _PrintFormat, _AllowableRange and _Units. The one list of vehicle fields
% ("one list in one place"): fcn_VD_getStudentVehicle asks for them in this
% order, and fcn_VD_vehicleParameterWindow shows them with these meanings
% and units, also for a file saved before a field was added.
%
% FORMAT:
%
%      vehicleParameters = fcn_VD_vehicleParameterTemplate((FigNum=...))
%
% INPUTS:
%
%      (none)
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode. Nothing is drawn. Default [].
%
% OUTPUTS:
%
%      vehicleParameters: the template structure (values empty; the tire
%      structures TireFront and TireRear as empty structures).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      template = fcn_VD_vehicleParameterTemplate;
%      template.DistancesWheelbase_Text
%
%     See the script: script_test_fcn_VD_vehicleParameterTemplate
%     for a full test suite.
%
% This function was written on 2026_12_18 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterTemplate
%   % * First write (W127): the template moved out of
%   %   fcn_VD_getStudentVehicle (where it was fcn_INTERNAL_fillTemplate,
%   %   written 2026_10_30 by S. Brennan), unchanged, so demo 9's window
%   %   reads the same list
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_vehicleParameterTemplate
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu
% - (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults.
arguments
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
if flag_max_speed
	flag_do_debug = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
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
% The arguments block above checks the inputs; the rest is checked where it is used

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
% (the list of fields: EDIT HERE to add a field)
vehicleParameters = struct;

% Fill in descriptors
vehicleParameters.Year = [];
vehicleParameters.Year_Text = 'the model year of the vehicle (example: 2013)';
vehicleParameters.Year_PrintFormat = '%.0d';
vehicleParameters.Year_AllowableRange = [1800 2050];
vehicleParameters.Year_Units = [];

vehicleParameters.Make = [];
vehicleParameters.Make_Text = 'the make of the vehicle - the company name or brand (e.g., Toyota)';
vehicleParameters.Make_PrintFormat = '%s';
vehicleParameters.Make_AllowableRange = [];
vehicleParameters.Make_Units = [];

vehicleParameters.Model = [];
vehicleParameters.Model_Text = 'the model of the vehicle - the specific product line or name given to the vehicle by the manufacturer (e.g., Camry, Prius, or RAV4)';
vehicleParameters.Model_PrintFormat = '%s';
vehicleParameters.Model_AllowableRange = [];
vehicleParameters.Model_Units = [];

vehicleParameters.Trim = [];
vehicleParameters.Trim_Text = 'the trim line of the vehicle - the specific package level or feature set of the model (e.g., LE, XLE, or Limited)';
vehicleParameters.Trim_PrintFormat = '%s';
vehicleParameters.Trim_AllowableRange = [];
vehicleParameters.Trim_Units = [];

% Masses
vehicleParameters.Mass= [];
vehicleParameters.Mass_Text = 'the test mass of the vehicle - the mass being tested (should be between curb and gross masses), in kg';
vehicleParameters.Mass_PrintFormat = '%.2f';
vehicleParameters.Mass_AllowableRange = [100 9000];
vehicleParameters.Mass_Units = 'kg';

vehicleParameters.MassCurb= [];
vehicleParameters.MassCurb_Text = 'the base curb mass of the vehicle - the empty weight, in kg';
vehicleParameters.MassCurb_PrintFormat = '%.2f';
vehicleParameters.MassCurb_AllowableRange = [100 9000];
vehicleParameters.MassCurb_Units = 'kg';

vehicleParameters.MassGross= [];
vehicleParameters.MassGross_Text = 'the gross mass of the vehicle weight - the maximum fully loaded mass including passengers and cargo, in kg';
vehicleParameters.MassGross_PrintFormat = '%.2f';
vehicleParameters.MassGross_AllowableRange = [100 9000];
vehicleParameters.MassGross_Units = 'kg';

vehicleParameters.MassCurbFrontAxle = [];
vehicleParameters.MassCurbFrontAxle_Text = 'the front-axle curb mass of the vehicle, in kg';
vehicleParameters.MassCurbFrontAxle_PrintFormat = '%.2f';
vehicleParameters.MassCurbFrontAxle_AllowableRange = [100 9000];
vehicleParameters.MassCurbFrontAxle_Units = 'kg';

vehicleParameters.MassCurbRearAxle = [];
vehicleParameters.MassCurbRearAxle_Text = 'the rear-axle curb mass of the vehicle, in kg';
vehicleParameters.MassCurbRearAxle_PrintFormat = '%.2f';
vehicleParameters.MassCurbRearAxle_AllowableRange = [100 9000];
vehicleParameters.MassCurbRearAxle_Units = 'kg';

% Inertias
vehicleParameters.Ixx= [];
vehicleParameters.Ixx_Text = 'the test x-axis moment of inertia of the vehicle (roll), in kg-m^2';
vehicleParameters.Ixx_PrintFormat = '%.2f';
vehicleParameters.Ixx_AllowableRange = [1 90000];
vehicleParameters.Ixx_Units = 'kg-m^2';

vehicleParameters.IxxCurb= [];
vehicleParameters.IxxCurb_Text = 'the curb x-axis moment of inertia of the vehicle (roll)  - the minimum value, in kg-m^2';
vehicleParameters.IxxCurb_PrintFormat = '%.2f';
vehicleParameters.IxxCurb_AllowableRange = [1 90000];
vehicleParameters.IxxCurb_Units = 'kg-m^2';

vehicleParameters.IxxGross= [];
vehicleParameters.IxxGross_Text = 'the gross x-axis moment of inertia of the vehicle (roll) - the maximum value, in kg-m^2';
vehicleParameters.IxxGross_PrintFormat = '%.2f';
vehicleParameters.IxxGross_AllowableRange = [1 90000];
vehicleParameters.IxxGross_Units = 'kg-m^2';

vehicleParameters.Iyy= [];
vehicleParameters.Iyy_Text = 'the test y-axis moment of inertia of the vehicle (pitch), in kg-m^2';
vehicleParameters.Iyy_PrintFormat = '%.2f';
vehicleParameters.Iyy_AllowableRange = [1 90000];
vehicleParameters.Iyy_Units = 'kg-m^2';

vehicleParameters.IyyCurb= [];
vehicleParameters.IyyCurb_Text = 'the curb y-axis moment of inertia of the vehicle (pitch)  - the minimum value, in kg-m^2';
vehicleParameters.IyyCurb_PrintFormat = '%.2f';
vehicleParameters.IyyCurb_AllowableRange = [1 90000];
vehicleParameters.IyyCurb_Units = 'kg-m^2';

vehicleParameters.IyyGross= [];
vehicleParameters.IyyGross_Text = 'the gross y-axis moment of inertia of the vehicle (pitch) - the maximum value, in kg-m^2';
vehicleParameters.IyyGross_PrintFormat = '%.2f';
vehicleParameters.IyyGross_AllowableRange = [1 90000];
vehicleParameters.IyyGross_Units = 'kg-m^2';

vehicleParameters.Izz= [];
vehicleParameters.Izz_Text = 'the test x-axis moment of inertia of the vehicle (yaw), in kg-m^2';
vehicleParameters.Izz_PrintFormat = '%.2f';
vehicleParameters.Izz_AllowableRange = [1 90000];
vehicleParameters.Izz_Units = 'kg-m^2';

vehicleParameters.IzzCurb= [];
vehicleParameters.IzzCurb_Text = 'the curb x-axis moment of inertia of the vehicle (yaw)  - the minimum value, in kg-m^2';
vehicleParameters.IzzCurb_PrintFormat = '%.2f';
vehicleParameters.IzzCurb_AllowableRange = [1 90000];
vehicleParameters.IzzCurb_Units = 'kg-m^2';

vehicleParameters.IzzGross= [];
vehicleParameters.IzzGross_Text = 'the gross x-axis moment of inertia of the vehicle (yaw) - the maximum value, in kg-m^2';
vehicleParameters.IzzGross_PrintFormat = '%.2f';
vehicleParameters.IzzGross_AllowableRange = [1 90000];
vehicleParameters.IzzGross_Units = 'kg-m^2';

% Distances
vehicleParameters.DistancesWheelbase = [];
vehicleParameters.DistancesWheelbase_Text = 'the wheel base distance - the distance from the center of the front tires to the center of the rear tires - of the vehicle, in m';
vehicleParameters.DistancesWheelbase_PrintFormat = '%.3f';
vehicleParameters.DistancesWheelbase_AllowableRange = [0.01 90];
vehicleParameters.DistancesWheelbase_Units = 'm';

vehicleParameters.DistancesLength = [];
vehicleParameters.DistancesLength_Text = 'the vehicle length - the distance from the rearmost part of the rear bumper to frontmost part of the front bumper - of the vehicle, in m';
vehicleParameters.DistancesLength_PrintFormat = '%.3f';
vehicleParameters.DistancesLength_AllowableRange = [0.01 90];
vehicleParameters.DistancesLength_Units = 'm';

vehicleParameters.DistancesFrontOverhang = [];
vehicleParameters.DistancesFrontOverhang_Text = 'the front overhang distance - the distance from the center of the front axle to the front-most location of the front bumper, in m';
vehicleParameters.DistancesFrontOverhang_PrintFormat = '%.3f';
vehicleParameters.DistancesFrontOverhang_AllowableRange = [0.01 90];
vehicleParameters.DistancesFrontOverhang_Units = 'm';

vehicleParameters.DistancesRearOverhang = [];
vehicleParameters.DistancesRearOverhang_Text = 'the rear overhang distance - the distance from the center of the rear axle to the rear-most location of the rear bumper, in m';
vehicleParameters.DistancesRearOverhang_PrintFormat = '%.3f';
vehicleParameters.DistancesRearOverhang_AllowableRange = [0.01 90];
vehicleParameters.DistancesRearOverhang_Units = 'm';

vehicleParameters.DistancesFrontTrack = [];
vehicleParameters.DistancesFrontTrack_Text = 'the front track distance - the distance from the center of the front right tires to the center of the front left tires - of the vehicle, in m';
vehicleParameters.DistancesFrontTrack_PrintFormat = '%.3f';
vehicleParameters.DistancesFrontTrack_AllowableRange = [0.01 90];
vehicleParameters.DistancesFrontTrack_Units = 'm';

vehicleParameters.DistancesRearTrack = [];
vehicleParameters.DistancesRearTrack_Text = 'the rear track distance - the distance from the center of the rear right tires to the center of the rear left tires - of the vehicle, in m';
vehicleParameters.DistancesRearTrack_PrintFormat = '%.3f';
vehicleParameters.DistancesRearTrack_AllowableRange = [0.01 90];
vehicleParameters.DistancesRearTrack_Units = 'm';

vehicleParameters.DistancesWidth = [];
vehicleParameters.DistancesWidth_Text = 'the vehicle width - the distance from the rightmost to leftmost component, usually excluding the mirrors - of the vehicle, in m';
vehicleParameters.DistancesWidth_PrintFormat = '%.3f';
vehicleParameters.DistancesWidth_AllowableRange = [0.01 90];
vehicleParameters.DistancesWidth_Units = 'm';

vehicleParameters.DistancesWidthWithMirrors = [];
vehicleParameters.DistancesWidthWithMirrors_Text = 'the vehicle width with mirrors - the distance from the rightmost to leftmost component, INCLUDING the mirrors - of the vehicle, in m';
vehicleParameters.DistancesWidthWithMirrors_PrintFormat = '%.3f';
vehicleParameters.DistancesWidthWithMirrors_AllowableRange = [0.01 90];
vehicleParameters.DistancesWidthWithMirrors_Units = 'm';

vehicleParameters.DistancesHeight = [];
vehicleParameters.DistancesHeight_Text = 'the vehicle height - the distance from the ground to the top-most part of the vehicle, excluding any antennas, in m';
vehicleParameters.DistancesHeight_PrintFormat = '%.3f';
vehicleParameters.DistancesHeight_AllowableRange = [0.01 90];
vehicleParameters.DistancesHeight_Units = 'm';

vehicleParameters.DistancesGroundClearance = [];
vehicleParameters.DistancesGroundClearance_Text = 'the ground clearance - the distance from the ground to the bottom-most part of the vehicle, excluding the tires, in m';
vehicleParameters.DistancesGroundClearance_PrintFormat = '%.3f';
vehicleParameters.DistancesGroundClearance_AllowableRange = [0.01 90];
vehicleParameters.DistancesGroundClearance_Units = 'm';

vehicleParameters.DistancesCGFromRearAxle = [];
vehicleParameters.DistancesCGFromRearAxle_Text = 'the CG distance forward from the center of the rear axle of the vehicle, in m';
vehicleParameters.DistancesCGFromRearAxle_PrintFormat = '%.3f';
vehicleParameters.DistancesCGFromRearAxle_AllowableRange = [0.01 90];
vehicleParameters.DistancesCGFromRearAxle_Units = 'm';

vehicleParameters.DistancesCGAboveGround = [];
vehicleParameters.DistancesCGAboveGround_Text = 'the CG distance of the vehicle above the ground, in m';
vehicleParameters.DistancesCGAboveGround_PrintFormat = '%.3f';
vehicleParameters.DistancesCGAboveGround_AllowableRange = [0.01 90];
vehicleParameters.DistancesCGAboveGround_Units = 'm';

% Tires
vehicleParameters.TireSidewallMarkings = [];
vehicleParameters.TireSidewallMarkings_Text = 'the tire sidewall markings for the vehicle (example: 195/65R15)';
vehicleParameters.TireSidewallMarkings_PrintFormat = '%s';
vehicleParameters.TireSidewallMarkings_AllowableRange = [];
vehicleParameters.TireSidewallMarkings_Units = [];

vehicleParameters.TireFrontCorneringCoefficient = [];
vehicleParameters.TireFrontCorneringCoefficient_Text = 'the front tire cornering coefficient - the cornering stiffness divided by the normal force, in units of 1/rad (typical values are 10 rad^-1)';
vehicleParameters.TireFrontCorneringCoefficient_PrintFormat = '%.3f';
vehicleParameters.TireFrontCorneringCoefficient_AllowableRange = [0.01 90];
vehicleParameters.TireFrontCorneringCoefficient_Units = '1/rad';

vehicleParameters.TireRearCorneringCoefficient = [];
vehicleParameters.TireRearCorneringCoefficient_Text = 'the rear tire cornering coefficient - the cornering stiffness divided by the normal force, in units of 1/rad (typical values are 14 rad^-1)';
vehicleParameters.TireRearCorneringCoefficient_PrintFormat = '%.3f';
vehicleParameters.TireRearCorneringCoefficient_AllowableRange = [0.01 90];
vehicleParameters.TireRearCorneringCoefficient_Units = '1/rad';

% Pneumatic trail (W078, Sean 2026-12-17 10:23 PM: needed before the tire
% work). How far behind the contact patch's center the lateral force acts
% at small slip; aligning moment = -lateral force x trail
vehicleParameters.TireFrontPneumaticTrail = [];
vehicleParameters.TireFrontPneumaticTrail_Text = 'the front tire pneumatic trail at small slip, in m (typical 0.025 to 0.035 m; about the contact-patch length / 6 in the brush model)';
vehicleParameters.TireFrontPneumaticTrail_PrintFormat = '%.4f';
vehicleParameters.TireFrontPneumaticTrail_AllowableRange = [0 0.2];
vehicleParameters.TireFrontPneumaticTrail_Units = 'm';

vehicleParameters.TireRearPneumaticTrail = [];
vehicleParameters.TireRearPneumaticTrail_Text = 'the rear tire pneumatic trail at small slip, in m (typical 0.025 to 0.035 m; about the contact-patch length / 6 in the brush model)';
vehicleParameters.TireRearPneumaticTrail_PrintFormat = '%.4f';
vehicleParameters.TireRearPneumaticTrail_AllowableRange = [0 0.2];
vehicleParameters.TireRearPneumaticTrail_Units = 'm';

% Kingpin (steering) axis of the front wheels (W078): the line the wheel
% steers about. Seen from the front it leans inward (inclination); seen
% from the side it leans back (caster). Where it meets the ground sets the
% scrub radius (sideways, from the patch's center) and the mechanical
% trail (ahead of the patch's center)
vehicleParameters.SteeringAxisInclination = [];
vehicleParameters.SteeringAxisInclination_Text = 'the kingpin (steering) axis inclination seen from the front, top leaning inward, in rad (typical 0.17 to 0.26 rad, 10 to 15 deg)';
vehicleParameters.SteeringAxisInclination_PrintFormat = '%.4f';
vehicleParameters.SteeringAxisInclination_AllowableRange = [0 0.5];
vehicleParameters.SteeringAxisInclination_Units = 'rad';

vehicleParameters.SteeringCasterAngle = [];
vehicleParameters.SteeringCasterAngle_Text = 'the caster angle, the kingpin axis seen from the side, top leaning rearward, in rad (typical 0.03 to 0.12 rad, 2 to 7 deg)';
vehicleParameters.SteeringCasterAngle_PrintFormat = '%.4f';
vehicleParameters.SteeringCasterAngle_AllowableRange = [-0.2 0.3];
vehicleParameters.SteeringCasterAngle_Units = 'rad';

vehicleParameters.SteeringScrubRadius = [];
vehicleParameters.SteeringScrubRadius_Text = 'the scrub radius, how far the kingpin axis meets the ground inboard (+) or outboard (-) of the contact patch''s center, in m (typical -0.02 to 0.05 m)';
vehicleParameters.SteeringScrubRadius_PrintFormat = '%.4f';
vehicleParameters.SteeringScrubRadius_AllowableRange = [-0.1 0.1];
vehicleParameters.SteeringScrubRadius_Units = 'm';

vehicleParameters.SteeringMechanicalTrail = [];
vehicleParameters.SteeringMechanicalTrail_Text = 'the mechanical (caster) trail, how far the kingpin axis meets the ground ahead of the contact patch''s center, in m (about the loaded radius x tan(caster); typical 0.01 to 0.04 m)';
vehicleParameters.SteeringMechanicalTrail_PrintFormat = '%.4f';
vehicleParameters.SteeringMechanicalTrail_AllowableRange = [-0.05 0.1];
vehicleParameters.SteeringMechanicalTrail_Units = 'm';

% Tires, for the tire models' one interface (fcn_VD_tireModel; Q024 A,
% D205). Structures, not asked: filled from the fields above by
% fcn_VD_tireDefaultParameters each time the vehicle is saved.
vehicleParameters.TireFront = struct();
vehicleParameters.TireFront_Text = 'the front tire''s parameters for fcn_VD_tireModel (a structure, filled from the fields above by fcn_VD_tireDefaultParameters; not asked)';
vehicleParameters.TireFront_Units = [];

vehicleParameters.TireRear = struct();
vehicleParameters.TireRear_Text = 'the rear tire''s parameters for fcn_VD_tireModel (a structure, filled from the fields above by fcn_VD_tireDefaultParameters; not asked)';
vehicleParameters.TireRear_Units = [];

% Turn Radius
vehicleParameters.MinimumTurnRadius = [];
vehicleParameters.MinimumTurnRadius_Text = 'the minimum turn radius of the vehicle, in meters';
vehicleParameters.MinimumTurnRadius_PrintFormat = '%.2f';
vehicleParameters.MinimumTurnRadius_AllowableRange = [1 100];
vehicleParameters.MinimumTurnRadius_Units = 'm';

% Engine
vehicleParameters.EngineDisplacement = [];
vehicleParameters.EngineDisplacement_Text = 'the engine displacement, in liters';
vehicleParameters.EngineDisplacement_PrintFormat = '%.2f';
vehicleParameters.EngineDisplacement_AllowableRange = [1 100];
vehicleParameters.EngineDisplacement_Units = 'L';

vehicleParameters.EngineCylinders = [];
vehicleParameters.EngineCylinders_Text = 'the number of cylinders';
vehicleParameters.EngineCylinders_PrintFormat = '%.0d';
vehicleParameters.EngineCylinders_AllowableRange = [1 50];
vehicleParameters.EngineCylinders_Units = [];

vehicleParameters.EnginePeakHorsepower = [];
vehicleParameters.EnginePeakHorsepower_Text = 'the peak power of the engine, in horsepower';
vehicleParameters.EnginePeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EnginePeakHorsepower_AllowableRange = [1 5000];
vehicleParameters.EnginePeakHorsepower_Units = 'hp';

vehicleParameters.EngineSpeedAtPeakHorsepower = [];
vehicleParameters.EngineSpeedAtPeakHorsepower_Text = 'the engine speed at peak power, in RPM';
vehicleParameters.EngineSpeedAtPeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EngineSpeedAtPeakHorsepower_AllowableRange = [1 100000];
vehicleParameters.EngineSpeedAtPeakHorsepower_Units = 'rpm';

vehicleParameters.EngineTorqueAtPeakHorsepower = [];
vehicleParameters.EngineTorqueAtPeakHorsepower_Text = 'the engine torque at peak power, in ft-lb';
vehicleParameters.EngineTorqueAtPeakHorsepower_PrintFormat = '%.2f';
vehicleParameters.EngineTorqueAtPeakHorsepower_AllowableRange = [1 10000];
vehicleParameters.EngineTorqueAtPeakHorsepower_Units = 'ft-lb';

vehicleParameters.AccelerationZeroToSixtyTime = [];
vehicleParameters.AccelerationZeroToSixtyTime_Text = 'the 0 to 60 mph fastest time, in seconds';
vehicleParameters.AccelerationZeroToSixtyTime_PrintFormat = '%.2f';
vehicleParameters.AccelerationZeroToSixtyTime_AllowableRange = [0 1000];
vehicleParameters.AccelerationZeroToSixtyTime_Units = 'sec';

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
