function capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, options)
%% fcn_VD_maneuverEnvelopesCapability
% How sharply a vehicle can turn, and how fast it can start turning, at a
% given speed: the vehicle's CAPABILITY, a signal passed UP from the
% vehicle to whoever plans its motion (design note
% Documentation_VDClass_ManeuverEnvelopes.md, section 2 step 1; D039).
%
% Two limits on the path's curvature (1 / turn radius), whichever is
% smaller wins:
%   * steering:  the road wheels turn at most MaxSteeringAngle, so
%                curvature <= tan(MaxSteeringAngle) / L (kinematic
%                bicycle, wheelbase L). This limit matters at low speed.
%   * friction:  the tires give at most mu g of sideways acceleration, and
%                a turn of curvature c at speed U needs U^2 c, so
%                curvature <= mu g / U^2. This limit matters at speed.
% And one limit on how fast the curvature can grow: the steering turns at
% most MaxSteeringRate, so curvature grows at most MaxSteeringRate / L per
% second (exact when driving straight, which is where a maneuver starts;
% at a large steering angle it can grow a little faster).
%
% Which model (option Model):
%   * "kinematic" (default): the wheels roll where they point, as above.
%   * "st2dof": the linear-tire bicycle model. Its tires make sideways
%     force only by slipping, so the same steering turns it less: in a
%     steady turn, steering = (L + K U^2) x curvature, where
%     K = (1/g)(1/cf - 1/cr) is the understeer gradient (rad per m/s^2;
%     cf, cr are the axles' cornering coefficients, 1/rad, the st2dof
%     parameters TireFrontCorneringCoefficient and
%     TireRearCorneringCoefficient). The friction limit on curvature is
%     the same (mu g / U^2), but it takes MORE steering to reach it: at
%     55 mph the Prius needs 3.07 deg where the kinematic bicycle needs
%     1.88 deg, 1.6 times as much (test case 20006; W041, L007).
%     The curvature rate and time are for the steering wheel alone: the
%     st2dof yaw rate then follows later, by its own time constant.
%     If K < 0 (oversteer) and U is at or above the critical speed
%     sqrt(-L/K), the st2dof has no steady turn: that speed's MaxCurvature
%     is NaN and LimitedBy is "unstable".
%
% FORMAT:
%
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, ...
%          (MaxSteeringAngle=...), (MaxSteeringRate=...), ...
%          (FrictionCoefficient=...), (Model=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: a structure with the wheelbase, either
%      DistancesWheelbase (the standard structure, for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat) or L, in meters.
%      For Model="st2dof" it also needs TireFrontCorneringCoefficient and
%      TireRearCorneringCoefficient (1/rad; times the axle's normal force
%      gives N/rad, as in fcn_VD_st2dofStateSpace).
%
%      speeds: one speed or a list of speeds, in m/s, all positive.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      MaxSteeringAngle: the largest road-wheel angle, rad. Default 30 deg
%      (the steering-angle test's default, D020).
%
%      MaxSteeringRate: the fastest road-wheel angle change, rad/s.
%      Default 30 deg/s (D020, D058). Pass your own value: the right rate
%      depends on comfort settings, how the vehicle is built, and more
%      (D058). For reference, fcn_VD_steeringApplyRateLimit suggests 1 to
%      3 deg/s for highway driving and 20 to 35 deg/s at parking-lot
%      speeds; at highway speed this choice changes how long a maneuver
%      takes to reach full curvature.
%
%      FrictionCoefficient: tire-road friction. Default 0.75 (dry; see
%      fcn_VD_roadFrictionCoefficient).
%
%      Model: "kinematic" (default) or "st2dof" (see above).
%
%      FigNum: a figure number to plot the limits against speed. If -1,
%      skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      capability: a structure; every field that depends on speed is a
%      column, one row per speed:
%          Speed                     m/s
%          Wheelbase                 m
%          MaxSteeringAngle          rad (the input)
%          MaxSteeringRate           rad/s (the input)
%          FrictionCoefficient       (the input)
%          Model                     "kinematic" or "st2dof" (the input)
%          UndersteerGradient        rad per m/s^2, K (0 for kinematic)
%          MaxCurvatureSteering      1/m, tan(MaxSteeringAngle)/L
%                                    (st2dof: MaxSteeringAngle/(L + K U^2))
%          MaxCurvatureFriction      1/m, mu g / U^2
%          MaxCurvature              1/m, the smaller of the two
%          LimitedBy                 "steering", "friction" or "unstable"
%          MaxUsableSteeringAngle    rad, the steering angle that gives
%                                    MaxCurvature: atan(L MaxCurvature)
%                                    (st2dof: (L + K U^2) MaxCurvature)
%          MaxCurvatureRate          1/m/s, MaxSteeringRate / L
%                                    (st2dof: MaxSteeringRate/(L + K U^2),
%                                    the steady-turn gain)
%          TimeToMaxCurvature        s, MaxUsableSteeringAngle /
%                                    MaxSteeringRate, from straight
%          MaxLateralAcceleration    m/s^2, U^2 MaxCurvature
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesCapability
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverCapability
%   % * First write (W040 step 3; design note section 2 step 1)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCapability
%   % * Renamed from fcn_VD_maneuverCapability so the name points to its folder (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCapability
%   % * Option Model="st2dof" (W041, L007): the steering that reaches the
%   %   friction limit when the tires need slip (understeer gradient);
%   %   output fields Model and UndersteerGradient. Calls without Model
%   %   give the same numbers as before.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCapability
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCapability
%   % * The plot's title gives the steering limit in radians, degrees
%   %   beside it (card #44, D187)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCapability
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

arguments
	vehicleParameters
	speeds
	options.MaxSteeringAngle = 30*pi/180
	options.MaxSteeringRate = 30*pi/180
	options.FrictionCoefficient = 0.75
	options.Model (1,1) string = "kinematic"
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
	if ~isstruct(vehicleParameters) || ~(isfield(vehicleParameters,'DistancesWheelbase') || isfield(vehicleParameters,'L'))
		error('fcn_VD_maneuverEnvelopesCapability:noWheelbase', ...
			'vehicleParameters must be a structure with DistancesWheelbase or L (m).');
	end
	if ~isnumeric(speeds) || isempty(speeds) || any(speeds(:) <= 0)
		error('fcn_VD_maneuverEnvelopesCapability:badSpeeds', 'speeds must be positive numbers (m/s).');
	end
	limitValues = [options.MaxSteeringAngle options.MaxSteeringRate options.FrictionCoefficient];
	if ~isnumeric(limitValues) || numel(limitValues)~=3 || any(limitValues <= 0)
		error('fcn_VD_maneuverEnvelopesCapability:badLimits', ...
			'MaxSteeringAngle, MaxSteeringRate and FrictionCoefficient must each be one positive number.');
	end
	if options.MaxSteeringAngle >= pi/2
		error('fcn_VD_maneuverEnvelopesCapability:badLimits', 'MaxSteeringAngle must be below 90 degrees (pi/2 rad).');
	end
	if ~any(options.Model == ["kinematic" "st2dof"])
		error('fcn_VD_maneuverEnvelopesCapability:badModel', 'Model must be "kinematic" or "st2dof", not "%s".', options.Model);
	end
	if options.Model == "st2dof"
		corneringNames = ["TireFrontCorneringCoefficient" "TireRearCorneringCoefficient"];
		if ~all(isfield(vehicleParameters, corneringNames))
			error('fcn_VD_maneuverEnvelopesCapability:noCornering', ...
				'Model="st2dof" needs vehicleParameters.TireFrontCorneringCoefficient and TireRearCorneringCoefficient (1/rad).');
		end
		if vehicleParameters.TireFrontCorneringCoefficient <= 0 || vehicleParameters.TireRearCorneringCoefficient <= 0
			error('fcn_VD_maneuverEnvelopesCapability:noCornering', 'The cornering coefficients must be positive (1/rad).');
		end
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
g = 9.81; % m/s^2
if isfield(vehicleParameters,'DistancesWheelbase')
	wheelbase = vehicleParameters.DistancesWheelbase;
else
	wheelbase = vehicleParameters.L;
end
speedColumn = speeds(:);
Nspeeds = numel(speedColumn);

maxCurvatureFriction = options.FrictionCoefficient*g./speedColumn.^2;
if options.Model == "st2dof"
	% Steady turn of the linear-tire bicycle: steering = (L + K U^2) x curvature.
	% K = (m/L)(b/Caf - a/Car) with Caf = cf m g b/L and Car = cr m g a/L
	% (fcn_VD_st2dofStateSpace) simplifies to (1/g)(1/cf - 1/cr).
	understeerGradient = (1/g)*(1/vehicleParameters.TireFrontCorneringCoefficient - 1/vehicleParameters.TireRearCorneringCoefficient);
	steeringPerCurvature = wheelbase + understeerGradient*speedColumn.^2;   % m, rad of steering per 1/m of curvature
	flagUnstable = steeringPerCurvature <= 0;                               % at or above the critical speed (oversteer only)
	steeringPerCurvature(flagUnstable) = NaN;
	maxCurvatureSteering = options.MaxSteeringAngle./steeringPerCurvature;
else
	understeerGradient = 0;
	flagUnstable = false(Nspeeds,1);
	maxCurvatureSteering = tan(options.MaxSteeringAngle)/wheelbase*ones(Nspeeds,1);
end
maxCurvature = min(maxCurvatureSteering, maxCurvatureFriction);
maxCurvature(flagUnstable) = NaN;   % min() would have skipped the NaN
limitedBy = repmat("steering", Nspeeds, 1);
limitedBy(maxCurvatureFriction < maxCurvatureSteering) = "friction";
limitedBy(flagUnstable) = "unstable";
if options.Model == "st2dof"
	maxUsableSteeringAngle = steeringPerCurvature.*maxCurvature;
	maxCurvatureRate = options.MaxSteeringRate./steeringPerCurvature;
else
	maxUsableSteeringAngle = atan(wheelbase*maxCurvature);
	maxCurvatureRate = options.MaxSteeringRate/wheelbase*ones(Nspeeds,1);
end

capability = struct( ...
	'Speed', speedColumn, ...
	'Wheelbase', wheelbase, ...
	'MaxSteeringAngle', options.MaxSteeringAngle, ...
	'MaxSteeringRate', options.MaxSteeringRate, ...
	'FrictionCoefficient', options.FrictionCoefficient, ...
	'Model', options.Model, ...
	'UndersteerGradient', understeerGradient, ...
	'MaxCurvatureSteering', maxCurvatureSteering, ...
	'MaxCurvatureFriction', maxCurvatureFriction, ...
	'MaxCurvature', maxCurvature, ...
	'LimitedBy', limitedBy, ...
	'MaxUsableSteeringAngle', maxUsableSteeringAngle, ...
	'MaxCurvatureRate', maxCurvatureRate, ...
	'TimeToMaxCurvature', maxUsableSteeringAngle/options.MaxSteeringRate, ...
	'MaxLateralAcceleration', speedColumn.^2.*maxCurvature);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plotSpeeds = linspace(0.5, max([speedColumn; 40]), 300)';
	if options.Model == "st2dof"
		plotSteeringLimit = options.MaxSteeringAngle./(wheelbase + understeerGradient*plotSpeeds.^2);
		plotSteeringLimit(plotSteeringLimit <= 0) = NaN;   % past the critical speed (oversteer)
	else
		plotSteeringLimit = tan(options.MaxSteeringAngle)/wheelbase*ones(size(plotSpeeds));
	end
	semilogy(axesHandle, plotSpeeds, plotSteeringLimit, 'b--', 'LineWidth', 1.5, 'DisplayName', sprintf('steering limit (%s)', options.Model));
	semilogy(axesHandle, plotSpeeds, options.FrictionCoefficient*g./plotSpeeds.^2, 'r--', 'LineWidth', 1.5, 'DisplayName', 'friction limit');
	semilogy(axesHandle, speedColumn, maxCurvature, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'the speeds asked for');
	set(axesHandle, 'YScale', 'log');
	xlabel(axesHandle, 'Speed (m/s)');
	ylabel(axesHandle, 'Largest curvature (1/m)');
	title(axesHandle, sprintf('Turning capability (%s): wheelbase %.2f m, %.3f rad (%.0f deg) steering, \\mu = %.2f', ...
		options.Model, wheelbase, options.MaxSteeringAngle, options.MaxSteeringAngle*180/pi, options.FrictionCoefficient));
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
