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
% FORMAT:
%
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speeds, ...
%          (MaxSteeringAngle=...), (MaxSteeringRate=...), ...
%          (FrictionCoefficient=...), (FigNum=...))
%
% INPUTS:
%
%      vehicleParameters: a structure with the wheelbase, either
%      DistancesWheelbase (the standard structure, for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat) or L, in meters.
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
%          MaxCurvatureSteering      1/m, tan(MaxSteeringAngle)/L
%          MaxCurvatureFriction      1/m, mu g / U^2
%          MaxCurvature              1/m, the smaller of the two
%          LimitedBy                 "steering" or "friction"
%          MaxUsableSteeringAngle    rad, the steering angle that gives
%                                    MaxCurvature: atan(L MaxCurvature)
%          MaxCurvatureRate          1/m/s, MaxSteeringRate / L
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
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
g = 9.81; % m/s^2
if isfield(vehicleParameters,'DistancesWheelbase')
	wheelbase = vehicleParameters.DistancesWheelbase;
else
	wheelbase = vehicleParameters.L;
end
speedColumn = speeds(:);
Nspeeds = numel(speedColumn);

maxCurvatureSteering = tan(options.MaxSteeringAngle)/wheelbase*ones(Nspeeds,1);
maxCurvatureFriction = options.FrictionCoefficient*g./speedColumn.^2;
maxCurvature = min(maxCurvatureSteering, maxCurvatureFriction);
limitedBy = repmat("steering", Nspeeds, 1);
limitedBy(maxCurvatureFriction < maxCurvatureSteering) = "friction";
maxUsableSteeringAngle = atan(wheelbase*maxCurvature);

capability = struct( ...
	'Speed', speedColumn, ...
	'Wheelbase', wheelbase, ...
	'MaxSteeringAngle', options.MaxSteeringAngle, ...
	'MaxSteeringRate', options.MaxSteeringRate, ...
	'FrictionCoefficient', options.FrictionCoefficient, ...
	'MaxCurvatureSteering', maxCurvatureSteering, ...
	'MaxCurvatureFriction', maxCurvatureFriction, ...
	'MaxCurvature', maxCurvature, ...
	'LimitedBy', limitedBy, ...
	'MaxUsableSteeringAngle', maxUsableSteeringAngle, ...
	'MaxCurvatureRate', options.MaxSteeringRate/wheelbase*ones(Nspeeds,1), ...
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
	semilogy(axesHandle, plotSpeeds, tan(options.MaxSteeringAngle)/wheelbase*ones(size(plotSpeeds)), 'b--', 'LineWidth', 1.5, 'DisplayName', 'steering limit');
	semilogy(axesHandle, plotSpeeds, options.FrictionCoefficient*g./plotSpeeds.^2, 'r--', 'LineWidth', 1.5, 'DisplayName', 'friction limit');
	semilogy(axesHandle, speedColumn, maxCurvature, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'the speeds asked for');
	set(axesHandle, 'YScale', 'log');
	xlabel(axesHandle, 'Speed (m/s)');
	ylabel(axesHandle, 'Largest curvature (1/m)');
	title(axesHandle, sprintf('Turning capability: wheelbase %.2f m, %.0f deg steering, \\mu = %.2f', ...
		wheelbase, options.MaxSteeringAngle*180/pi, options.FrictionCoefficient));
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
