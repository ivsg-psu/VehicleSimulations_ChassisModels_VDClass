function speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, options)
%% fcn_VD_planSpeedFrictionLimited
% Plans the fastest speed along a path that the tires allow: "as fast as
% possible", the way a racing driver brakes before a curve, corners at the
% grip limit, and speeds up out of it. Three steps:
%
%   1. Round the corners. A path from a map (fcn_VD_osmRouteToPath) is
%      straight pieces joined at sharp corners; a Gaussian smoothing over
%      SmoothingLength meters turns them into curves a car can drive, and
%      the curvature (1/radius) is found along the smoothed path.
%   2. The cornering limit at each point: lateral acceleration U^2 * kappa
%      may not pass the grip, so U <= sqrt(aGrip / |kappa|), with aGrip =
%      FrictionUse * mu * g. Also capped at MaxSpeed, and at the speed
%      limits, if given.
%   3. The friction circle, forward and backward. The tire's grip is
%      shared: what cornering uses is not left for speeding up or braking,
%      so the forward or backward acceleration may be at most
%      sqrt(aGrip^2 - aLateral^2). Going forward from the start, the speed
%      can rise only that fast (and no faster than the engine's power
%      allows, P / (m U)); going backward from the end, it must fall no
%      faster than that, which says where braking must begin.
%
% The plan is what a speed controller follows (fcn_VD_controllerDriverSpeedPlan),
% while a steering controller follows the smoothed path it gives.
%
% An older planner, fcn_VD_computeSpeedProfile (A. Batchu, after Gao), does
% steps 2 and 3 too, from a curvature. Use that one for a road with grade
% or with friction that changes along it. This one starts from a path
% [X Y], rounds its corners, and adds the engine's power and a speed limit
% at each point. Where both apply they agree (tested).
%
% FORMAT:
%
%      speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, ...
%          vehicleParameters, (FrictionCoefficient=...), ...
%          (FrictionUse=...), (StartSpeed=...), (EndSpeed=...), ...
%          (MaxSpeed=...), (SpeedLimits=...), (SmoothingLength=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      referencePath: N x 2 [X Y] path, m, points about evenly spaced (N
%      >= 10), for example from fcn_VD_osmRouteToPath.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat); the mass and
%      EnginePeakHorsepower are used.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: tire-road friction mu. Default 0.75 (dry, the
%      chassis models' default).
%
%      FrictionUse: the share of mu*g the plan may use, from 0 to 1. Less
%      than 1 leaves a margin for the controllers' errors. Default 0.85.
%
%      StartSpeed, EndSpeed: m/s at the first and last points. Default 2
%      each (rolling off, and arriving).
%
%      MaxSpeed: a cap on the speed anywhere, m/s. Default 45 (about 100
%      mph).
%
%      SpeedLimits: [] (default: none) or N x 1 speed limits at the path's
%      points, m/s (NaN where there is none), for example from
%      fcn_VD_osmRouteToPath, to plan a drive that keeps to the law.
%
%      SmoothingLength: meters over which the corners are rounded (the
%      width of the Gaussian window). Default 25.
%
%      FigNum: a figure number to plot the speed plan against distance. If
%      -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      speedPlan: a structure with
%          Path            : N x 2 [X Y] smoothed path, m (start and end
%                            kept where they were)
%          Station         : N x 1 distance along Path, m
%          Curvature       : N x 1 curvature, 1/m (positive turns left)
%          CorneringSpeed  : N x 1 cornering limit of step 2, m/s
%          Speed           : N x 1 planned speed, m/s
%          Time            : N x 1 planned time at each point, s
%          PlanTime        : the planned time to the end, s
%          AccelerationLimit : aGrip, m/s^2
%          MaxDrivePower   : W, from EnginePeakHorsepower
%          SmoothingShift  : the most the smoothed path moved from the
%                            reference path, m
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters (the mass)
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      theta = linspace(0, pi, 300)';
%      referencePath = [[(-100:1:-1)' zeros(100,1)]; 50*[sin(theta) 1-cos(theta)]];
%      speedPlan = fcn_VD_planSpeedFrictionLimited(referencePath, vehicleParameters, FigNum=1);
%
%     See the script: script_test_fcn_VD_planSpeedFrictionLimited
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_planSpeedFrictionLimited
%   % * First write (W096): from the prototype claudeRun_osm_drive (Sean,
%   %   2026-12-11 2:12 PM: "drive along this route using the 7DOF model
%   %   as fast as possible"); windows now in meters, not points; no
%   %   Statistics Toolbox needed; optional speed limits. The prototype's
%   %   smoothing pulled each end of the path in by 1.7 m (found by this
%   %   function's test script); the ends now stay where they are.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_planSpeedFrictionLimited
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Load transfer: the grip of each axle changes as the car brakes and
%   corners; this plan uses one friction circle for the whole car.

arguments
	referencePath
	vehicleParameters
	options.FrictionCoefficient = 0.75
	options.FrictionUse = 0.85
	options.StartSpeed = 2
	options.EndSpeed = 2
	options.MaxSpeed = 45
	options.SpeedLimits = []
	options.SmoothingLength = 25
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
	if ~isnumeric(referencePath) || size(referencePath,2) ~= 2 || size(referencePath,1) < 10 || any(~isfinite(referencePath),'all')
		error('fcn_VD_planSpeedFrictionLimited:path', 'referencePath must be N x 2 [X Y], finite, N >= 10.');
	end
	if ~isstruct(vehicleParameters) || ~isfield(vehicleParameters, 'EnginePeakHorsepower')
		error('fcn_VD_planSpeedFrictionLimited:vehicleParameters', 'vehicleParameters must be the standard structure (with EnginePeakHorsepower).');
	end
	if ~(options.FrictionCoefficient > 0) || ~(options.FrictionUse > 0 && options.FrictionUse <= 1)
		error('fcn_VD_planSpeedFrictionLimited:friction', 'FrictionCoefficient must be more than 0, and FrictionUse from 0 (not included) to 1.');
	end
	if ~(options.StartSpeed >= 0) || ~(options.EndSpeed >= 0) || ~(options.MaxSpeed > 0) || ~(options.SmoothingLength > 0)
		error('fcn_VD_planSpeedFrictionLimited:speeds', 'StartSpeed and EndSpeed must be 0 or more; MaxSpeed and SmoothingLength more than 0.');
	end
	if ~isempty(options.SpeedLimits) && numel(options.SpeedLimits) ~= size(referencePath,1)
		error('fcn_VD_planSpeedFrictionLimited:limits', 'SpeedLimits must have one value per path point (or be []).');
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
g = 9.81;
wattsPerHorsepower = 745.7;
vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);

% 1. Round the corners, then find the curvature. The window is in points:
% SmoothingLength over the mean spacing, made odd so it is centered. Near
% an end there are no points on one side, which would pull the end inward;
% so the path is first carried on past each end by its own mirror image
% through the end point (2*end - point). The averages there cancel, and
% the first and last points stay exactly where they were.
rawPath = referencePath;
meanSpacing = sum(hypot(diff(rawPath(:,1)), diff(rawPath(:,2))))/(size(rawPath,1)-1);
windowPoints = 2*floor(options.SmoothingLength/meanSpacing/2) + 1;
padPoints = min(windowPoints, size(rawPath,1)-1);
pathBefore = 2*rawPath(1,:) - rawPath(padPoints+1:-1:2,:);
pathAfter = 2*rawPath(end,:) - rawPath(end-1:-1:end-padPoints,:);
smoothPath = smoothdata([pathBefore; rawPath; pathAfter], 1, 'gaussian', windowPoints);
smoothPath = smoothPath(padPoints+1:end-padPoints,:);
smoothPath([1 end],:) = rawPath([1 end],:);   % already equal, but for rounding
segmentLength = hypot(diff(smoothPath(:,1)), diff(smoothPath(:,2)));
station = [0; cumsum(segmentLength)];
dX = gradient(smoothPath(:,1), station);
dY = gradient(smoothPath(:,2), station);
ddX = gradient(dX, station);
ddY = gradient(dY, station);
curvature = (dX.*ddY - dY.*ddX)./(dX.^2 + dY.^2).^1.5;
curvature = smoothdata(curvature, 'gaussian', max(round(0.36*windowPoints), 1));

% How far the smoothing moved the path: each smoothed point against the
% raw points near the same place along the path
searchHalf = 3*windowPoints;
smoothingShift = 0;
for ith_point = 1:size(smoothPath,1)
	nearRows = max(1, ith_point-searchHalf):min(size(rawPath,1), ith_point+searchHalf);
	smoothingShift = max(smoothingShift, min(hypot(rawPath(nearRows,1)-smoothPath(ith_point,1), rawPath(nearRows,2)-smoothPath(ith_point,2))));
end

% 2. The cornering limit, the cap, and the speed limits
aGrip = options.FrictionUse*options.FrictionCoefficient*g;
maxDrivePower = vehicleParameters.EnginePeakHorsepower*wattsPerHorsepower;
corneringSpeed = sqrt(aGrip./max(abs(curvature), 1E-5));
speed = min(corneringSpeed, options.MaxSpeed);
if ~isempty(options.SpeedLimits)
	limits = options.SpeedLimits(:);
	limits(isnan(limits)) = Inf;
	speed = min(speed, limits);
end

% 3. Forward: speed up with the grip left over (and the engine's power)
speed(1) = min(speed(1), options.StartSpeed);
for ith_point = 1:numel(station)-1
	aLateral = speed(ith_point)^2*abs(curvature(ith_point));
	aForward = min(sqrt(max(aGrip^2 - aLateral^2, 0)), maxDrivePower/(vehicle.m*max(speed(ith_point), 1)));
	speed(ith_point+1) = min(speed(ith_point+1), sqrt(speed(ith_point)^2 + 2*aForward*segmentLength(ith_point)));
end
% Backward: brake with the grip left over
speed(end) = min(speed(end), options.EndSpeed);
for ith_point = numel(station):-1:2
	aLateral = speed(ith_point)^2*abs(curvature(ith_point));
	aBrake = sqrt(max(aGrip^2 - aLateral^2, 0));
	speed(ith_point-1) = min(speed(ith_point-1), sqrt(speed(ith_point)^2 + 2*aBrake*segmentLength(ith_point-1)));
end
% Time at each point: each piece driven at its mean speed (a stop gives
% an infinite time, so a tiny speed floor keeps it finite)
pieceSpeed = max(0.5*(speed(1:end-1) + speed(2:end)), 1E-3);
timeAlong = [0; cumsum(segmentLength./pieceSpeed)];

speedPlan = struct('Path', smoothPath, 'Station', station, 'Curvature', curvature, ...
	'CorneringSpeed', corneringSpeed, 'Speed', speed, 'Time', timeAlong, 'PlanTime', timeAlong(end), ...
	'AccelerationLimit', aGrip, 'MaxDrivePower', maxDrivePower, 'SmoothingShift', smoothingShift);

%% Plot the results (for debugging)?
if flag_do_plots
	metersPerSecondPerMph = 0.44704;
	figHandle = figure(options.FigNum);
	clf(figHandle);
	tiles = tiledlayout(figHandle, 2, 1);
	pathAxes = nexttile(tiles);
	hold(pathAxes, 'on'); grid(pathAxes, 'on');
	plot(pathAxes, rawPath(:,1), rawPath(:,2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
	scatter(pathAxes, smoothPath(:,1), smoothPath(:,2), 10, speed/metersPerSecondPerMph, 'filled');
	colorBar = colorbar(pathAxes);
	colorBar.Label.String = 'Planned speed (mph)';
	axis(pathAxes, 'equal');
	xlabel(pathAxes, 'X (m)'); ylabel(pathAxes, 'Y (m)');
	title(pathAxes, sprintf('fcn\\_VD\\_planSpeedFrictionLimited: %.1f s, top %.0f mph (grey: path given)', ...
		timeAlong(end), max(speed)/metersPerSecondPerMph));
	speedAxes = nexttile(tiles);
	hold(speedAxes, 'on'); grid(speedAxes, 'on');
	plot(speedAxes, station, min(corneringSpeed, options.MaxSpeed*1.2)/metersPerSecondPerMph, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
	legendNames = {'cornering limit alone'};
	if ~isempty(options.SpeedLimits)
		plot(speedAxes, station, options.SpeedLimits(:)/metersPerSecondPerMph, 'k--', 'LineWidth', 1);
		legendNames{end+1} = 'speed limit';
	end
	plot(speedAxes, station, speed/metersPerSecondPerMph, 'b-', 'LineWidth', 2);
	legendNames{end+1} = 'speed plan (friction circle)';
	xlabel(speedAxes, 'Distance along the path (m)');
	ylabel(speedAxes, 'Speed (mph)');
	ylim(speedAxes, [0 1.15*max(speed)/metersPerSecondPerMph]);
	legend(speedAxes, legendNames, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
