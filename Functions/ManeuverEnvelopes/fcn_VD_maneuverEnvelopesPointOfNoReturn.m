function noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, obstacleCorners, options)
%% fcn_VD_maneuverEnvelopesPointOfNoReturn
% Along a path toward an obstacle, the first pose from which the vehicle
% can no longer avoid it: the POINT OF NO RETURN (design note
% Documentation_VDClass_ManeuverEnvelopes.md, section 7.4; D041 to D043).
% Found three ways:
%   * steering only: at each pose the obstacle is moved into the vehicle
%     frame (the inverse map), grown by the vehicle's size, and checked
%     against every maneuver of the envelope (computed once, at the
%     path's speed); the pose is safe if at least one maneuver misses.
%   * braking only: braking straight ahead at the friction limit from the
%     pose, the vehicle stops in U^2 / (2 mu g); the pose is safe if that
%     is shorter than the distance to the grown obstacle (or if straight
%     ahead misses it).
%   * either: safe if steering OR braking alone is safe. (Braking and
%     steering together can do a little better; not modeled here.)
%
% FORMAT:
%
%      noReturn = fcn_VD_maneuverEnvelopesPointOfNoReturn(envelope, pathPoses, ...
%          obstacleCorners, (FrictionCoefficient=...), ...
%          (VehicleParameters=...), (Width=...), (CGToFrontBumper=...), ...
%          (CGToRearBumper=...), (FigNum=...))
%
% INPUTS:
%
%      envelope: from fcn_VD_maneuverEnvelopesSimulate, in the vehicle frame, at
%      the speed the vehicle drives along the path (its Speed field is
%      also the speed used for braking).
%
%      pathPoses: P x 3 [X Y phi], poses along the path in the world, in
%      the order they are driven (m, m, rad).
%
%      obstacleCorners: M x 2 [X Y], the obstacle's outline in the world.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: for braking. Default 0.75 (dry).
%
%      VehicleParameters, Width, CGToFrontBumper, CGToRearBumper: the
%      vehicle's size, passed to fcn_VD_maneuverEnvelopesGrowObstacle (defaults:
%      the 2013 Prius).
%
%      FigNum: a figure number to plot the path, the obstacle and the three
%      points of no return. If -1, skips input checks and plotting (fast
%      mode). Default [].
%
% OUTPUTS:
%
%      noReturn: a structure with
%          Station             P x 1, distance along the path (m)
%          FlagSteeringSafe    P x 1 logical
%          FlagBrakingSafe     P x 1 logical
%          FlagEitherSafe      P x 1 logical
%          NumberClear         P x 1, how many maneuvers miss the obstacle
%          DistanceAhead       P x 1, from the CG to the near face of the
%                              grown obstacle, straight ahead (m; Inf when
%                              straight ahead misses it)
%          StoppingDistance    U^2 / (2 mu g), m
%          IndexSteering, IndexBraking, IndexEither: the first pose that is
%                              not safe (NaN if every pose is safe)
%          StationSteering, StationBraking, StationEither: their stations
%
% DEPENDENCIES:
%
%      fcn_VD_maneuverEnvelopesTransform
%      fcn_VD_maneuverEnvelopesGrowObstacle
%      fcn_VD_maneuverEnvelopesBlocked
%
% EXAMPLES:
%
%      See script_demo_VD_maneuverEnvelopes.m, step 7.
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesPointOfNoReturn
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverPointOfNoReturn
%   % * First write (W040 step 7; design note section 7.4)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPointOfNoReturn
%   % * Renamed from fcn_VD_maneuverPointOfNoReturn so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPointOfNoReturn
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Braking along a curved path (fcn_VD_computePredictiveSafetySpeedProfile
%   does this for one path; the test compares it on a straight one).
% - Braking and steering together (st5dof envelopes).

arguments
	envelope
	pathPoses
	obstacleCorners
	options.FrictionCoefficient = 0.75
	options.VehicleParameters = []
	options.Width = 1.745
	options.CGToFrontBumper = 1.994
	options.CGToRearBumper = 2.486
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
	if ~isstruct(envelope) || ~all(isfield(envelope, {'Poses','Speed'})) || isfield(envelope,'PlacedAt')
		error('fcn_VD_maneuverEnvelopesPointOfNoReturn:badEnvelope', 'envelope must come from fcn_VD_maneuverEnvelopesSimulate, in the vehicle frame.');
	end
	if ~isnumeric(pathPoses) || size(pathPoses,2)~=3 || size(pathPoses,1) < 1 || any(isnan(pathPoses(:)))
		error('fcn_VD_maneuverEnvelopesPointOfNoReturn:badPath', 'pathPoses must be P x 3 [X Y phi], no NaN.');
	end
	if ~isnumeric(obstacleCorners) || size(obstacleCorners,2)~=2
		error('fcn_VD_maneuverEnvelopesPointOfNoReturn:badObstacle', 'obstacleCorners must be M x 2 [X Y].');
	end
	if ~isscalar(options.FrictionCoefficient) || options.FrictionCoefficient <= 0
		error('fcn_VD_maneuverEnvelopesPointOfNoReturn:badFriction', 'FrictionCoefficient must be one positive number.');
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
Nposes = size(pathPoses,1);
stoppingDistance = envelope.Speed^2/(2*options.FrictionCoefficient*g);
station = [0; cumsum(sqrt(sum(diff(pathPoses(:,1:2)).^2, 2)))];

flagSteeringSafe = false(Nposes,1);
flagBrakingSafe = false(Nposes,1);
numberClear = zeros(Nposes,1);
distanceAhead = inf(Nposes,1);
for ith_pose = 1:Nposes   % P poses; each pose checks all K maneuvers at once
	% The inverse map: the obstacle, seen from this pose
	obstacleInVehicleFrame = fcn_VD_maneuverEnvelopesTransform(obstacleCorners, pathPoses(ith_pose,:), ...
		Direction="worldToVehicle", FigNum=-1);
	grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(obstacleInVehicleFrame, VehicleParameters=options.VehicleParameters, ...
		Width=options.Width, CGToFrontBumper=options.CGToFrontBumper, CGToRearBumper=options.CGToRearBumper, FigNum=-1);

	% Steering: does at least one maneuver miss?
	flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=-1);
	numberClear(ith_pose) = sum(~flagBlocked);
	flagSteeringSafe(ith_pose) = numberClear(ith_pose) > 0;

	% Braking straight ahead (along x, y = 0): does the line meet the box?
	flagStraightAheadHits = grownBox(3) <= 0 && grownBox(4) >= 0 && grownBox(2) >= 0;
	if flagStraightAheadHits
		distanceAhead(ith_pose) = grownBox(1);    % negative: already touching
	end
	flagBrakingSafe(ith_pose) = distanceAhead(ith_pose) >= stoppingDistance;
end
flagEitherSafe = flagSteeringSafe | flagBrakingSafe;

indexSteering = fcn_INTERNAL_firstFalse(flagSteeringSafe);
indexBraking = fcn_INTERNAL_firstFalse(flagBrakingSafe);
indexEither = fcn_INTERNAL_firstFalse(flagEitherSafe);

noReturn = struct( ...
	'Station', station, ...
	'FlagSteeringSafe', flagSteeringSafe, ...
	'FlagBrakingSafe', flagBrakingSafe, ...
	'FlagEitherSafe', flagEitherSafe, ...
	'NumberClear', numberClear, ...
	'DistanceAhead', distanceAhead, ...
	'StoppingDistance', stoppingDistance, ...
	'IndexSteering', indexSteering, ...
	'IndexBraking', indexBraking, ...
	'IndexEither', indexEither, ...
	'StationSteering', fcn_INTERNAL_stationAt(station, indexSteering), ...
	'StationBraking', fcn_INTERNAL_stationAt(station, indexBraking), ...
	'StationEither', fcn_INTERNAL_stationAt(station, indexEither));

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	plot(axesHandle, pathPoses(:,1), pathPoses(:,2), 'k-', 'DisplayName', 'path');
	fill(axesHandle, obstacleCorners(:,1), obstacleCorners(:,2), 'k', 'DisplayName', 'obstacle');
	markerList = {indexBraking, 'bs', 'braking only'; indexSteering, 'g^', 'steering only'; indexEither, 'ro', 'either (the point of no return)'};
	for ith_marker = 1:size(markerList,1)
		thisIndex = markerList{ith_marker,1};
		if ~isnan(thisIndex)
			plot(axesHandle, pathPoses(thisIndex,1), pathPoses(thisIndex,2), markerList{ith_marker,2}, ...
				'MarkerSize', 10, 'LineWidth', 2, 'DisplayName', sprintf('%s: %.1f m', markerList{ith_marker,3}, station(thisIndex)));
		end
	end
	xlabel(axesHandle, 'X (m)');
	ylabel(axesHandle, 'Y (m)');
	title(axesHandle, sprintf('Points of no return at %.1f m/s, \\mu = %.2f', envelope.Speed, options.FrictionCoefficient));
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

%% fcn_INTERNAL_firstFalse
function firstIndex = fcn_INTERNAL_firstFalse(flagSafe)
% The first pose that is not safe, or NaN if all are safe
firstIndex = find(~flagSafe, 1, 'first');
if isempty(firstIndex)
	firstIndex = NaN;
end
end % Ends fcn_INTERNAL_firstFalse

%% fcn_INTERNAL_stationAt
function stationValue = fcn_INTERNAL_stationAt(station, index)
% The station at an index, or NaN
if isnan(index)
	stationValue = NaN;
else
	stationValue = station(index);
end
end % Ends fcn_INTERNAL_stationAt
