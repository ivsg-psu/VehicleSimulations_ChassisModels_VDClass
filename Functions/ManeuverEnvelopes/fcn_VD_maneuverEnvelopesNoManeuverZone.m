function zone = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, obstacleCorners, startX, startY, options)
%% fcn_VD_maneuverEnvelopesNoManeuverZone
% The obstacle's NO-MANEUVER ZONE: the start positions from which nothing
% the vehicle can do misses the obstacle (W049; Sean 2026-12-05 11:48).
% The vehicle starts in the nominal state of the envelope: driving
% straight along +X (heading 0) at the envelope's speed, with no lateral
% velocity and no yaw rate. A start position is in the zone when every
% maneuver of the envelope hits the grown obstacle AND braking straight
% ahead at the friction limit cannot stop short of it (the same rule as
% the "either" point of no return, fcn_VD_maneuverEnvelopesPointOfNoReturn).
%
% How (the idea from W049: simulate one envelope, place it at a grid of
% start positions): the envelope is simulated once, in the vehicle frame.
% Every start has the same heading, so moving the vehicle by (x0, y0) is
% the same as moving the grown obstacle by (-x0, -y0): the obstacle is
% grown once, then shifted for each start. No rotation, no new simulation.
%
% FORMAT:
%
%      zone = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, obstacleCorners, ...
%          startX, startY, (FrictionCoefficient=...), ...
%          (VehicleParameters=...), (Width=...), (CGToFrontBumper=...), ...
%          (CGToRearBumper=...), (FigNum=...))
%
% INPUTS:
%
%      envelope: from fcn_VD_maneuverEnvelopesSimulate, in the vehicle frame
%      (its Speed field is also the speed used for braking).
%
%      obstacleCorners: M x 2 [X Y], the obstacle's outline in the world
%      (m). The vehicle drives along +X, so the world and the start's
%      vehicle frame differ only by the start position.
%
%      startX: a list of start X positions (m), increasing.
%
%      startY: a list of start Y positions (m), increasing.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: for braking. Default 0.75 (dry).
%
%      VehicleParameters, Width, CGToFrontBumper, CGToRearBumper: the
%      vehicle's size, passed to fcn_VD_maneuverEnvelopesGrowObstacle
%      (defaults: the 2013 Prius).
%
%      FigNum: a figure number to plot the zone, the obstacle and the
%      grid. If -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      zone: a structure; grids are numel(startY) x numel(startX), one row
%      per start Y and one column per start X (as meshgrid makes them):
%          StartX, StartY          the inputs, as rows
%          FlagSteeringBlocked     every maneuver hits the obstacle
%          FlagBrakingBlocked      braking straight ahead cannot stop in
%                                  time (false when straight ahead misses)
%          FlagNoManeuver          both: the no-maneuver zone
%          NumberClear             how many maneuvers miss the obstacle
%          StoppingDistance        U^2 / (2 mu g), m
%          GrownBox                [xMin xMax yMin yMax], the grown
%                                  obstacle for a start at (0, 0)
%          ZoneStartX, ZoneEndX    numel(startY) x 1: for each start Y,
%                                  the first and last start X in the zone
%                                  (NaN if that row has none)
%          BoundaryPath            closed [X Y] outline of the zone, from
%                                  the zone's rows: front edge forward,
%                                  back edge returning (empty if no zone)
%
% DEPENDENCIES:
%
%      fcn_VD_maneuverEnvelopesGrowObstacle
%
% EXAMPLES:
%
%      zone = fcn_VD_maneuverEnvelopesNoManeuverZone(envelope, cubeCorners, ...
%          0:0.5:80, -6:0.25:6, FigNum=1);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesNoManeuverZone
%     for a full test suite.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesNoManeuverZone
%   % * First write (W049): grid of start positions, one envelope, the
%   %   grown obstacle shifted per start; checked against
%   %   fcn_VD_maneuverEnvelopesPointOfNoReturn row by row
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesNoManeuverZone
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - Starts that are already turning (nonzero heading, lateral velocity or
%   yaw rate) need an envelope per start state.
% - Braking and steering together (st5dof envelopes), as in the point of
%   no return.

arguments
	envelope
	obstacleCorners
	startX
	startY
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
		error('fcn_VD_maneuverEnvelopesNoManeuverZone:badEnvelope', 'envelope must come from fcn_VD_maneuverEnvelopesSimulate, in the vehicle frame.');
	end
	if ~isnumeric(obstacleCorners) || size(obstacleCorners,2)~=2 || size(obstacleCorners,1) < 1
		error('fcn_VD_maneuverEnvelopesNoManeuverZone:badObstacle', 'obstacleCorners must be M x 2 [X Y].');
	end
	if ~isnumeric(startX) || ~isvector(startX) || any(~isfinite(startX)) || any(diff(startX(:)) <= 0)
		error('fcn_VD_maneuverEnvelopesNoManeuverZone:badStart', 'startX must be a list of finite, increasing numbers (m).');
	end
	if ~isnumeric(startY) || ~isvector(startY) || any(~isfinite(startY)) || any(diff(startY(:)) <= 0)
		error('fcn_VD_maneuverEnvelopesNoManeuverZone:badStart', 'startY must be a list of finite, increasing numbers (m).');
	end
	if ~isscalar(options.FrictionCoefficient) || options.FrictionCoefficient <= 0
		error('fcn_VD_maneuverEnvelopesNoManeuverZone:badFriction', 'FrictionCoefficient must be one positive number.');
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
startX = startX(:)';
startY = startY(:)';
Nx = numel(startX);
Ny = numel(startY);
stoppingDistance = envelope.Speed^2/(2*options.FrictionCoefficient*g);

% Grow once, for a start at (0, 0); a start at (x0, y0) sees the box moved by (-x0, -y0)
grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(obstacleCorners, VehicleParameters=options.VehicleParameters, ...
	Width=options.Width, CGToFrontBumper=options.CGToFrontBumper, CGToRearBumper=options.CGToRearBumper, FigNum=-1);

[Ntimes, ~, Nmaneuvers] = size(envelope.Poses);
pathX = reshape(envelope.Poses(:,1,:), Ntimes, Nmaneuvers);          % N x K, vehicle frame
pathY = reshape(envelope.Poses(:,2,:), Ntimes, Nmaneuvers);          % N x K

numberClear = zeros(Ny, Nx);
for ith_y = 1:Ny   % rows; the sideways test is shared by every start in the row
	flagInsideY = pathY >= grownBox(3) - startY(ith_y) & pathY <= grownBox(4) - startY(ith_y);   % N x K
	for ith_x = 1:Nx
		flagInside = flagInsideY & pathX >= grownBox(1) - startX(ith_x) & pathX <= grownBox(2) - startX(ith_x);
		numberClear(ith_y, ith_x) = Nmaneuvers - sum(any(flagInside, 1));
	end
end
flagSteeringBlocked = numberClear==0;

% Braking straight ahead (y stays at the start's y): the line meets the
% shifted box when yMin <= 0 <= yMax and the box is not yet behind the CG
[gridX, gridY] = meshgrid(startX, startY);
flagStraightAheadHits = (grownBox(3) - gridY <= 0) & (grownBox(4) - gridY >= 0) & (grownBox(2) - gridX >= 0);
distanceAhead = inf(Ny, Nx);
distanceAhead(flagStraightAheadHits) = grownBox(1) - gridX(flagStraightAheadHits);   % negative: already touching
flagBrakingBlocked = distanceAhead < stoppingDistance;

flagNoManeuver = flagSteeringBlocked & flagBrakingBlocked;

% The zone's front and back edge in each row, and its outline
zoneStartX = nan(Ny,1);
zoneEndX = nan(Ny,1);
for ith_y = 1:Ny
	zoneColumns = find(flagNoManeuver(ith_y,:));
	if ~isempty(zoneColumns)
		zoneStartX(ith_y) = startX(zoneColumns(1));
		zoneEndX(ith_y) = startX(zoneColumns(end));
	end
end
zoneRows = find(~isnan(zoneStartX));
if isempty(zoneRows)
	boundaryPath = zeros(0,2);
else
	boundaryPath = [zoneStartX(zoneRows) startY(zoneRows)'; flipud([zoneEndX(zoneRows) startY(zoneRows)'])];
	boundaryPath(end+1,:) = boundaryPath(1,:);
end

zone = struct( ...
	'StartX', startX, ...
	'StartY', startY, ...
	'FlagSteeringBlocked', flagSteeringBlocked, ...
	'FlagBrakingBlocked', flagBrakingBlocked, ...
	'FlagNoManeuver', flagNoManeuver, ...
	'NumberClear', numberClear, ...
	'StoppingDistance', stoppingDistance, ...
	'GrownBox', grownBox, ...
	'ZoneStartX', zoneStartX, ...
	'ZoneEndX', zoneEndX, ...
	'BoundaryPath', boundaryPath);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	plot(axesHandle, gridX(flagSteeringBlocked & ~flagBrakingBlocked), gridY(flagSteeringBlocked & ~flagBrakingBlocked), '.', ...
		'Color', [0.2 0.4 1], 'DisplayName', 'steering fails, braking stops in time');
	plot(axesHandle, gridX(~flagSteeringBlocked & flagBrakingBlocked), gridY(~flagSteeringBlocked & flagBrakingBlocked), '.', ...
		'Color', [0.2 0.7 0.2], 'DisplayName', 'braking fails, steering misses');
	plot(axesHandle, gridX(flagNoManeuver), gridY(flagNoManeuver), '.', 'Color', [0.85 0 0], 'DisplayName', 'no maneuver works');
	if ~isempty(boundaryPath)
		plot(axesHandle, boundaryPath(:,1), boundaryPath(:,2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'zone outline');
	end
	fill(axesHandle, obstacleCorners(:,1), obstacleCorners(:,2), 'k', 'DisplayName', 'obstacle');
	xlabel(axesHandle, 'Start X (m), driving toward +X');
	ylabel(axesHandle, 'Start Y (m)');
	title(axesHandle, sprintf('No-maneuver zone at %.1f m/s, \\mu = %.2f, %d maneuvers', ...
		envelope.Speed, options.FrictionCoefficient, Nmaneuvers));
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
