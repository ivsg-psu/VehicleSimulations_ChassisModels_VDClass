function zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, transversePositions, options)
%% fcn_VD_maneuverEnvelopesKeepOutZone
% The LAST-MOMENT OUTLINE in front of an object on the right side of the
% road, and the keep-out zone behind it: once the car's CG is in the zone,
% no swerve to the left within the limits gets the car past the object
% (Sean, D299; design note Documentation_VDClass_ManeuverTrees.md, part 3).
%
% The car follows the road at a constant transverse position, on a
% straight road or on a curve. For each position:
%   1. The object is grown by the car's size, so the car becomes a point:
%      its CG (fcn_VD_maneuverEnvelopesGrowObstacle does the same).
%   2. For each period, the swerve is as hard as allowed, but goes no
%      further left than FarthestLeft (the center of the pavement, D300).
%   3. The best swerve reaches the object's left side, at its near corner,
%      in the shortest distance, and stays clear until the car has passed.
%   4. That swerve is slid up to the corner. Where it starts is the last
%      moment. There is no search over starting places, and no simulation.
%
% Compare fcn_VD_maneuverEnvelopesNoManeuverZone: hard steering that is
% never undone, or braking, on a straight road, tested on a grid.
%
% FORMAT:
%
%      zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, ...
%          transversePositions, (RoadCurvature=...), (FarthestLeft=...), ...
%          (SideSpace=...), (FigNum=...))
%
% INPUTS:
%
%      swerveTable: from fcn_VD_maneuverEnvelopesSwerveTable. It sets the
%      vehicle, the speed, the friction and the acceleration limit.
%
%      objectBox: [nearStation farStation rightT leftT], m. Stations are
%      along the center of the pavement; T is measured from that center,
%      positive to the left.
%
%      transversePositions: M x 1, rising, where the car's CG may be, m.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      RoadCurvature: of the center of the pavement, 1/m, positive for a
%      curve to the left. Default 0.
%
%      FarthestLeft: the furthest left the CG may go, T in m. Default 0,
%      the center of the pavement. Inf for no limit.
%
%      SideSpace: room to leave between car and object, m. Default 0.1.
%
%      FigNum: a figure number to plot the zone. If -1, skips input checks
%      and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      zone: a structure with
%          Transverse        M x 1, the positions given
%          LastStations      M x 1, where the CG is at the last moment, m;
%                            NaN where no swerve is needed or none is
%                            possible
%          BumperDistances   M x 1, front bumper to object there, m
%          FlagNeedsSwerve   M x 1, true where the car would touch the
%                            grown object
%          FlagImpossible    M x 1, true where it needs a swerve and no
%                            stored swerve does it: the car must brake
%          Periods, AmplitudeShares, Amplitudes   M x 1: the swerve used
%                            (s, share of the full amplitude, rad)
%          SwerveStations, SwerveTransverse       N x M: its path
%          GrownBox          [nearStation farStation rightT leftT] of the
%                            grown object, m
%          ZonePath          closed [station T] outline of the zone, from
%                            the outline to the far end of the grown
%                            object ([] when no position has a last moment)
%
% DEPENDENCIES:
%
%      fcn_VD_maneuverEnvelopesSwervePaths
%
% EXAMPLES:
%
%      parkedCar = [0 4.5 -4.15 -2.4];
%      zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, parkedCar, linspace(-2.7,-1.4,40)', RoadCurvature=1/250);
%      plot(zone.LastStations, zone.Transverse);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesKeepOutZone
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesKeepOutZone
%   % * First write (W159, D299, D300)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - Objects on the left (now: mirror the road and the object); several objects.

arguments
	swerveTable
	objectBox
	transversePositions
	options.RoadCurvature = 0
	options.FarthestLeft = 0
	options.SideSpace = 0.1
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
	neededFields = {'Paths','Periods','HalfWidth','CGToFrontBumper','CGToRearBumper'};
	if ~isstruct(swerveTable) || ~all(isfield(swerveTable, neededFields))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badTable', 'swerveTable must come from fcn_VD_maneuverEnvelopesSwerveTable.');
	end
	if ~isnumeric(objectBox) || ~isequal(size(objectBox), [1 4]) || ~(objectBox(2) > objectBox(1)) || ~(objectBox(4) > objectBox(3))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badObject', 'objectBox must be [nearStation farStation rightT leftT], each pair rising.');
	end
	if ~isnumeric(transversePositions) || ~iscolumn(transversePositions) || any(diff(transversePositions) <= 0)
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badPositions', 'transversePositions must be an M x 1 column, rising.');
	end
	if ~isscalar(options.RoadCurvature) || ~isfinite(options.RoadCurvature)
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badCurvature', 'RoadCurvature must be one finite number (1/m).');
	end
	if ~isscalar(options.FarthestLeft) || isnan(options.FarthestLeft) || ~isscalar(options.SideSpace) || ~(options.SideSpace >= 0)
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badLimits', 'FarthestLeft must be one number, and SideSpace one number, 0 or more.');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
roadCurvature = options.RoadCurvature;
Npositions = numel(transversePositions);

% The swerves on this curve. A car right of the center of a left curve
% drives a slightly wider circle; the middle position stands for all
% (across a 3.6 m lane on a 150 m curve their curvatures differ by 1 %)
middleT = mean(transversePositions([1 end]));
swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, roadCurvature/(1 - roadCurvature*middleT), FigNum=-1);

% The object, grown by the car's size. On a left curve the car's nose
% points into the curve and its tail hangs out to the right: allow for it
tailAllowance = swerveTable.CGToRearBumper*max(0, sin(swerves.Headings(1,1,1)));
sideGrowth = swerveTable.HalfWidth + options.SideSpace;
grownBox = objectBox + [-swerveTable.CGToFrontBumper, swerveTable.CGToRearBumper, -sideGrowth, sideGrowth + tailAllowance];

% Finer periods, from the stored ones
finePeriods = linspace(swerves.Periods(1), swerves.Periods(end), 121);
Nfine = numel(finePeriods);
[Ninstants, ~, Nshares] = size(swerves.Offsets);
toFinePeriods = @(values) permute(interp1(swerves.Periods, permute(values, [2 1 3]), finePeriods, 'makima'), [2 1 3]);
fineDistances = toFinePeriods(swerves.Distances);
fineOffsets = toFinePeriods(swerves.Offsets);
fineAmplitudes = interp1(swerves.Periods, swerves.FullAmplitudes, finePeriods, 'makima');
furthest = reshape(max(fineOffsets, [], 1), Nfine, Nshares);   % how far left each swerve goes

lastStations = nan(Npositions, 1);
periods = nan(Npositions, 1);
shares = nan(Npositions, 1);
amplitudes = nan(Npositions, 1);
swerveStations = nan(Ninstants, Npositions);
swerveTransverse = nan(Ninstants, Npositions);
flagNeedsSwerve = transversePositions > grownBox(3) & transversePositions < grownBox(4);
for ith_position = find(flagNeedsSwerve)'
	startT = transversePositions(ith_position);
	needed = grownBox(4) - startT;                % how far left it must move
	allowed = options.FarthestLeft - startT;      % how far left it may move
	stationPerMeter = 1/(1 - roadCurvature*startT);   % stations are along the center, not along the car's own line

	% For each period: the hardest swerve that goes no further than allowed
	share = fcn_INTERNAL_largestShare(furthest, swerves.AmplitudeShares, allowed);
	[distances, offsets] = fcn_INTERNAL_pathsAtShares(fineDistances, fineOffsets, swerves.AmplitudeShares, share);

	% How far down the road it reaches the object's left side
	flagReached = offsets >= needed;
	[flagEver, firstRow] = max(flagReached, [], 1);
	usable = find(flagEver & firstRow > 1);
	distanceToCorner = nan(1, Nfine);
	upper = sub2ind([Ninstants Nfine], firstRow(usable), usable);
	fraction = (needed - offsets(upper-1))./(offsets(upper) - offsets(upper-1));
	distanceToCorner(usable) = distances(upper-1) + fraction.*(distances(upper) - distances(upper-1));

	% It must stay clear until the car has passed the object. (A second
	% after the swerve the path ends: the car is taken to keep its place.)
	passedAt = distanceToCorner + (grownBox(2) - grownBox(1))/stationPerMeter;
	flagBeside = distances > distanceToCorner & distances < passedAt;
	flagTouches = any(flagBeside & offsets < needed - 0.001, 1);
	distanceToCorner(flagTouches) = NaN;

	[shortest, best] = min(distanceToCorner);
	if ~isnan(shortest)
		lastStations(ith_position) = grownBox(1) - shortest*stationPerMeter;
		periods(ith_position) = finePeriods(best);
		shares(ith_position) = share(best);
		amplitudes(ith_position) = share(best)*fineAmplitudes(best);
		swerveStations(:,ith_position) = lastStations(ith_position) + distances(:,best)*stationPerMeter;
		swerveTransverse(:,ith_position) = startT + offsets(:,best);
	end
end

% The zone's outline: along the last moments, along the grown object's
% left side to its far end, and back along the rightmost position
flagHasLast = ~isnan(lastStations);
if any(flagHasLast)
	outline = [lastStations(flagHasLast) transversePositions(flagHasLast)];
	zonePath = [outline; grownBox(1) grownBox(4); grownBox(2) grownBox(4); grownBox(2) outline(1,2); outline(1,:)];
else
	zonePath = [];
end

zone = struct( ...
	'Transverse', transversePositions, ...
	'LastStations', lastStations, ...
	'BumperDistances', grownBox(1) - lastStations, ...
	'FlagNeedsSwerve', flagNeedsSwerve, ...
	'FlagImpossible', flagNeedsSwerve & ~flagHasLast, ...
	'Periods', periods, ...
	'AmplitudeShares', shares, ...
	'Amplitudes', amplitudes, ...
	'SwerveStations', swerveStations, ...
	'SwerveTransverse', swerveTransverse, ...
	'GrownBox', grownBox, ...
	'ZonePath', zonePath);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	if ~isempty(zonePath)
		fill(axesHandle, zonePath(:,1), zonePath(:,2), [1 0.85 0.8], 'EdgeColor', 'none', 'DisplayName', 'keep-out zone (for the CG)');
	end
	plot(axesHandle, lastStations, transversePositions, 'r-', 'LineWidth', 2.5, 'DisplayName', 'last moment');
	plot(axesHandle, grownBox([1 2 2 1 1]), grownBox([3 3 4 4 3]), '-', 'Color', [0.95 0.5 0.3], 'LineWidth', 1, 'DisplayName', 'object, grown');
	fill(axesHandle, objectBox([1 2 2 1]), objectBox([3 3 4 4]), [0.3 0.3 0.3], 'DisplayName', 'object');
	xlabel(axesHandle, 'Station along the road (m)');
	ylabel(axesHandle, 'Transverse T (m, left is positive)');
	title(axesHandle, sprintf('Keep-out zone, road curvature %.4f 1/m', roadCurvature));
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

%% fcn_INTERNAL_largestShare
function share = fcn_INTERNAL_largestShare(furthest, amplitudeShares, allowed)
% For each period (row), the largest share of the full amplitude whose
% swerve goes no further left than allowed. furthest rises with the share.
Nperiods = size(furthest, 1);
share = ones(1, Nperiods);
for ith_period = find(furthest(:,end) > allowed)'
	above = find(furthest(ith_period,:) > allowed, 1);
	if above==1
		share(ith_period) = 0;
	else
		below = above - 1;
		fraction = (allowed - furthest(ith_period,below))/(furthest(ith_period,above) - furthest(ith_period,below));
		share(ith_period) = amplitudeShares(below) + fraction*(amplitudeShares(above) - amplitudeShares(below));
	end
end
end % Ends fcn_INTERNAL_largestShare

%% fcn_INTERNAL_pathsAtShares
function [distances, offsets] = fcn_INTERNAL_pathsAtShares(fineDistances, fineOffsets, amplitudeShares, share)
% The path of each period at its own share: a blend of the two nearest
[Ninstants, Nperiods, Nshares] = size(fineOffsets);
lower = min(sum(amplitudeShares' <= share, 1), Nshares - 1);
fraction = (share - amplitudeShares(lower))./(amplitudeShares(lower+1) - amplitudeShares(lower));
firstElements = (0:Nperiods-1)*Ninstants + (lower-1)*Ninstants*Nperiods;
rows = (1:Ninstants)' + firstElements;
nextRows = rows + Ninstants*Nperiods;
distances = (1 - fraction).*fineDistances(rows) + fraction.*fineDistances(nextRows);
offsets = (1 - fraction).*fineOffsets(rows) + fraction.*fineOffsets(nextRows);
end % Ends fcn_INTERNAL_pathsAtShares
