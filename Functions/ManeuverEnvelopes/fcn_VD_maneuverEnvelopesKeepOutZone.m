function zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, transversePositions, options)
%% fcn_VD_maneuverEnvelopesKeepOutZone
% The LAST-MOMENT OUTLINE in front of one or more objects on the road, and
% the keep-out zone behind it: once the car's CG is in the zone, no swerve
% to the left within the limits gets the car past them
% (Sean, D299; design note Documentation_VDClass_ManeuverTrees.md, parts 3
% and 4).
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
% Several objects: a swerve that clears the nearest one may run into
% another. It is then slid further back until it clears that one too, and
% so on (Sean's shift rule, D284). Smaller swerves are tried as well, which
% may fit between two objects. Laying the zones of single objects over each
% other is NOT enough: it can give a last moment that is too late.
%
% Compare fcn_VD_maneuverEnvelopesNoManeuverZone: hard steering that is
% never undone, or braking, on a straight road, tested on a grid.
%
% FORMAT:
%
%      zone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, ...
%          transversePositions, (RoadCurvature=...), (FarthestLeft=...), ...
%          (SideSpace=...), (LookAhead=...), (FigNum=...))
%
% INPUTS:
%
%      swerveTable: from fcn_VD_maneuverEnvelopesSwerveTable. It sets the
%      vehicle, the speed, the friction and the acceleration limit.
%
%      objectBox: [nearStation farStation rightT leftT], m, one row per
%      object. They may be anywhere on the road, also left of the car, and
%      may overlap (several boxes for one odd shape). Stations are
%      along the center of the pavement; T is measured from that center,
%      positive to the left.
%
%      transversePositions: M x 1, rising, where the car's CG may be, m.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      RoadCurvature: of the center of the pavement, 1/m, positive for a
%      curve to the left. One number for a straight road (0, the default) or
%      a curve of one radius; or, for a road whose radius changes, rows of
%      [station curvature], stations rising (straight lines between them,
%      the end values beyond them). Then each swerve is looked up at the
%      mean curvature over its length (D308).
%
%      FarthestLeft: the furthest left the CG may go, T in m. Default 0,
%      the center of the pavement. Inf for no limit.
%
%      SideSpace: room to leave between car and object, m. Default 0.1, or
%      0.3 on a road whose radius changes.
%
%      LookAhead: how far beyond the end of the swerve the car's new place
%      on the road must be free, m. Default: the distance to stop within the
%      table's acceleration limit. Objects further on are not looked at: a
%      car that has finished its swerve can still stop for them.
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
%          BumperDistances   M x 1, front bumper to object there, m (with
%                            several: the nearest one in the car's way)
%          FlagNeedsSwerve   M x 1, true where the car would touch the
%                            grown object
%          FlagImpossible    M x 1, true where it needs a swerve and no
%                            stored swerve does it: the car must brake.
%                            (With several: for at least one of them)
%          Periods, AmplitudeShares, Amplitudes   M x 1: the swerve used
%                            (s, share of the full amplitude, rad)
%          SwerveStations, SwerveTransverse       N x M: its path
%          GrownBox          [nearStation farStation rightT leftT] of the
%                            grown objects, m, one row each
%          ZonePath          closed [station T] outline of the zone, from
%                            the outline to the far end of the grown
%                            object ([] when no position has a last moment,
%                            and for several objects: use Spans)
%          FirstObject       M x 1, the row of the nearest object in the
%                            car's way (NaN: none)
%          Spans             the zone place by place, for any number of
%                            objects: rows of [T startStation endStation], m.
%                            A place has several rows when the car can be
%                            safe between two objects. (On a road whose
%                            radius changes: only the first row)
%          UsedCurvatures    M x 1, the curvature each swerve was looked up
%                            at, 1/m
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
%   % * Several objects, by Sean's shift rule; Spans and LookAhead. For one
%   %   object the results are as before (W159, D284)
%   % * Roads whose radius changes (W159, D308)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesKeepOutZone
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - Swerves to the right (now: mirror the road and the objects)

arguments
	swerveTable
	objectBox
	transversePositions
	options.RoadCurvature = 0
	options.FarthestLeft = 0
	options.SideSpace = []
	options.LookAhead = []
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
	neededFields = {'Paths','Periods','HalfWidth','CGToFrontBumper','CGToRearBumper'};
	if ~isstruct(swerveTable) || ~all(isfield(swerveTable, neededFields))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badTable', 'swerveTable must come from fcn_VD_maneuverEnvelopesSwerveTable.');
	end
	if ~isnumeric(objectBox) || size(objectBox,2)~=4 || isempty(objectBox) || ~all(objectBox(:,2) > objectBox(:,1)) || ~all(objectBox(:,4) > objectBox(:,3))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badObject', 'objectBox must have rows of [nearStation farStation rightT leftT], each pair rising.');
	end
	if ~isnumeric(transversePositions) || ~iscolumn(transversePositions) || any(diff(transversePositions) <= 0)
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badPositions', 'transversePositions must be an M x 1 column, rising.');
	end
	isTable = ~isvector(options.RoadCurvature) && size(options.RoadCurvature,2)==2 && all(diff(options.RoadCurvature(:,1)) > 0);
	if ~isnumeric(options.RoadCurvature) || ~all(isfinite(options.RoadCurvature),'all') || ~(isscalar(options.RoadCurvature) || isTable)
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badCurvature', 'RoadCurvature must be one finite number (1/m), or rows of [station curvature] with rising stations.');
	end
	if ~isempty(options.LookAhead) && (~isscalar(options.LookAhead) || ~(options.LookAhead >= 0))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badLookAhead', 'LookAhead must be one number, 0 or more (m).');
	end
	if ~isscalar(options.FarthestLeft) || isnan(options.FarthestLeft) || (~isempty(options.SideSpace) && (~isscalar(options.SideSpace) || ~(options.SideSpace >= 0)))
		error('fcn_VD_maneuverEnvelopesKeepOutZone:badLimits', 'FarthestLeft must be one number, and SideSpace one number, 0 or more.');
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
flag_isWinding = size(options.RoadCurvature,1) > 1;
if isempty(options.SideSpace)
	options.SideSpace = 0.1 + 0.2*flag_isWinding;     % the look-up is less exact on a winding road
end
if flag_isWinding
	zone = fcn_INTERNAL_windingRoad(swerveTable, objectBox, transversePositions, options);
else
	zone = fcn_INTERNAL_fixedCurvature(swerveTable, objectBox, transversePositions, options);
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	if ~isempty(zone.ZonePath)
		fill(axesHandle, zone.ZonePath(:,1), zone.ZonePath(:,2), [1 0.85 0.8], 'EdgeColor', 'none', 'DisplayName', 'keep-out zone (for the CG)');
	elseif ~isempty(zone.Spans)
		% One thin strip per row
		halfStrip = median(diff(transversePositions))/2;
		if isnan(halfStrip)
			halfStrip = 0.05;
		end
		patch(axesHandle, zone.Spans(:,[2 3 3 2])', zone.Spans(:,1)' + halfStrip*[-1; -1; 1; 1], [1 0.85 0.8], 'EdgeColor', 'none', 'DisplayName', 'keep-out zone (for the CG)');
	end
	plot(axesHandle, zone.LastStations, transversePositions, 'r-', 'LineWidth', 2.5, 'DisplayName', 'last moment');
	grownLines = plot(axesHandle, zone.GrownBox(:,[1 2 2 1 1])', zone.GrownBox(:,[3 3 4 4 3])', '-', 'Color', [0.95 0.5 0.3], 'LineWidth', 1, 'DisplayName', 'object, grown');
	set(grownLines(2:end), 'HandleVisibility', 'off');
	patch(axesHandle, objectBox(:,[1 2 2 1])', objectBox(:,[3 3 4 4])', [0.3 0.3 0.3], 'DisplayName', 'object');
	xlabel(axesHandle, 'Station along the road (m)');
	ylabel(axesHandle, 'Transverse T (m, left is positive)');
	title(axesHandle, sprintf('Keep-out zone, road curvature %.4f to %.4f 1/m', min(zone.UsedCurvatures), max(zone.UsedCurvatures)));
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

%% fcn_INTERNAL_fixedCurvature
function zone = fcn_INTERNAL_fixedCurvature(swerveTable, objectBox, transversePositions, options)
% The zone on a road of one curvature
roadCurvature = options.RoadCurvature;
Npositions = numel(transversePositions);
Nobjects = size(objectBox, 1);

% The swerves on this curve. A car right of the center of a left curve
% drives a slightly wider circle; the middle position stands for all
% (across a 3.6 m lane on a 150 m curve their curvatures differ by 1 %)
middleT = mean(transversePositions([1 end]));
swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, roadCurvature/(1 - roadCurvature*middleT), FigNum=-1);

% The objects, grown by the car's size. On a left curve the car's nose
% points into the curve and its tail hangs out to the right: allow for it
steadyHeading = swerves.Headings(1,1,1);
tailAllowance = swerveTable.CGToRearBumper*max(0, sin(steadyHeading));
sideGrowth = swerveTable.HalfWidth + options.SideSpace;
grownBox = objectBox + [-swerveTable.CGToFrontBumper, swerveTable.CGToRearBumper, -sideGrowth, sideGrowth + tailAllowance];

% The same on the right side of an object, for a car that stays to the
% right of it: on a left curve the nose hangs out, on a right curve the tail
noseAllowance = max(swerveTable.CGToFrontBumper*max(0, sin(steadyHeading)), swerveTable.CGToRearBumper*max(0, -sin(steadyHeading)));
rightSides = grownBox(:,3) - noseAllowance;

% How far beyond the end of a swerve the lane must be free: a car that has
% just swerved must still be able to stop (Sean, D284)
lookAhead = options.LookAhead;
if isempty(lookAhead)
	lookAhead = swerveTable.Speed^2/(2*9.81*swerveTable.AccelerationLimit);
end
endRow = find(swerveTable.TimesAfter <= 0, 1, 'last');         % the end of the swerve; the stored paths go on for 1 s

% Finer periods, from the stored ones
finePeriods = linspace(swerves.Periods(1), swerves.Periods(end), 121);
Nfine = numel(finePeriods);
[Ninstants, ~, Nshares] = size(swerves.Offsets);
toFinePeriods = @(values) permute(interp1(swerves.Periods, permute(values, [2 1 3]), finePeriods, 'makima'), [2 1 3]);
fineDistances = toFinePeriods(swerves.Distances);
fineOffsets = toFinePeriods(swerves.Offsets);
fineAmplitudes = interp1(swerves.Periods, swerves.FullAmplitudes, finePeriods, 'makima');
furthest = reshape(max(fineOffsets, [], 1), Nfine, Nshares);   % how far left each swerve goes
final = reshape(fineOffsets(end,:,:), Nfine, Nshares);         % where it ends: up to 0.2 m less

lastStations = nan(Npositions, 1);
firstObject = nan(Npositions, 1);
periods = nan(Npositions, 1);
shares = nan(Npositions, 1);
amplitudes = nan(Npositions, 1);
swerveStations = nan(Ninstants, Npositions);
swerveTransverse = nan(Ninstants, Npositions);
flagNeedsSwerve = any(transversePositions' > grownBox(:,3) & transversePositions' < grownBox(:,4), 1)';
flagImpossible = false(Npositions, 1);
spans = zeros(0, 3);
for ith_position = find(flagNeedsSwerve)'
	startT = transversePositions(ith_position);
	allowed = options.FarthestLeft - startT;      % how far left it may move
	stationPerMeter = 1/(1 - roadCurvature*startT);   % stations are along the center, not along the car's own line

	% The swerves to try, for each period. With one object, the hardest that
	% goes no further than allowed is always the best. With several, a
	% smaller one may fit between two of them: try more
	share = fcn_INTERNAL_largestShare(furthest, swerves.AmplitudeShares, allowed);
	if Nobjects > 1
		largest = min(allowed, max(furthest(:,end)));
		gapEnds = rightSides' - startT - 0.001;      % just right of an object
		gapEnds = gapEnds(gapEnds > 0 & gapEnds < largest);
		mostShare = share;
		for target = [largest*(1:11)/12, gapEnds]
			share = [share, fcn_INTERNAL_largestShare(furthest, swerves.AmplitudeShares, target)]; %#ok<AGROW>
		end
		for target = gapEnds
			share = [share, min(mostShare, fcn_INTERNAL_largestShare(final, swerves.AmplitudeShares, target))]; %#ok<AGROW>
		end
	end
	whichPeriod = repmat(1:Nfine, 1, numel(share)/Nfine);
	[distances, offsets] = fcn_INTERNAL_pathsAtShares(fineDistances, fineOffsets, swerves.AmplitudeShares, share, whichPeriod);

	% Where each swerve comes level with the right and the left side of each
	% object. Between the two, it must not be beside that object
	enters = nan(Nobjects, numel(share));
	leaves = nan(Nobjects, numel(share));
	for ith_object = 1:Nobjects
		leaves(ith_object,:) = fcn_INTERNAL_firstReach(distances, offsets, grownBox(ith_object,4) - startT);
		enters(ith_object,:) = fcn_INTERNAL_firstReach(distances, offsets, rightSides(ith_object) - startT);
	end
	flagClears = ~isnan(leaves);
	stillThere = repmat(max(distances(end,:), distances(endRow,:) + lookAhead/stationPerMeter), Nobjects, 1);
	leaves(~flagClears) = stillThere(~flagClears);     % ends beside it: free road is needed up to the look-ahead
	for ith_object = 1:Nobjects*(Nobjects > 1)
		% Unless it only peaks there and ends right of the object again
		isBeside = offsets >= rightSides(ith_object) - startT;
		peaksOnly = find(~flagClears(ith_object,:) & any(isBeside,1) & ~isBeside(end,:));
		[~, rowsFromEnd] = max(flipud(isBeside(:,peaksOnly)), [], 1);
		leaves(ith_object,peaksOnly) = distances(sub2ind(size(distances), Ninstants + 2 - rowsFromEnd, peaksOnly));
	end
	flagNeverMeets = isnan(enters) | (grownBox(:,4) <= startT);

	% The objects ahead in the car's own lane, nearest first. For each: slide
	% the swerve up to its corner, then further back for every other object
	% it would touch, until it touches none (Sean's shift rule, D284)
	inLane = find(startT > grownBox(:,3) & startT < grownBox(:,4));
	[~, order] = sort(grownBox(inLane,1));
	inLane = inLane(order)';
	reachedStation = -Inf;
	for ith_object = inLane
		starts = grownBox(ith_object,1) - leaves(ith_object,:)*stationPerMeter;
		starts(~flagClears(ith_object,:)) = -Inf;
		if Nobjects > 1
			for ith_shift = 1:Nobjects + 1
				flagConflict = ~flagNeverMeets & starts + leaves*stationPerMeter > grownBox(:,1) + 1E-9 ...
					& starts + enters*stationPerMeter < grownBox(:,2) - 1E-9;
				if ~any(flagConflict,'all')
					break
				end
				shifted = grownBox(:,1) - leaves*stationPerMeter;
				shifted(~flagConflict) = Inf;
				starts = min(starts, min(shifted, [], 1));
			end
		end

		% The latest one that stays clear. (After the swerve the path ends:
		% the car is taken to keep its place, until the look-ahead ends.)
		[latest, best] = max(starts);
		while isfinite(latest) && fcn_INTERNAL_touches(latest + distances(:,best)*stationPerMeter, startT + offsets(:,best), grownBox, rightSides, latest + distances(endRow,best)*stationPerMeter + lookAhead)
			starts(best) = -Inf;
			[latest, best] = max(starts);
		end
		if isfinite(latest)
			if latest > reachedStation
				spans(end+1,:) = [startT latest grownBox(ith_object,2)]; %#ok<AGROW>
			else
				spans(end,3) = max(spans(end,3), grownBox(ith_object,2));   % no safe place between the two
			end
			reachedStation = spans(end,3);
		else
			flagImpossible(ith_position) = true;
		end
		if ith_object==inLane(1)
			firstObject(ith_position) = ith_object;
			if isfinite(latest)
				lastStations(ith_position) = latest;
				periods(ith_position) = finePeriods(whichPeriod(best));
				shares(ith_position) = share(best);
				amplitudes(ith_position) = share(best)*fineAmplitudes(whichPeriod(best));
				swerveStations(:,ith_position) = latest + distances(:,best)*stationPerMeter;
				swerveTransverse(:,ith_position) = startT + offsets(:,best);
			end
		end
	end
end

% The zone's outline, for one object: along the last moments, along the
% grown object's left side to its far end, and back along the rightmost
% position. For several objects, Spans says it place by place
flagHasLast = ~isnan(lastStations);
zonePath = [];
if any(flagHasLast) && Nobjects==1
	outline = [lastStations(flagHasLast) transversePositions(flagHasLast)];
	zonePath = [outline; grownBox(1) grownBox(4); grownBox(2) grownBox(4); grownBox(2) outline(1,2); outline(1,:)];
end

bumperDistances = nan(Npositions, 1);
flagHasObject = ~isnan(firstObject);
bumperDistances(flagHasObject) = grownBox(firstObject(flagHasObject),1) - lastStations(flagHasObject);
zone = struct( ...
	'Transverse', transversePositions, ...
	'LastStations', lastStations, ...
	'BumperDistances', bumperDistances, ...
	'FlagNeedsSwerve', flagNeedsSwerve, ...
	'FlagImpossible', flagImpossible, ...
	'Periods', periods, ...
	'AmplitudeShares', shares, ...
	'Amplitudes', amplitudes, ...
	'SwerveStations', swerveStations, ...
	'SwerveTransverse', swerveTransverse, ...
	'GrownBox', grownBox, ...
	'ZonePath', zonePath, ...
	'FirstObject', firstObject, ...
	'Spans', spans, ...
	'UsedCurvatures', repmat(roadCurvature, Npositions, 1));
end % Ends fcn_INTERNAL_fixedCurvature

%% fcn_INTERNAL_windingRoad
function zone = fcn_INTERNAL_windingRoad(swerveTable, objectBox, transversePositions, options)
% The last moment on a road whose curvature changes. A swerve that starts at
% station s is looked up at the mean curvature of the road over that swerve
% (D308). That mean depends on s, and s on the mean, so:
%   1. the zone is found for several fixed curvatures;
%   2. going down the road, the last moment is the first place where a start
%      is later than the last moment for the mean curvature ahead of it.
road = options.RoadCurvature;
fixedOptions = {'FarthestLeft', options.FarthestLeft, 'SideSpace', options.SideSpace, 'LookAhead', options.LookAhead, 'FigNum', -1};
Npositions = numel(transversePositions);

% The stations that matter: from 150 m before the first object to the last
stations = (min(objectBox(:,1)) - 150:0.5:max(objectBox(:,2)))';
reach = [stations; stations(end) + (0.5:0.5:1.2*swerveTable.Speed*swerveTable.Periods(end))'];
curvatures = interp1(road(:,1), road(:,2), min(max(reach, road(1,1)), road(end,1)));
integral = [0; cumsum(0.25*(curvatures(1:end-1) + curvatures(2:end)))];       % of the curvature over the station

% Zones for fixed curvatures, over the range on this road
curvatureGrid = linspace(min(curvatures), max(curvatures), 9);
if curvatureGrid(end) - curvatureGrid(1) < 1E-9
	curvatureGrid = curvatureGrid(1) + [-1E-9 1E-9];
end
Ngrid = numel(curvatureGrid);
gridStations = nan(Npositions, Ngrid);
gridPeriods = nan(Npositions, Ngrid);
for ith_grid = 1:Ngrid
	gridZone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, transversePositions, 'RoadCurvature', curvatureGrid(ith_grid), fixedOptions{:});
	gridStations(:,ith_grid) = gridZone.LastStations;
	gridPeriods(:,ith_grid) = gridZone.Periods;
end

for ith_position = Npositions:-1:1
	% With no swerve for one of the curvatures, the interpolation gives NaN
	% near it: such a start does not count
	meanCurvatures = curvatures(1:numel(stations));
	for ith_pass = 1:3
		periods = interp1(curvatureGrid, gridPeriods(ith_position,:), meanCurvatures);
		periods(isnan(periods)) = 1.5;
		meanCurvatures = (interp1(reach, integral, stations + swerveTable.Speed*periods) - integral(1:numel(stations)))./(swerveTable.Speed*periods);
		meanCurvatures = min(max(meanCurvatures, curvatureGrid(1)), curvatureGrid(end));
	end
	latest = interp1(curvatureGrid, gridStations(ith_position,:), meanCurvatures);
	isInTime = stations <= latest;
	lastRow = find(isInTime(1:end-1) & ~isInTime(2:end), 1);
	if isempty(lastRow)
		lastRow = numel(stations);     % none needed, or none possible
	end

	% The swerve itself, at that mean curvature
	thisZone = fcn_VD_maneuverEnvelopesKeepOutZone(swerveTable, objectBox, transversePositions(ith_position), 'RoadCurvature', meanCurvatures(lastRow), fixedOptions{:});
	moved = min(0, stations(lastRow) - thisZone.LastStations);
	if lastRow==numel(stations) && thisZone.FlagNeedsSwerve
		thisZone.FlagImpossible = true;
		moved = NaN;
	end
	thisZone.LastStations = thisZone.LastStations + moved;
	thisZone.BumperDistances = thisZone.BumperDistances - moved;
	thisZone.SwerveStations = thisZone.SwerveStations + moved;
	if isnan(moved)
		thisZone.Spans = zeros(0, 3);
	elseif ~isempty(thisZone.Spans)
		thisZone.Spans = [transversePositions(ith_position) thisZone.LastStations thisZone.Spans(1,3)];
	end
	thisZone.UsedCurvatures = meanCurvatures(lastRow);
	places(ith_position) = thisZone; %#ok<AGROW>
end

zone = places(1);
for fieldName = ["LastStations" "BumperDistances" "FlagNeedsSwerve" "FlagImpossible" "Periods" "AmplitudeShares" "Amplitudes" "FirstObject" "Spans" "UsedCurvatures"]
	zone.(fieldName) = vertcat(places.(fieldName));
end
zone.Transverse = transversePositions;
zone.SwerveStations = [places.SwerveStations];
zone.SwerveTransverse = [places.SwerveTransverse];
zone.ZonePath = [];
end % Ends fcn_INTERNAL_windingRoad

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
function [distances, offsets] = fcn_INTERNAL_pathsAtShares(fineDistances, fineOffsets, amplitudeShares, share, whichPeriod)
% One path for each share, at its period: a blend of the two nearest
[Ninstants, Nperiods, Nshares] = size(fineOffsets);
lower = min(sum(amplitudeShares' <= share, 1), Nshares - 1);
fraction = (share - amplitudeShares(lower))./(amplitudeShares(lower+1) - amplitudeShares(lower));
firstElements = (whichPeriod-1)*Ninstants + (lower-1)*Ninstants*Nperiods;
rows = (1:Ninstants)' + firstElements;
nextRows = rows + Ninstants*Nperiods;
distances = (1 - fraction).*fineDistances(rows) + fraction.*fineDistances(nextRows);
offsets = (1 - fraction).*fineOffsets(rows) + fraction.*fineOffsets(nextRows);
end % Ends fcn_INTERNAL_pathsAtShares

%% fcn_INTERNAL_firstReach
function reached = fcn_INTERNAL_firstReach(distances, offsets, target)
% How far along each path (column) it has first moved left by target; 0
% when it starts there or further left, NaN when it never gets there
[Ninstants, Npaths] = size(offsets);
if target <= 0
	reached = zeros(1, Npaths);
	return
end
[flagEver, firstRow] = max(offsets >= target, [], 1);
usable = find(flagEver & firstRow > 1);
reached = nan(1, Npaths);
upper = sub2ind([Ninstants Npaths], firstRow(usable), usable);
fraction = (target - offsets(upper-1))./(offsets(upper) - offsets(upper-1));
reached(usable) = distances(upper-1) + fraction.*(distances(upper) - distances(upper-1));
end % Ends fcn_INTERNAL_firstReach

%% fcn_INTERNAL_touches
function flagTouches = fcn_INTERNAL_touches(stations, transverse, grownBox, rightSides, freeUntil)
% Does this one path enter a grown object, on the way or while the car
% keeps its place after it, up to station freeUntil? (1 mm of the left side
% is let go)
flagTouches = false;
for ith_object = 1:size(grownBox,1)
	leftSide = grownBox(ith_object,4) - 0.001;
	flagInside = stations > grownBox(ith_object,1) & stations < grownBox(ith_object,2) & transverse > rightSides(ith_object) & transverse < leftSide;
	flagAfter = stations(end) < grownBox(ith_object,2) & freeUntil > grownBox(ith_object,1) + 1E-6 ...
		& transverse(end) > rightSides(ith_object) & transverse(end) < leftSide;
	flagTouches = flagTouches || any(flagInside) || flagAfter;
end
end % Ends fcn_INTERNAL_touches
