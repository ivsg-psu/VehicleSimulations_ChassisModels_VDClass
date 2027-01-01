function roadSurface = fcn_VD_fillStandardRoadSurface(roadName, options)
%% fcn_VD_fillStandardRoadSurface
% Ready-made test roads, by name, so the same setup can be used again and
% again (D068): a dry road, an ice patch across the road, a patch in one
% lane, a split-mu road, a gravel shoulder; and roads with shape: a grade
% with a bank, a step, a speed bump, a pothole, bumps left and right in turn,
% a washboard, a crown with a ditch, rough ground. Each comes back as a road
% structure for fcn_VD_roadSurface, and the vehicle models' RoadSurface
% option. Design: Documents/Documentation_VDClass_RoadSurface.md, section 4.1.
%
% Friction boxes are given in station-transverse coordinates along the
% road's reference centerline (README C9): station s along the road from
% its start, transverse t positive to the LEFT. The road layout follows
% Sean's example (D069): the centerline is the double yellow, two lanes go
% the car's way to its right (left lane t = -LaneWidth to 0, right lane
% t = -2*LaneWidth to -LaneWidth), then a shoulder (t = -3*LaneWidth to
% -2*LaneWidth). The default centerline is placed so that a car driving
% along Y = 0 is centered in the RIGHT lane (t = -1.5*LaneWidth), and a
% lane change to the left of one LaneWidth ends centered in the left lane.
%
% The name is matched ignoring case, spaces, hyphens and underscores, and
% "μ" reads as "mu": 'Split-mu', 'split mu', 'split_μ' and 'splitMu' are
% one road (the spelling varies across the literature; Sean, D068).
%
% FORMAT:
%
%      roadSurface = fcn_VD_fillStandardRoadSurface(roadName, (Name=Value...))
%
%      allNames = fcn_VD_fillStandardRoadSurface('list')
%
% INPUTS:
%
%      roadName: one of the names below, or 'list'.
%
%          dry            the same friction everywhere (HighFriction)
%          icePatch       LowFriction across the whole road, for stations
%                         PatchStart to PatchStart + PatchLength
%          lanePatch      LowFriction in the right lane only (t from
%                         -2*LaneWidth to -LaneWidth), same stations as
%                         icePatch: the lane a lane change starts in
%          splitMu        LowFriction left of t = SplitAt, HighFriction
%                         right of it, all stations
%          gravelShoulder ShoulderFriction from t = -3*LaneWidth to
%                         -2*LaneWidth (the shoulder beside two lanes),
%                         all stations
%
%          Roads with shape (a grid of heights, HighFriction everywhere).
%          The vehicle models use only their friction until they have a
%          suspension. See them with fcn_VD_plotRoadSurface.
%          gradeAndBank   GradeAngle and BankAngle everywhere, from the
%                         grid's four corners alone
%          step           up by FeatureHeight at PatchStart, over 1 cm, and
%                         level from there on
%          speedBump      one smooth bump across the whole road
%          pothole        a square-edged hole, 0.7 m wide, under the right
%                         wheels of a car centered in the right lane
%          alternatingBumps  smooth bumps under the left wheels and the
%                         right wheels in turn; FeatureLength is from one
%                         left bump to the next
%          washboard      sine waves across the whole road; FeatureLength
%                         is one wave, FeatureHeight half of its height
%          crownAndDitch  2% down from the centerline to both sides, and a
%                         ditch beside the shoulder, FeatureHeight deep
%          offRoad        random ground, different under every wheel;
%                         FeatureHeight is its root mean square height,
%                         FeatureLength its longest wave
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      ReferencePath: [X Y], M x 2, the reference centerline. Default: a
%      straight road along +X at Y = 1.5*LaneWidth, from X = -50 m to
%      X = 500 m, so a car starting at the origin heading +X is centered in
%      the right lane with 50 m of road behind it (station = X + 50).
%
%      HighFriction: mu of the pavement, default dry pavement,
%      fcn_VD_roadFrictionCoefficient('dry') (0.75, D052).
%
%      LowFriction: mu of the patch or the low side, default ice,
%      fcn_VD_roadFrictionCoefficient('ice') (0.075, D052).
%
%      ShoulderFriction: mu of a gravel shoulder, default 0.5 (Sean, D069).
%
%      PatchStart: station where a patch starts (m), default 90 (40 m ahead
%      of a car starting at the origin on the default road).
%
%      PatchLength: length of a patch along the road (m), default 20; also
%      of the stretch with bumps in alternatingBumps and washboard.
%
%      FeatureHeight: how high or deep a shape is (m). Default []: step,
%      pothole 0.05, speedBump 0.08, alternatingBumps 0.06, washboard 0.02,
%      crownAndDitch 0.4, offRoad 0.05.
%
%      FeatureLength: how long a shape is along the road (m). Default []:
%      speedBump 1, pothole 0.5, alternatingBumps 4, washboard 0.8, offRoad
%      10.
%
%      GradeAngle, BankAngle: of gradeAndBank, in rad. Positive goes up along
%      the road, and up to the left. Defaults: 1 deg and 2 deg.
%
%      Seed: a whole number, 0 or more, that picks the offRoad ground.
%      Default 1. MATLAB's own random numbers are not disturbed.
%
%      LaneWidth: lane width (m), default 3.6576 (12 ft).
%
%      SplitAt: transverse position of the split-mu line (m), default
%      -1.5*LaneWidth, the middle of the right lane, so a car centered in
%      that lane has its left wheels on the low side.
%
%      FigNum: a figure number to plot the road. Default [] (no plot).
%
% OUTPUTS:
%
%      roadSurface: the road structure (fcn_VD_roadSurface), with a Name
%      field holding the road's name as written in the list above.
%
%      With 'list': a cell array of the road names.
%
% DEPENDENCIES:
%
%      fcn_VD_roadSurface, fcn_VD_plotRoadSurface (for the plot)
%      fcn_VD_roadFrictionCoefficient (the default frictions; the one
%      table of surface frictions, D052)
%
% EXAMPLES:
%
%      roadSurface = fcn_VD_fillStandardRoadSurface('split mu', LowFriction=0.2, FigNum=1);
%
%     See the script: script_test_fcn_VD_fillStandardRoadSurface
%     for a full test suite.
%
% This function was written on 2026_12_05 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardRoadSurface
%   % * First write (W048; D068, D069, D070)
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardRoadSurface
%   % * Eight roads with shape, on fcn_VD_roadSurface's new height grid
%   %   (W190, D333), with options FeatureHeight, FeatureLength, GradeAngle,
%   %   BankAngle and Seed
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardRoadSurface
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	roadName {mustBeTextScalar}
	options.ReferencePath = []
	options.HighFriction (1,1) double {mustBeNonnegative} = fcn_VD_roadFrictionCoefficient('dry')
	options.LowFriction (1,1) double {mustBeNonnegative} = fcn_VD_roadFrictionCoefficient('ice')
	options.ShoulderFriction (1,1) double {mustBeNonnegative} = 0.5
	options.PatchStart (1,1) double = 90
	options.PatchLength (1,1) double {mustBeNonnegative} = 20
	options.LaneWidth (1,1) double {mustBePositive} = 3.6576
	options.SplitAt = []
	options.FeatureHeight = []
	options.FeatureLength = []
	options.GradeAngle (1,1) double {mustBeFinite} = deg2rad(1)
	options.BankAngle (1,1) double {mustBeFinite} = deg2rad(2)
	options.Seed (1,1) double {mustBeInteger, mustBeNonnegative} = 1
	options.FigNum = []
end

%% Debugging and Input checks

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

%% The road names (EDIT HERE: the one list, D015)
roadNames = {'dry', 'icePatch', 'lanePatch', 'splitMu', 'gravelShoulder', ...
	'gradeAndBank', 'step', 'speedBump', 'pothole', 'alternatingBumps', 'washboard', 'crownAndDitch', 'offRoad'};

if strcmpi(roadName, 'list')
	roadSurface = roadNames;
	return
end

%% Find the road by name, whatever the spelling (D068)
nameKey = fcn_INTERNAL_nameKey(roadName);
matchIndex = find(strcmp(nameKey, cellfun(@fcn_INTERNAL_nameKey, roadNames, 'UniformOutput', false)), 1);
if isempty(matchIndex)
	error('fcn_VD_fillStandardRoadSurface:unknownRoad', 'Unknown road ''%s''. Known roads: %s.', roadName, strjoin(roadNames, ', '));
end
thisName = roadNames{matchIndex};

referencePath = options.ReferencePath;
if isempty(referencePath)
	referencePath = [-50 1.5*options.LaneWidth; 500 1.5*options.LaneWidth];
end
if ~isnumeric(referencePath) || size(referencePath,2) ~= 2 || size(referencePath,1) < 2
	error('fcn_VD_fillStandardRoadSurface:badReferencePath', 'ReferencePath must be M x 2 [X Y], M >= 2.');
end
splitAt = options.SplitAt;
if isempty(splitAt)
	splitAt = -1.5*options.LaneWidth;
end

%% Build the road
friction = struct('Type','constant', 'Value', options.HighFriction);
ground = [];
patchStations = [options.PatchStart, options.PatchStart + options.PatchLength];
switch thisName
	case 'dry'
		% (the same friction everywhere, as set above)
	case 'icePatch'
		friction = fcn_INTERNAL_boxes([patchStations -Inf Inf options.LowFriction], options.HighFriction);
	case 'lanePatch'
		friction = fcn_INTERNAL_boxes([patchStations -2*options.LaneWidth -options.LaneWidth options.LowFriction], options.HighFriction);
	case 'splitMu'
		friction = fcn_INTERNAL_boxes([-Inf Inf splitAt Inf options.LowFriction], options.HighFriction);
	case 'gravelShoulder'
		friction = fcn_INTERNAL_boxes([-Inf Inf -3*options.LaneWidth -2*options.LaneWidth options.ShoulderFriction], options.HighFriction);
	otherwise
		ground = fcn_INTERNAL_shape(thisName, referencePath, patchStations, options);
end
if isempty(ground)
	roadSurface = struct('Name', thisName, 'Type', 'flat', 'Height', 0, ...
		'ReferencePath', referencePath, 'Friction', friction);
else
	roadSurface = struct('Name', thisName, 'Type', 'stGrid', 'Stations', ground.Stations, 'Transverse', ground.Transverse, ...
		'Heights', ground.Heights, 'ReferencePath', referencePath, 'Friction', friction);
end

%% Plot the results (for debugging)?
flag_do_plots = ~isempty(options.FigNum) && ~isequal(options.FigNum, -1);
if flag_do_plots && ~isempty(ground)
	% The stretch around the shape, with the tracks of a car in the right
	% lane; closer for one small shape, and for the pothole only that lane
	stationRange = patchStations(1) + [-5 20];
	transverseRange = [];
	if any(strcmp(thisName, {'step', 'speedBump', 'pothole'}))
		stationRange = patchStations(1) + [-3 5];
	end
	if strcmp(thisName, 'pothole')
		transverseRange = [-2 -1]*options.LaneWidth;
	end
	stationRange = [max(0, stationRange(1)), min(ground.Stations(end), stationRange(2))];
	fcn_VD_plotRoadSurface(roadSurface, StationRange=stationRange, TransverseRange=transverseRange, ...
		TrackPositions=-1.5*options.LaneWidth + [0.8 -0.8], FigNum=options.FigNum);
elseif flag_do_plots
	% Sample points over the first 200 m of the road, from the shoulder to
	% one lane left of the centerline, so the plot shows the friction pattern
	pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
	[sampleS, sampleT] = meshgrid(linspace(0, min(pathLength, 200), 101), linspace(-3.5*options.LaneWidth, options.LaneWidth, 19));
	sampleXY = real(fcn_Path_convertSt2XY(referencePath, [sampleS(:) sampleT(:)], [], -1));
	fcn_VD_roadSurface(roadSurface, sampleXY, FigNum=options.FigNum);
	figHandle = findobj(groot, 'Type', 'figure', 'Number', options.FigNum);
	axesHandle = figHandle(1).CurrentAxes;
	% A road is long and narrow: stretch the sideways axis so lanes show
	axis(axesHandle, 'normal');
	xlim(axesHandle, [min(sampleXY(:,1)) max(sampleXY(:,1))] + [-5 5]);
	ylim(axesHandle, [min(sampleXY(:,2)) max(sampleXY(:,2))] + [-2 2]);
	title(axesHandle, sprintf('Standard road ''%s'': points colored by \\mu (first 200 m; sideways axis stretched)', thisName));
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

%% fcn_INTERNAL_nameKey
function nameKey = fcn_INTERNAL_nameKey(name)
% Lower case, "μ" (either code point) as "mu", no spaces, hyphens or underscores
nameKey = lower(char(name));
nameKey = strrep(nameKey, char(956), 'mu');   % Greek small letter mu
nameKey = strrep(nameKey, char(181), 'mu');   % micro sign
nameKey = regexprep(nameKey, '[\s\-_]', '');
end % Ends fcn_INTERNAL_nameKey

%% fcn_INTERNAL_shape
function ground = fcn_INTERNAL_shape(thisName, referencePath, patchStations, options)
% The height grid of a road with shape: its lines along and across the road,
% close together only where the shape needs them, and the heights
laneWidth = options.LaneWidth;
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
roadEdges = [-3*laneWidth, 2*laneWidth];           % m: the shoulder's edge, and two lanes to the left
laneCenter = -1.5*laneWidth;
edgeLength = 0.01;                                 % m: a sharp edge is a ramp this long
switch thisName        % the default height and length of each shape (EDIT HERE)
	case 'step',             shapeHeight = 0.05; shapeLength = edgeLength;
	case 'speedBump',        shapeHeight = 0.08; shapeLength = 1;
	case 'pothole',          shapeHeight = 0.05; shapeLength = 0.5;
	case 'alternatingBumps', shapeHeight = 0.06; shapeLength = 4;
	case 'washboard',        shapeHeight = 0.02; shapeLength = 0.8;
	case 'crownAndDitch',    shapeHeight = 0.4;  shapeLength = Inf;
	case 'offRoad',          shapeHeight = 0.05; shapeLength = 10;
	otherwise,               shapeHeight = 0;    shapeLength = Inf;
end
if ~isempty(options.FeatureHeight), shapeHeight = options.FeatureHeight; end
if ~isempty(options.FeatureLength) && ~strcmp(thisName, 'step'), shapeLength = options.FeatureLength; end
if ~isnumeric(shapeHeight) || ~isscalar(shapeHeight) || ~isfinite(shapeHeight) || ~isnumeric(shapeLength) || ~isscalar(shapeLength) || ~(shapeLength > 0)
	error('fcn_VD_fillStandardRoadSurface:feature', 'FeatureHeight must be one finite number of meters, and FeatureLength one more than 0.');
end
start = patchStations(1);
stations = [0 pathLength];
transverse = roadEdges;

switch thisName
	case 'gradeAndBank'
		heights = tan(options.GradeAngle)*stations + tan(options.BankAngle)*transverse';
	case 'step'
		stations = [0, start, start + shapeLength, pathLength];
		heights = shapeHeight*[0 0 1 1; 0 0 1 1];
	case 'speedBump'
		along = linspace(0, 1, 41);
		stations = [0, start + shapeLength*along, pathLength];
		heights = shapeHeight*[0, (1 - cos(2*pi*along))/2, 0].*[1; 1];
	case 'pothole'
		stations = [0, start, start + edgeLength, start + shapeLength, start + shapeLength + edgeLength, pathLength];
		holeCenter = laneCenter - 0.8;             % where a car's right wheels go
		transverse = [roadEdges(1), holeCenter - 0.35 - edgeLength, holeCenter - 0.35, holeCenter + 0.35, holeCenter + 0.35 + edgeLength, roadEdges(2)];
		heights = -shapeHeight*[0 0 1 1 0 0]'*[0 0 1 1 0 0];
	case 'alternatingBumps'
		numWaves = max(1, round(diff(patchStations)/shapeLength));
		along = linspace(0, numWaves, 80*numWaves + 1);
		stations = [0, start + shapeLength*along, pathLength];
		wave = [0, sin(2*pi*along), 0];
		transverse = [roadEdges(1), laneCenter - edgeLength/2, laneCenter + edgeLength/2, roadEdges(2)];
		heights = shapeHeight*[max(-wave, 0); max(-wave, 0); max(wave, 0); max(wave, 0)];
	case 'washboard'
		numWaves = max(1, round(diff(patchStations)/shapeLength));
		along = linspace(0, numWaves, 20*numWaves + 1);
		stations = [0, start + shapeLength*along, pathLength];
		heights = shapeHeight*[0, sin(2*pi*along), 0].*[1; 1];
	case 'crownAndDitch'
		ditchWidth = 3;                            % m
		transverse = [roadEdges(1) - ditchWidth, roadEdges(1) - ditchWidth/2, roadEdges(1), 0, roadEdges(2)];
		shoulderHeight = -0.02*abs(roadEdges(1));
		heights = [shoulderHeight; shoulderHeight - shapeHeight; shoulderHeight; 0; -0.02*roadEdges(2)].*[1 1];
	case 'offRoad'
		shortestWave = min(1.5, shapeLength/2);
		numLines = @(distance) max(2, ceil(distance/(shortestWave/10)) + 1);
		stations = linspace(0, pathLength, numLines(pathLength));
		transverse = linspace(roadEdges(1), roadEdges(2), numLines(diff(roadEdges)));
		heights = fcn_INTERNAL_randomGround(stations, transverse, [shortestWave shapeLength], shapeHeight, options.Seed);
end
if any(diff(stations) <= 0)
	error('fcn_VD_fillStandardRoadSurface:offRoadEnd', 'The shape must lie between the road''s start and end: PatchStart above 0, and room for it before station %.1f m.', pathLength);
end
ground = struct('Stations', stations, 'Transverse', transverse, 'Heights', heights);
end % Ends fcn_INTERNAL_shape

%% fcn_INTERNAL_randomGround
function heights = fcn_INTERNAL_randomGround(stations, transverse, waveLengths, rmsHeight, seed)
% A sum of sine waves that run in random directions, so that the ground
% differs from wheel to wheel. Longer waves are higher, by the square root of
% their length, as in fcn_VD_roadSurfaceRandomHeight (not fitted to measured
% ground)
numWaves = 40;
stream = RandStream('mt19937ar', 'Seed', seed);
lengths = waveLengths(1)*(waveLengths(2)/waveLengths(1)).^linspace(0, 1, numWaves);
directions = 2*pi*rand(stream, 1, numWaves);
phases = 2*pi*rand(stream, 1, numWaves);
amplitudes = sqrt(lengths);
amplitudes = amplitudes*rmsHeight/sqrt(sum(amplitudes.^2)/2);
heights = zeros(numel(transverse), numel(stations));
for ith_wave = 1:numWaves
	heights = heights + amplitudes(ith_wave)*sin(2*pi/lengths(ith_wave)*(cos(directions(ith_wave))*stations ...
		+ sin(directions(ith_wave))*transverse') + phases(ith_wave));
end
end % Ends fcn_INTERNAL_randomGround

%% fcn_INTERNAL_boxes
function friction = fcn_INTERNAL_boxes(regions, defaultValue)
friction = struct('Type','stRegions', 'Regions', regions, 'DefaultValue', defaultValue);
end % Ends fcn_INTERNAL_boxes
