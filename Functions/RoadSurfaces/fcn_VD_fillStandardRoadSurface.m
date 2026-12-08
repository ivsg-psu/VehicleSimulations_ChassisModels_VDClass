function roadSurface = fcn_VD_fillStandardRoadSurface(roadName, options)
%% fcn_VD_fillStandardRoadSurface
% Ready-made test roads, by name, so the same setup can be used again and
% again (D068): a dry road, an ice patch across the road, a patch in one
% lane, a split-mu road, a gravel shoulder. Each comes back as a road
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
%      PatchLength: length of a patch along the road (m), default 20.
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
%      fcn_VD_roadSurface (for the plot)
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

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - Roads with shape (bump, bank, grade) when fcn_VD_roadSurface has them (W030).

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
	options.FigNum = []
end

%% The road names (EDIT HERE: the one list, D015)
roadNames = {'dry', 'icePatch', 'lanePatch', 'splitMu', 'gravelShoulder'};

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
patchStations = [options.PatchStart, options.PatchStart + options.PatchLength];
switch thisName
	case 'dry'
		friction = struct('Type','constant', 'Value', options.HighFriction);
	case 'icePatch'
		friction = fcn_INTERNAL_boxes([patchStations -Inf Inf options.LowFriction], options.HighFriction);
	case 'lanePatch'
		friction = fcn_INTERNAL_boxes([patchStations -2*options.LaneWidth -options.LaneWidth options.LowFriction], options.HighFriction);
	case 'splitMu'
		friction = fcn_INTERNAL_boxes([-Inf Inf splitAt Inf options.LowFriction], options.HighFriction);
	case 'gravelShoulder'
		friction = fcn_INTERNAL_boxes([-Inf Inf -3*options.LaneWidth -2*options.LaneWidth options.ShoulderFriction], options.HighFriction);
end
roadSurface = struct('Name', thisName, 'Type', 'flat', 'Height', 0, ...
	'ReferencePath', referencePath, 'Friction', friction);

%% Plot the results (for debugging)?
if ~isempty(options.FigNum) && ~isequal(options.FigNum, -1)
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

%% fcn_INTERNAL_boxes
function friction = fcn_INTERNAL_boxes(regions, defaultValue)
friction = struct('Type','stRegions', 'Regions', regions, 'DefaultValue', defaultValue);
end % Ends fcn_INTERNAL_boxes
