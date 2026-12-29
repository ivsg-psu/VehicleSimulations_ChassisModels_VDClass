function [surfaceHeights, surfaceNormals, frictionCoefficients, surfaceSlopes] = fcn_VD_roadSurface(roadSurface, tirePositions, options)
%% fcn_VD_roadSurface
% The ground under each tire: its height, its slopes, its surface normal, and
% its friction coefficient (mu). Design: Documents/Documentation_VDClass_RoadSurface.md.
%
% The road is described by one structure (README C7):
%   roadSurface.Type           the ground's shape, one of
%       'flat'                 the same height everywhere:
%                              roadSurface.Height (m), default 0.
%       'stGrid'               a grid of heights that bends with the road
%                              (Q419, D333): roadSurface.Stations (1 x S, m,
%                              increasing), roadSurface.Transverse (1 x T, m,
%                              increasing) and roadSurface.Heights (T x S,
%                              m), one row per transverse position, one
%                              column per station. The lines need not be
%                              evenly spaced: a grade and a bank need only
%                              their corners, a sharp edge two lines close
%                              together. Put a line wherever the slope
%                              changes (the ridge of a crown, for example).
%                              Between the lines, height is interpolated;
%                              the slopes come from the same four corners,
%                              so they always agree with the heights. So
%                              keep heights in full precision, and smooth
%                              measured ones first: 1 mm of noise on lines 5
%                              cm apart is 1 deg of slope. A point off the
%                              grid gets the nearest edge height, with one
%                              warning per call (none in fast mode).
%   roadSurface.ReferencePath  [X Y], M x 2, the road's reference
%                              centerline. Needed by everything given in
%                              station-transverse coordinates.
%   roadSurface.Friction       the friction layer, a structure. Its grid or
%                              boxes need not match the grid of heights:
%       .Type = 'constant'     every point gets .Value (default: dry
%                              pavement, fcn_VD_roadFrictionCoefficient('dry')).
%       .Type = 'stRegions'    boxes along the road in station-transverse
%                              coordinates (README C9), one per row of
%                              .Regions = [sStart sEnd tLow tHigh mu] (m, m,
%                              m, m, -). A point in no box gets
%                              .DefaultValue (default: dry pavement). Where boxes
%                              overlap, the LOWEST mu wins, whatever the row
%                              order, so a setup mistake can only make the
%                              road worse, never better (D070). The default
%                              is not part of that comparison: a box may be
%                              grippier than the default. Box edges may be
%                              -Inf or Inf.
%       .Type = 'stGrid'       a grid of mu values that bends with the road:
%                              .Stations (1 x S, m, increasing) and
%                              .Transverse (1 x T, m, increasing) along
%                              roadSurface.ReferencePath, and .Mu (T x S),
%                              one row per transverse position, one column
%                              per station (as imagesc draws it). .Method
%                              'linear' (default: mu blends between grid
%                              points) or 'nearest' (sharp patch edges). A
%                              point off the grid gets the nearest edge value,
%                              with one warning per call (none in fast mode).
%                              Only the road's strip is stored, so a long
%                              winding road costs little memory (Sean, Q247 A).
%
% Why station-transverse: roads bend, but friction patches (a gravel
% shoulder, a wet lane) keep their place across the road. A box
% [sStart sEnd tLow tHigh] follows an S-curve with no extra work; the same
% patch in XY would need a hand-made polygon (Sean, D069). t is positive to
% the LEFT of the reference centerline, facing its direction of travel, so a
% car in its own lane usually has negative t (README C9).
%
% Each tire's [X Y] is converted to [s t] with fcn_Path_convertXY2St
% (PathClass). Near a corner of the reference path that function can
% return a complex t: its imaginary part says how far the bend pushes the
% point out of the box being asked about. That small error is accepted
% here and only the real part is used (Sean, 2026-12-05 13:43).
% On the inside of such a corner the station jumps, by the distance t times
% the change of heading, and the height jumps with it: 3 cm of station at t =
% 1.8 m on a 60 m curve with path points 1 m apart. A curved road with
% heights needs closely spaced path points.
%
% FORMAT:
%
%      [surfaceHeights, surfaceNormals, frictionCoefficients, surfaceSlopes] = ...
%          fcn_VD_roadSurface(roadSurface, tirePositions, (InputCoordinates=...), (FindFriction=...), (FigNum=...))
%
%      allTypes = fcn_VD_roadSurface('list')
%
% INPUTS:
%
%      roadSurface: the structure above (for example from
%      fcn_VD_fillStandardRoadSurface), or the word 'list'.
%
%      tirePositions: N x 2, each tire's contact point [X Y] in meters
%      (ENU, README C1), or [station transverse] with InputCoordinates="ST".
%      One row per tire; for four tires in the order
%      FL RL RR FR (README C5). The ground is read straight below each
%      point.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      InputCoordinates: "XY" (default), or "ST" when tirePositions are
%      already station and transverse position along the road. "ST" skips the
%      conversion, which takes longer than the lookup itself.
%
%      FindFriction: true (default), or false when only heights and slopes
%      are needed: faster, and frictionCoefficients is then [] (unless the
%      points are plotted).
%
%      FigNum: a figure number to plot the road's friction boxes and the
%      points, colored by mu. If -1, skips input checks and plotting (fast
%      mode, for use inside a simulation loop). Default [].
%
% OUTPUTS:
%
%      surfaceHeights: N x 1, height of the ground at each point (m).
%
%      surfaceNormals: N x 3, unit normal [nE nN nU] at each point; flat
%      ground gives [0 0 1]. With InputCoordinates="ST" its parts are [along
%      the road, to the left, up].
%
%      frictionCoefficients: N x 1, mu at each point.
%
%      surfaceSlopes: N x 2, the height's change per meter along the road (up
%      the station) and per meter to its left, no units. A wheel that moves
%      at [sDot tDot] sees the road rise at sum(surfaceSlopes.*[sDot tDot],2).
%
%      With 'list': a structure array, one element per type, with fields
%      Layer ('ground' or 'friction'), Name and Description.
%
% DEPENDENCIES:
%
%      fcn_Path_convertXY2St (PathClass), for all that is given in
%      station-transverse coordinates
%      fcn_VD_roadFrictionCoefficient (the default friction, dry pavement)
%      fcn_VD_roadFrictionColormap (the plot's colors)
%
% EXAMPLES:
%
%      roadSurface = fcn_VD_fillStandardRoadSurface('splitMu');
%      [~, ~, mu] = fcn_VD_roadSurface(roadSurface, [10 1; 10 -1], FigNum=1);
%
%      % 1 deg uphill and 2 deg down to the right, from four corners
%      stations = [0 100]; transverse = [-4 4];
%      road = struct('Type','stGrid', 'ReferencePath', [0 0; 100 0], 'Stations', stations, ...
%          'Transverse', transverse, 'Heights', tand(1)*stations + tand(2)*transverse');
%      [height, normal] = fcn_VD_roadSurface(road, [25 -1.5]);
%
%     To see a road, use fcn_VD_plotRoadSurface.
%
%     See the script: script_test_fcn_VD_roadSurface
%     for a full test suite.
%
% This function was written on 2026_12_05 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurface
%   % * First write: flat ground; constant and stRegions friction
%   %   (W048; D067 to D070; design note section 2 and 4)
%   % * Plot colors look like the road, from fcn_VD_roadFrictionColormap
%   %   (Sean's ASIDE 2026-12-05 14:03)
%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurface
%   % * New friction type 'stGrid': a grid of mu in station-transverse
%   %   coordinates along the reference path (W030, Q247 A)

%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurface
%   % * New ground type 'stGrid': a grid of heights in station-transverse
%   %   coordinates, with its slopes and normals (W190, Q419 A). It takes the
%   %   place of the design note's plane, step, bump, sine and grid types
%   % * New output surfaceSlopes; new option InputCoordinates
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurface
%   % * New option FindFriction: false skips the friction, for a suspension,
%   %   which needs heights and slopes only (W190)

% TO-DO:
%
% (none)

arguments
	roadSurface
	tirePositions = []
	options.InputCoordinates = "XY"
	options.FindFriction = true
	options.FigNum = []
end

if ischar(roadSurface) || isstring(roadSurface)
	if strcmpi(roadSurface, 'list')
		surfaceHeights = fcn_INTERNAL_typeList;
		surfaceNormals = [];
		frictionCoefficients = [];
		surfaceSlopes = [];
		return
	end
	error('fcn_VD_roadSurface:badRoadSurface', 'roadSurface must be a structure, or the word ''list''.');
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
	fcn_INTERNAL_checkInputs(roadSurface, tirePositions, fcn_INTERNAL_typeList, options.InputCoordinates);
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

%% Main code starts here
Npoints = size(tirePositions,1);
flagInputIsST = strcmpi(options.InputCoordinates, 'ST');
flagHeightGrid = isfield(roadSurface,'Type') && strcmpi(roadSurface.Type, 'stGrid');

% Friction layer
frictionLayer = struct('Type','constant');
if isfield(roadSurface,'Friction') && ~isempty(roadSurface.Friction)
	frictionLayer = roadSurface.Friction;
end

% Each point's station and transverse position on the reference path, once
% for all layers; real part only (see the header)
if flagInputIsST
	stPoints = tirePositions;
elseif Npoints > 0 && (flagHeightGrid || any(strcmpi(frictionLayer.Type, {'stRegions','stGrid'})))
	stPoints = real(fcn_Path_convertXY2St(roadSurface.ReferencePath, tirePositions, [], -1));
else
	stPoints = [];
end

% The ground's height and slopes
if flagHeightGrid && Npoints > 0
	[surfaceHeights, surfaceSlopes, flagOffGrid] = fcn_INTERNAL_heightInGrid(roadSurface, stPoints);
	if ~flag_max_speed && any(flagOffGrid)
		warning('fcn_VD_roadSurface:offHeightGrid', '%d of %d points are off the height grid; each gets the nearest edge height.', sum(flagOffGrid), Npoints);
	end
	% The height's change per meter along the normal's first two axes: along
	% the road and to its left, or turned with the road to east and north
	gradient = surfaceSlopes;
	if ~flagInputIsST
		pathDirections = fcn_INTERNAL_pathDirections(roadSurface.ReferencePath, stPoints(:,1));
		gradient = [surfaceSlopes(:,1).*pathDirections(:,1) - surfaceSlopes(:,2).*pathDirections(:,2), ...
			surfaceSlopes(:,1).*pathDirections(:,2) + surfaceSlopes(:,2).*pathDirections(:,1)];
	end
	surfaceNormals = [-gradient, ones(Npoints,1)]./sqrt(1 + sum(gradient.^2, 2));
else
	% Flat: every point at one height, normal straight up
	groundHeight = 0;
	if isfield(roadSurface,'Height') && ~isempty(roadSurface.Height)
		groundHeight = roadSurface.Height;
	end
	surfaceHeights = groundHeight*ones(Npoints,1);
	surfaceSlopes = zeros(Npoints,2);
	surfaceNormals = repmat([0 0 1], Npoints, 1);
end

% The friction, unless the caller needs only heights and slopes
frictionToFind = lower(frictionLayer.Type);
if ~options.FindFriction && ~flag_do_plots
	frictionToFind = 'none';
end
switch frictionToFind
	case 'none'
		frictionCoefficients = [];

	case 'constant'
		frictionValue = fcn_INTERNAL_fieldOrDefault(frictionLayer, 'Value', []);
		if isempty(frictionValue), frictionValue = fcn_VD_roadFrictionCoefficient('dry'); end
		frictionCoefficients = frictionValue*ones(Npoints,1);

	case 'stregions'
		defaultValue = fcn_INTERNAL_fieldOrDefault(frictionLayer, 'DefaultValue', []);
		if isempty(defaultValue), defaultValue = fcn_VD_roadFrictionCoefficient('dry'); end
		frictionCoefficients = defaultValue*ones(Npoints,1);
		regions = frictionLayer.Regions;
		if Npoints > 0 && ~isempty(regions)
			stations = stPoints(:,1);
			transverse = stPoints(:,2);
			% Every point against every box at once: N x B
			flagInBox = stations >= regions(:,1)' & stations <= regions(:,2)' ...
				& transverse >= regions(:,3)' & transverse <= regions(:,4)';
			boxFriction = repmat(regions(:,5)', Npoints, 1);
			boxFriction(~flagInBox) = Inf;
			% Where boxes overlap, the lowest mu wins (D070). The default is
			% used only for points in no box, so a box may also be grippier
			% than the default (a high-friction surface treatment).
			lowestBoxFriction = min(boxFriction, [], 2);
			flagInAnyBox = any(flagInBox, 2);
			frictionCoefficients(flagInAnyBox) = lowestBoxFriction(flagInAnyBox);
		end

	case 'stgrid'
		frictionCoefficients = zeros(Npoints,1);
		if Npoints > 0
			stations = stPoints(:,1);
			transverse = stPoints(:,2);
			interpolationMethod = fcn_INTERNAL_fieldOrDefault(frictionLayer, 'Method', 'linear');
			% griddedInterpolant wants the grid as {first index, second index}:
			% Mu's rows are transverse positions, its columns stations.
			% 'nearest' extrapolation gives a point off the grid its nearest
			% edge value, never NaN (design note section 6, test 9)
			frictionInterpolant = griddedInterpolant({frictionLayer.Transverse(:), frictionLayer.Stations(:)}, ...
				frictionLayer.Mu, interpolationMethod, 'nearest');
			frictionCoefficients = frictionInterpolant(transverse, stations);
			if ~flag_max_speed
				flagOffGrid = stations < frictionLayer.Stations(1) | stations > frictionLayer.Stations(end) ...
					| transverse < frictionLayer.Transverse(1) | transverse > frictionLayer.Transverse(end);
				if any(flagOffGrid)
					warning('fcn_VD_roadSurface:offGrid', '%d of %d points are off the friction grid; each gets the nearest edge value.', sum(flagOffGrid), Npoints);
				end
			end
		end

	otherwise
		error('fcn_VD_roadSurface:badFrictionType', 'Unknown friction type ''%s''; see fcn_VD_roadSurface(''list'').', frictionLayer.Type);
end

%% Plot the results (for debugging)?
if flag_do_plots
	% The points on the map
	tirePositionsXY = tirePositions;
	if flagInputIsST && Npoints > 0
		tirePositionsXY = real(fcn_Path_convertSt2XY(roadSurface.ReferencePath, tirePositions, [], -1));
	end
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	if isfield(roadSurface,'ReferencePath') && ~isempty(roadSurface.ReferencePath)
		plot(axesHandle, roadSurface.ReferencePath(:,1), roadSurface.ReferencePath(:,2), 'k-', 'LineWidth', 1.5, 'DisplayName', 'reference centerline');
	end
	if strcmpi(frictionLayer.Type,'stregions') && ~isempty(frictionLayer.Regions)
		fcn_INTERNAL_plotBoxes(axesHandle, roadSurface.ReferencePath, frictionLayer.Regions, tirePositionsXY);
	end
	if strcmpi(frictionLayer.Type,'stgrid')
		fcn_INTERNAL_plotGrid(axesHandle, roadSurface.ReferencePath, frictionLayer);
	end
	if Npoints > 0
		% Grey edges, so almost-white (icy) points still show on white
		scatter(axesHandle, tirePositionsXY(:,1), tirePositionsXY(:,2), 40, frictionCoefficients, 'filled', ...
			'MarkerEdgeColor', [0.5 0.5 0.5], 'DisplayName', 'query points');
	end
	% Colors that look like the road: dry grey, wet blue-grey, snow
	% white-blue, ice almost white (Sean, 2026-12-05 14:03); the colorbar
	% marks each surface of the friction table
	[frictionColors, ~, anchorTable] = fcn_VD_roadFrictionColormap(FigNum=-1);
	colormap(axesHandle, frictionColors);
	clim(axesHandle, [0 1]);
	colorbarHandle = colorbar(axesHandle);
	surfaceRows = 2:height(anchorTable)-1;
	set(colorbarHandle, 'Ticks', [0; anchorTable.Mu(surfaceRows); 1], ...
		'TickLabels', [{'0'}; cellstr(compose("%s %.3g", anchorTable.Surface(surfaceRows), anchorTable.Mu(surfaceRows))); {'1'}]);
	colorbarHandle.Label.String = 'friction coefficient \mu';
	xlabel(axesHandle, 'X, east (m)');
	ylabel(axesHandle, 'Y, north (m)');
	title(axesHandle, 'Road friction along the road, points colored by \mu');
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

%% fcn_INTERNAL_typeList
function typeList = fcn_INTERNAL_typeList
% The list of types (EDIT HERE: the one list, D015)
typeList = struct( ...
	'Layer',       {'ground', 'ground', 'friction', 'friction', 'friction'}, ...
	'Name',        {'flat', 'stGrid', 'constant', 'stRegions', 'stGrid'}, ...
	'Description', {'flat ground at roadSurface.Height (default 0)', ...
	'a grid roadSurface.Heights (T x S) at roadSurface.Transverse (1 x T) and roadSurface.Stations (1 x S) along roadSurface.ReferencePath; off the grid, the nearest edge height', ...
	'the same mu everywhere: Friction.Value (default: dry pavement)', ...
	'boxes [sStart sEnd tLow tHigh mu] along roadSurface.ReferencePath; lowest mu wins; Friction.DefaultValue elsewhere (default: dry pavement)', ...
	'a grid Friction.Mu (T x S) at Friction.Transverse (1 x T) and Friction.Stations (1 x S) along roadSurface.ReferencePath; off the grid, the nearest edge value'});
end % Ends fcn_INTERNAL_typeList

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(roadSurface, tirePositions, typeList, inputCoordinates)
% Clear errors for a badly built road or bad points
if ~isstruct(roadSurface) || ~isscalar(roadSurface)
	error('fcn_VD_roadSurface:badRoadSurface', 'roadSurface must be one structure (see fcn_VD_fillStandardRoadSurface).');
end
groundTypes = {typeList(strcmp({typeList.Layer},'ground')).Name};
if ~isfield(roadSurface,'Type') || ~any(strcmpi(roadSurface.Type, groundTypes))
	error('fcn_VD_roadSurface:badGroundType', 'roadSurface.Type must be one of: %s.', strjoin(groundTypes, ', '));
end
if ~(ischar(inputCoordinates) || isstring(inputCoordinates)) || ~any(strcmpi(inputCoordinates, {'XY','ST'}))
	error('fcn_VD_roadSurface:badInputCoordinates', 'InputCoordinates must be "XY" or "ST".');
end
if ~isnumeric(tirePositions) || (~isempty(tirePositions) && size(tirePositions,2) ~= 2) || any(~isfinite(tirePositions(:)))
	error('fcn_VD_roadSurface:badPoints', 'tirePositions must be N x 2 [X Y] (or [station transverse]), finite.');
end
if strcmpi(roadSurface.Type, 'stGrid')
	if ~all(isfield(roadSurface, {'Stations','Transverse','Heights'}))
		error('fcn_VD_roadSurface:badHeightGrid', 'stGrid ground needs roadSurface.Stations, roadSurface.Transverse and roadSurface.Heights.');
	end
	isLines = @(lines) isnumeric(lines) && isvector(lines) && numel(lines) >= 2 && all(isfinite(lines(:))) && all(diff(lines(:)) > 0);
	if ~isLines(roadSurface.Stations) || ~isLines(roadSurface.Transverse)
		error('fcn_VD_roadSurface:badHeightGrid', 'roadSurface.Stations and roadSurface.Transverse must each be at least 2 finite values, strictly increasing.');
	end
	if ~isnumeric(roadSurface.Heights) || ~isequal(size(roadSurface.Heights), [numel(roadSurface.Transverse) numel(roadSurface.Stations)]) || any(~isfinite(roadSurface.Heights(:)))
		error('fcn_VD_roadSurface:badHeightGrid', 'roadSurface.Heights must be T x S and finite: one row per transverse position (%d), one column per station (%d).', numel(roadSurface.Transverse), numel(roadSurface.Stations));
	end
	if strcmpi(inputCoordinates, 'XY') && (~isfield(roadSurface,'ReferencePath') || ~isnumeric(roadSurface.ReferencePath) || ...
			size(roadSurface.ReferencePath,2) ~= 2 || size(roadSurface.ReferencePath,1) < 2)
		error('fcn_VD_roadSurface:badReferencePath', 'stGrid ground needs roadSurface.ReferencePath, M x 2 [X Y], M >= 2.');
	end
end
if isfield(roadSurface,'Friction') && ~isempty(roadSurface.Friction)
	frictionLayer = roadSurface.Friction;
	frictionTypes = {typeList(strcmp({typeList.Layer},'friction')).Name};
	if ~isstruct(frictionLayer) || ~isfield(frictionLayer,'Type') || ~any(strcmpi(frictionLayer.Type, frictionTypes))
		error('fcn_VD_roadSurface:badFrictionType', 'roadSurface.Friction.Type must be one of: %s.', strjoin(frictionTypes, ', '));
	end
	if strcmpi(frictionLayer.Type,'stGrid')
		if ~isfield(frictionLayer,'Stations') || ~isfield(frictionLayer,'Transverse') || ~isfield(frictionLayer,'Mu')
			error('fcn_VD_roadSurface:badGrid', 'stGrid friction needs Friction.Stations, Friction.Transverse and Friction.Mu.');
		end
		gridStations = frictionLayer.Stations;
		gridTransverse = frictionLayer.Transverse;
		if ~isnumeric(gridStations) || ~isvector(gridStations) || numel(gridStations) < 2 || any(diff(gridStations(:)) <= 0) || any(~isfinite(gridStations(:))) ...
				|| ~isnumeric(gridTransverse) || ~isvector(gridTransverse) || numel(gridTransverse) < 2 || any(diff(gridTransverse(:)) <= 0) || any(~isfinite(gridTransverse(:)))
			error('fcn_VD_roadSurface:badGrid', 'Friction.Stations and Friction.Transverse must each be at least 2 finite values, strictly increasing.');
		end
		if ~isnumeric(frictionLayer.Mu) || ~isequal(size(frictionLayer.Mu), [numel(gridTransverse) numel(gridStations)])
			error('fcn_VD_roadSurface:badGrid', 'Friction.Mu must be T x S: one row per transverse position (%d), one column per station (%d).', numel(gridTransverse), numel(gridStations));
		end
		if any(~isfinite(frictionLayer.Mu(:))) || any(frictionLayer.Mu(:) < 0)
			error('fcn_VD_roadSurface:badGrid', 'Every Friction.Mu value must be finite and 0 or more.');
		end
		if isfield(frictionLayer,'Method') && ~isempty(frictionLayer.Method) && ~any(strcmpi(frictionLayer.Method, {'linear','nearest'}))
			error('fcn_VD_roadSurface:badGrid', 'Friction.Method must be ''linear'' or ''nearest''.');
		end
		if ~isfield(roadSurface,'ReferencePath') || ~isnumeric(roadSurface.ReferencePath) || ...
				size(roadSurface.ReferencePath,2) ~= 2 || size(roadSurface.ReferencePath,1) < 2
			error('fcn_VD_roadSurface:badReferencePath', 'stGrid friction needs roadSurface.ReferencePath, M x 2 [X Y], M >= 2.');
		end
	end
	if strcmpi(frictionLayer.Type,'stRegions')
		if ~isfield(frictionLayer,'Regions') || ~isnumeric(frictionLayer.Regions) || ...
				(~isempty(frictionLayer.Regions) && size(frictionLayer.Regions,2) ~= 5)
			error('fcn_VD_roadSurface:badRegions', 'Friction.Regions must be B x 5 rows [sStart sEnd tLow tHigh mu].');
		end
		regions = frictionLayer.Regions;
		if any(regions(:,2) < regions(:,1)) || any(regions(:,4) < regions(:,3))
			error('fcn_VD_roadSurface:badRegions', 'Each friction box needs sStart <= sEnd and tLow <= tHigh.');
		end
		if any(~isfinite(regions(:,5))) || any(regions(:,5) < 0)
			error('fcn_VD_roadSurface:badRegions', 'Each friction box needs a finite mu of 0 or more.');
		end
		if ~isfield(roadSurface,'ReferencePath') || ~isnumeric(roadSurface.ReferencePath) || ...
				size(roadSurface.ReferencePath,2) ~= 2 || size(roadSurface.ReferencePath,1) < 2
			error('fcn_VD_roadSurface:badReferencePath', 'stRegions friction needs roadSurface.ReferencePath, M x 2 [X Y], M >= 2.');
		end
	end
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_heightInGrid
function [heights, slopes, flagOffGrid] = fcn_INTERNAL_heightInGrid(roadSurface, stPoints)
% The height at each point, and its slopes along the road and to the left,
% all from the four corners of the grid cell the point is in
stationLines = roadSurface.Stations(:);
transverseLines = roadSurface.Transverse(:);
% A point off the grid is moved to the edge; past it the height no longer changes
stations = min(max(stPoints(:,1), stationLines(1)), stationLines(end));
transverse = min(max(stPoints(:,2), transverseLines(1)), transverseLines(end));
flagOffStations = stations ~= stPoints(:,1);
flagOffTransverse = transverse ~= stPoints(:,2);
flagOffGrid = flagOffStations | flagOffTransverse;

% The cell, and how far across it the point is (0 to 1). A point on a line
% belongs to the cell after it
stationCell = discretize(stations, stationLines);
transverseCell = discretize(transverse, transverseLines);
cellLength = stationLines(stationCell + 1) - stationLines(stationCell);
cellWidth = transverseLines(transverseCell + 1) - transverseLines(transverseCell);
along = (stations - stationLines(stationCell))./cellLength;
across = (transverse - transverseLines(transverseCell))./cellWidth;

numTransverse = numel(transverseLines);
cornerIndex = transverseCell + (stationCell - 1)*numTransverse;
rightNear = reshape(roadSurface.Heights(cornerIndex), [], 1);                      % right: the smaller t
rightFar  = reshape(roadSurface.Heights(cornerIndex + numTransverse), [], 1);      % far: the larger station
leftNear  = reshape(roadSurface.Heights(cornerIndex + 1), [], 1);
leftFar   = reshape(roadSurface.Heights(cornerIndex + numTransverse + 1), [], 1);

heights = (1-along).*(1-across).*rightNear + along.*(1-across).*rightFar + (1-along).*across.*leftNear + along.*across.*leftFar;
slopes = [((1-across).*(rightFar - rightNear) + across.*(leftFar - leftNear))./cellLength, ...
	((1-along).*(leftNear - rightNear) + along.*(leftFar - rightFar))./cellWidth];
slopes(flagOffStations,1) = 0;
slopes(flagOffTransverse,2) = 0;
end % Ends fcn_INTERNAL_heightInGrid

%% fcn_INTERNAL_pathDirections
function pathDirections = fcn_INTERNAL_pathDirections(referencePath, stations)
% The unit vector [east north] of the piece of road at each station
pieceVectors = diff(referencePath(:,1:2), 1, 1);
pieceLengths = sqrt(sum(pieceVectors.^2, 2));
pieceStarts = [0; cumsum(pieceLengths(1:end-1))];
pieces = ones(numel(stations), 1);
if numel(pieceStarts) > 1
	pieces = discretize(max(stations, 0), [pieceStarts; Inf]);
end
pathDirections = pieceVectors(pieces,:)./pieceLengths(pieces);
end % Ends fcn_INTERNAL_pathDirections

%% fcn_INTERNAL_fieldOrDefault
function value = fcn_INTERNAL_fieldOrDefault(thisStruct, fieldName, defaultValue)
% A field's value, or the default when it is missing or empty
value = defaultValue;
if isfield(thisStruct, fieldName) && ~isempty(thisStruct.(fieldName))
	value = thisStruct.(fieldName);
end
end % Ends fcn_INTERNAL_fieldOrDefault

%% fcn_INTERNAL_plotBoxes
function fcn_INTERNAL_plotBoxes(axesHandle, referencePath, regions, tirePositionsXY)
% Draws each friction box as its outline in XY, following the path. Edges at
% -Inf/Inf are drawn at the path's ends, or a little past the points.
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));
transverseReach = 10;
if ~isempty(tirePositionsXY)
	stPoints = fcn_Path_convertXY2St(referencePath, tirePositionsXY, [], -1);
	transverseReach = max(transverseReach, max(abs(real(stPoints(:,2)))) + 2);
end
% Each box filled in its own friction's color (fcn_VD_roadFrictionColormap)
[~, boxColors] = fcn_VD_roadFrictionColormap(FrictionValues=regions(:,5), FigNum=-1);
for ith_box = 1:size(regions,1)
	box = regions(ith_box,:);
	box(1) = max(box(1), 0);
	box(2) = min(box(2), pathLength);
	box(3) = max(box(3), -transverseReach);
	box(4) = min(box(4), transverseReach);
	if box(2) <= box(1), continue, end
	stations = linspace(box(1), box(2), 50)';
	outlineSt = [stations box(3)*ones(50,1); flipud(stations) box(4)*ones(50,1)];
	outlineXY = fcn_Path_convertSt2XY(referencePath, outlineSt, [], -1);
	fill(axesHandle, real(outlineXY(:,1)), real(outlineXY(:,2)), boxColors(ith_box,:), ...
		'FaceAlpha', 0.7, 'EdgeColor', 'k', 'DisplayName', sprintf('box %d, \\mu = %.2f', ith_box, box(5)));
end
end % Ends fcn_INTERNAL_plotBoxes

%% fcn_INTERNAL_plotGrid
function fcn_INTERNAL_plotGrid(axesHandle, referencePath, frictionLayer)
% Draws the friction grid as a colored sheet that bends with the road: each
% grid point [s t] is moved to XY, then the sheet is drawn flat (z = 0)
gridStations = frictionLayer.Stations(:)';
gridTransverse = frictionLayer.Transverse(:)';
frictionValues = frictionLayer.Mu;
shadingMethod = 'interp';
if isfield(frictionLayer,'Method') && strcmpi(frictionLayer.Method,'nearest')
	% Each grid value owns the cell around it, out to halfway to its
	% neighbors, as the lookup does: draw cells with those edges, each in its
	% own value's color (flat shading colors a cell by its first corner)
	shadingMethod = 'flat';
	gridStations = [gridStations(1), (gridStations(1:end-1)+gridStations(2:end))/2, gridStations(end)];
	gridTransverse = [gridTransverse(1), (gridTransverse(1:end-1)+gridTransverse(2:end))/2, gridTransverse(end)];
	frictionValues = frictionValues([1:end end], [1:end end]);
end
[stationMesh, transverseMesh] = meshgrid(gridStations, gridTransverse);
gridXY = fcn_Path_convertSt2XY(referencePath, [stationMesh(:) transverseMesh(:)], [], -1);
gridX = reshape(real(gridXY(:,1)), size(stationMesh));
gridY = reshape(real(gridXY(:,2)), size(stationMesh));
surface(axesHandle, gridX, gridY, zeros(size(gridX)), frictionValues, ...
	'EdgeColor', 'none', 'FaceColor', shadingMethod, 'FaceAlpha', 0.8, 'DisplayName', 'friction grid');
end % Ends fcn_INTERNAL_plotGrid
