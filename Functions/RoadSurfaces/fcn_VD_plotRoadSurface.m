function [axesHandles, trackProfiles] = fcn_VD_plotRoadSurface(roadSurface, options)
%% fcn_VD_plotRoadSurface
% Draws a road, so that its shape and its friction can be checked before a
% car drives on it. One figure, four views of the same stretch:
%
%      top left      the surface in 3D, with its heights stretched so that
%                    they can be seen (the title says how many times)
%      top right     the heights from above, as colors
%      bottom left   the height along each wheel track
%      bottom right  the friction from above, in the road colors of
%                    fcn_VD_roadFrictionColormap
%
% Everything is drawn over station (along the road) and transverse position
% (positive to the left; README C9), so a curved road is drawn straight. All
% values come from fcn_VD_roadSurface, so the picture shows what a tire gets.
%
% FORMAT:
%
%      [axesHandles, trackProfiles] = fcn_VD_plotRoadSurface(roadSurface, ...
%          (StationRange=...), (TransverseRange=...), (TrackPositions=...), ...
%          (HeightStretch=...), (AxesHandles=...), (FigNum=...))
%
% INPUTS:
%
%      roadSurface: the road's structure (see fcn_VD_roadSurface), for
%      example from fcn_VD_fillStandardRoadSurface.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      StationRange: [first last] station to draw, m. Default []: the whole
%      road, but at most its first 200 m.
%
%      TransverseRange: [rightmost leftmost] position to draw, m. Default
%      []: the height grid's width; without one, from -12 to 8.
%
%      TrackPositions: 1 x K, the transverse positions of the wheel tracks,
%      m. Default [0.8 -0.8]: a car 1.6 m wide on the centerline.
%
%      HeightStretch: how many times too tall the 3D view is. Default []:
%      1, 2, 5 or 10, whichever shows the heights well.
%
%      AxesHandles: 1 x 4, empty axes to draw the four views in, in the
%      order above, instead of a figure of their own (for a demo's panel).
%      Default []. Leave room on the right of the second and the fourth for
%      their color bars, and below the third for its legend.
%
%      FigNum: the figure to draw in. Default []: a new figure. -1 draws
%      nothing and only gives trackProfiles.
%
% OUTPUTS:
%
%      axesHandles: 1 x 4, the views in the order above; empty with
%      FigNum=-1.
%
%      trackProfiles: a structure with Stations (N x 1, m) and Heights and
%      Frictions (N x K), along the K tracks.
%
% DEPENDENCIES:
%
%      fcn_VD_roadSurface
%      fcn_VD_roadFrictionColormap
%
% EXAMPLES:
%
%      roadSurface = fcn_VD_fillStandardRoadSurface('pothole');
%      fcn_VD_plotRoadSurface(roadSurface, StationRange=[85 95], TrackPositions=[-4.7 -6.3], FigNum=1);
%
%     See the script: script_test_fcn_VD_plotRoadSurface
%     for a full test suite.
%
% This function was written on 2026_12_28 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotRoadSurface
%   % * First write (W190)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadSurface
	options.StationRange = []
	options.TransverseRange = []
	options.TrackPositions = [0.8 -0.8]
	options.HeightStretch = []
	options.AxesHandles = []
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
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
	fcn_VD_roadSurface(roadSurface, zeros(0,2));     % checks the road's structure
	isRange = @(range) isempty(range) || (isnumeric(range) && numel(range) == 2 && all(isfinite(range)) && range(2) > range(1));
	if ~isRange(options.StationRange) || ~isRange(options.TransverseRange)
		error('fcn_VD_plotRoadSurface:range', 'StationRange and TransverseRange must each be [] or two finite numbers of meters, the smaller first.');
	end
	if ~isnumeric(options.TrackPositions) || ~isvector(options.TrackPositions) || ~all(isfinite(options.TrackPositions))
		error('fcn_VD_plotRoadSurface:trackPositions', 'TrackPositions must be one or more finite numbers of meters.');
	end
	if ~isempty(options.HeightStretch) && ~(isnumeric(options.HeightStretch) && isscalar(options.HeightStretch) && isfinite(options.HeightStretch) && options.HeightStretch > 0)
		error('fcn_VD_plotRoadSurface:heightStretch', 'HeightStretch must be [] or one number, more than 0.');
	end
	if ~isempty(options.AxesHandles) && ~(numel(options.AxesHandles) == 4 && all(isgraphics(options.AxesHandles, 'axes')))
		error('fcn_VD_plotRoadSurface:axesHandles', 'AxesHandles must be [] or four axes.');
	end
	if ~isempty(figNum) && ~(isnumeric(figNum) && isscalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_plotRoadSurface:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (no drawing).');
	end
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed;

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
flagHeightGrid = strcmpi(roadSurface.Type, 'stGrid');
trackPositions = reshape(options.TrackPositions, 1, []);

% The stretch to draw
stationRange = options.StationRange;
if isempty(stationRange)
	if flagHeightGrid
		stationRange = [roadSurface.Stations(1), min(roadSurface.Stations(end), roadSurface.Stations(1) + 200)];
	elseif isfield(roadSurface, 'ReferencePath') && ~isempty(roadSurface.ReferencePath)
		stationRange = [0, min(200, sum(sqrt(sum(diff(roadSurface.ReferencePath).^2, 2))))];
	else
		stationRange = [0 200];
	end
end
transverseRange = options.TransverseRange;
if isempty(transverseRange)
	transverseRange = [-12 8];
	if flagHeightGrid
		transverseRange = [roadSurface.Transverse(1), roadSurface.Transverse(end)];
	end
end

% The places to read the road at: evenly spaced, and also at the grid's own
% lines, so that no narrow edge is missed
stationLines = [];
transverseLines = [];
if flagHeightGrid
	stationLines = roadSurface.Stations;
	transverseLines = roadSurface.Transverse;
end
drawStations = fcn_INTERNAL_drawLines(stationRange, 300, stationLines);
drawTransverse = fcn_INTERNAL_drawLines(transverseRange, 120, transverseLines);

% The height and the friction along each track
trackProfiles.Stations = drawStations';
numStations = numel(drawStations);
trackProfiles.Heights = zeros(numStations, numel(trackPositions));
trackProfiles.Frictions = zeros(numStations, numel(trackPositions));
for ith_track = 1:numel(trackPositions)
	[trackProfiles.Heights(:,ith_track), ~, trackProfiles.Frictions(:,ith_track)] = fcn_VD_roadSurface(roadSurface, ...
		[drawStations', trackPositions(ith_track)*ones(numStations,1)], InputCoordinates="ST", FigNum=-1);
end
axesHandles = [];

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
	[stationMesh, transverseMesh] = meshgrid(drawStations, drawTransverse);
	[heights, ~, frictions] = fcn_VD_roadSurface(roadSurface, [stationMesh(:) transverseMesh(:)], InputCoordinates="ST", FigNum=-1);
	heights = reshape(heights, size(stationMesh));
	frictions = reshape(frictions, size(stationMesh));
	lowestHeight = min(heights(:));
	highestHeight = max(heights(:));
	heightRange = highestHeight - lowestHeight;

	% A long stretch is shortened, so that the road is not a thread
	roadWidth = diff(transverseRange);
	lengthSqueeze = max(1, diff(stationRange)/(2.5*roadWidth));
	heightStretch = options.HeightStretch;
	if isempty(heightStretch)
		heightStretch = 1;
		if heightRange > 0
			% (at most 10, so that a speed bump does not look like a wall)
			niceNumbers = [1 2 5 10];
			[~, nearest] = min(abs(log(niceNumbers*heightRange/(0.1*roadWidth))));
			heightStretch = niceNumbers(nearest);
		end
	end

	if ~isempty(options.AxesHandles)
		axesHandles = reshape(options.AxesHandles, 1, 4);
	else
		if isempty(figNum)
			figHandle = figure;
		else
			figHandle = figure(figNum);
		end
		clf(figHandle);
		tiles = tiledlayout(figHandle, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
		if isfield(roadSurface, 'Name')
			title(tiles, sprintf('Road "%s"', roadSurface.Name), 'Interpreter', 'none');
		end
		axesHandles = [nexttile(tiles, 1) nexttile(tiles, 2) nexttile(tiles, 3) nexttile(tiles, 4)];
	end
	trackColors = lines(numel(trackPositions));
	trackNames = compose("transverse %+.1f m", trackPositions);

	% 1. In 3D. The tracks are drawn just above the ground
	surfaceAxes = axesHandles(1);
	hold(surfaceAxes, 'on');
	surf(surfaceAxes, drawStations, drawTransverse, heights, 'EdgeColor', 'none', 'FaceColor', [0.75 0.75 0.75], ...
		'FaceLighting', 'gouraud', 'AmbientStrength', 0.35, 'DiffuseStrength', 0.8, 'SpecularStrength', 0);
	for ith_track = 1:numel(trackPositions)
		plot3(surfaceAxes, drawStations, trackPositions(ith_track)*ones(1,numStations), ...
			trackProfiles.Heights(:,ith_track)' + 0.01*roadWidth/heightStretch, '-', 'Color', trackColors(ith_track,:), 'LineWidth', 2);
	end
	daspect(surfaceAxes, [lengthSqueeze 1 1/heightStretch]);
	view(surfaceAxes, -30, 35);
	light(surfaceAxes, 'Position', [-1 0.3 1.5]);
	grid(surfaceAxes, 'on');
	xlim(surfaceAxes, stationRange);
	ylim(surfaceAxes, transverseRange);
	if heightRange > 0
		zlim(surfaceAxes, [lowestHeight, highestHeight + 0.02*roadWidth/heightStretch]);
		% Low shapes have no room for two labels: the other views give their heights
		zticks(surfaceAxes, [lowestHeight highestHeight]);
		zticklabels(surfaceAxes, compose("%.3g", 100*[lowestHeight highestHeight] + 0));   % (+ 0: no "-0")
		if heightRange*heightStretch < 0.12*roadWidth
			zticks(surfaceAxes, []);
		end
	end
	xlabel(surfaceAxes, 'Station [m]');
	ylabel(surfaceAxes, 'Transv. [m]');
	if ~isempty(zticks(surfaceAxes))
		zlabel(surfaceAxes, '[cm]');
	end
	if heightStretch == 1
		title(surfaceAxes, 'Heights drawn to scale');
	else
		title(surfaceAxes, sprintf('Heights drawn %g times too tall', heightStretch));
	end

	% 2. The heights from above
	heightAxes = axesHandles(2);
	fcn_INTERNAL_drawFromAbove(heightAxes, drawStations, drawTransverse, 100*heights, trackPositions, trackColors);
	colormap(heightAxes, parula);
	if heightRange == 0
		clim(heightAxes, 100*lowestHeight + [-1 1]);
	end
	colorbarHandle = colorbar(heightAxes);
	colorbarHandle.Label.String = 'height [cm]';
	title(heightAxes, 'Height from above');

	% 3. The height along each track
	trackAxes = axesHandles(3);
	hold(trackAxes, 'on');
	grid(trackAxes, 'on');
	for ith_track = 1:numel(trackPositions)
		% Where tracks lie on top of each other, the first shows as a wide
		% line under the next
		plot(trackAxes, drawStations, 100*trackProfiles.Heights(:,ith_track), '-', 'Color', trackColors(ith_track,:), ...
			'LineWidth', max(1.5, 1.5 + 2*(numel(trackPositions) - ith_track)), 'DisplayName', trackNames(ith_track));
	end
	xlim(trackAxes, stationRange);
	lowestOnTracks = 100*min(trackProfiles.Heights(:));
	highestOnTracks = 100*max(trackProfiles.Heights(:));
	ylim(trackAxes, [lowestOnTracks highestOnTracks] + max(0.08*(highestOnTracks - lowestOnTracks), 0.1)*[-1 1]);   % room above and below
	xlabel(trackAxes, 'Station [m]');
	ylabel(trackAxes, 'Height [cm]');
	title(trackAxes, 'Height along the wheel tracks');
	legend(trackAxes, 'Location', 'southoutside', 'Orientation', 'horizontal');

	% 4. The friction from above
	frictionAxes = axesHandles(4);
	fcn_INTERNAL_drawFromAbove(frictionAxes, drawStations, drawTransverse, frictions, trackPositions, trackColors);
	colormap(frictionAxes, fcn_VD_roadFrictionColormap(FigNum=-1));
	clim(frictionAxes, [0 1]);
	colorbarHandle = colorbar(frictionAxes);
	colorbarHandle.Label.String = 'Friction coefficient';
	title(frictionAxes, 'Friction from above');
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

%% fcn_INTERNAL_drawLines
function drawLines = fcn_INTERNAL_drawLines(range, numEven, gridLines)
% Evenly spaced places over a range, and the grid's own lines within it. Of
% a grid finer than 4 times the even spacing, only the even places are used
insideLines = reshape(gridLines(gridLines > range(1) & gridLines < range(2)), 1, []);
if numel(insideLines) > 4*numEven
	insideLines = [];
end
drawLines = unique([linspace(range(1), range(2), numEven), insideLines]);
end % Ends fcn_INTERNAL_drawLines

%% fcn_INTERNAL_drawFromAbove
function fcn_INTERNAL_drawFromAbove(axesHandle, stations, transverse, values, trackPositions, trackColors)
% Colors over station and transverse position, with the wheel tracks
hold(axesHandle, 'on');
surface(axesHandle, stations, transverse, zeros(size(values)), values, 'EdgeColor', 'none', 'FaceColor', 'flat');
for ith_track = 1:numel(trackPositions)
	plot(axesHandle, stations([1 end]), trackPositions(ith_track)*[1 1], '-', 'Color', trackColors(ith_track,:), 'LineWidth', 1.5);
end
xlim(axesHandle, stations([1 end]));
ylim(axesHandle, transverse([1 end]));
xlabel(axesHandle, 'Station [m]');
ylabel(axesHandle, 'Transverse [m]');
end % Ends fcn_INTERNAL_drawFromAbove
