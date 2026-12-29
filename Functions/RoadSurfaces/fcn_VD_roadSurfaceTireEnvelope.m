function envelopeSurface = fcn_VD_roadSurfaceTireEnvelope(roadSurface, tireRadius, options)
%% fcn_VD_roadSurfaceTireEnvelope
% Rolls a tire-sized circle over a road once, and gives the road that its
% lowest point follows, as a new grid of heights.
%
% A round tire cannot follow a sharp edge: it meets a curb before its center
% does and bridges a narrow hole. A model with one contact point, straight
% below the wheel's center, feels every edge at full height and gives much
% too large a tire force there. On the rolled road the same simple model is
% close to a round tire (Q420 A, D337): at 20 m/s on square 5 cm edges its
% normal force is off by 4 to 11 percent instead of 68 to 98.
%
%      envelope(s) = the largest, over x from -R to R, of
%                    height(s + x) + sqrt(R^2 - x^2) - R
%
% The circle is rolled along the road only, separately on each transverse
% grid line, and it is rigid. The friction layer is not changed. On a steady
% slope the rolled road lies parallel to the road, higher by R/cos(angle) - R
% (0.2 mm on 2 deg), as the center of a real wheel does.
%
% One rolled road belongs to one tire radius: roll the original again for a
% tire of another size.
%
% FORMAT:
%
%      envelopeSurface = fcn_VD_roadSurfaceTireEnvelope(roadSurface, tireRadius, ...
%          (LineSpacing=...), (HeightTolerance=...), (FigNum=...))
%
% INPUTS:
%
%      roadSurface: a road as fcn_VD_roadSurface reads it. Ground of Type
%      'flat' comes back unchanged.
%
%      tireRadius: the circle's radius R, m.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      LineSpacing: how finely the arcs near each edge are first cut, m.
%      Default 0.001.
%
%      HeightTolerance: grid lines are left out again where the heights
%      between their neighbors stay within this of a straight line, m.
%      Default 1E-4: 0.1 mm, which is 20 N in a tire of 200 kN/m. A smaller
%      value gives many more lines on rough ground, and slower lookups.
%
%      FigNum: [] (default) plots nothing. A number plots the road and the
%      rolled road, along the transverse line with the largest change, in
%      that figure. -1 is fast mode: input checks are skipped and nothing is
%      plotted.
%
% OUTPUTS:
%
%      envelopeSurface: the same structure with new Stations and Heights, and
%      EnvelopeRadius, the tire radius it was made for. It covers the same
%      stations as the road.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % A pothole, as a tire of 0.3 m radius feels it
%      road = fcn_VD_fillStandardRoadSurface('pothole');
%      rolledRoad = fcn_VD_roadSurfaceTireEnvelope(road, 0.3, FigNum=1);
%
%     See the script: script_test_fcn_VD_roadSurfaceTireEnvelope
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurfaceTireEnvelope
%   % * First write (W190, D337)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadSurface
	tireRadius
	options.LineSpacing = 0.001
	options.HeightTolerance = 1E-4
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
	isPositive = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value > 0;
	if ~isPositive(tireRadius)
		error('fcn_VD_roadSurfaceTireEnvelope:tireRadius', 'tireRadius must be one number of meters, more than 0.');
	end
	if ~isPositive(options.LineSpacing) || options.LineSpacing > tireRadius/10
		error('fcn_VD_roadSurfaceTireEnvelope:lineSpacing', 'LineSpacing must be one number of meters, more than 0 and at most a tenth of tireRadius.');
	end
	if ~isPositive(options.HeightTolerance)
		error('fcn_VD_roadSurfaceTireEnvelope:heightTolerance', 'HeightTolerance must be one number of meters, more than 0.');
	end
	if ~isstruct(roadSurface) || ~isscalar(roadSurface) || ~isfield(roadSurface, 'Type')
		error('fcn_VD_roadSurfaceTireEnvelope:roadSurface', 'roadSurface must be one structure with a Type (see fcn_VD_roadSurface).');
	end
	if isfield(roadSurface, 'EnvelopeRadius')
		error('fcn_VD_roadSurfaceTireEnvelope:alreadyRolled', 'This road was rolled over already; roll the original road instead.');
	end
	% The road checks its own grid
	fcn_VD_roadSurface(roadSurface, [0 0], InputCoordinates="ST");
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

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
envelopeSurface = roadSurface;
envelopeSurface.EnvelopeRadius = tireRadius;
flagIsGrid = strcmpi(roadSurface.Type, 'stGrid');
if flagIsGrid
	% The road, going on level for one radius past each end, as
	% fcn_VD_roadSurface reads it
	roadStations = [roadSurface.Stations(1) - tireRadius, roadSurface.Stations(:)', roadSurface.Stations(end) + tireRadius];
	roadHeights = roadSurface.Heights(:, [1 1:end end]);

	% Where the envelope can bend: within one radius of a grid line.
	% Elsewhere it is straight, so no lines are needed
	offsets = -tireRadius:options.LineSpacing:tireRadius;
	fineStations = roadSurface.Stations(:)' + offsets';
	fineStations = uniquetol([fineStations(:); roadSurface.Stations(:); roadSurface.Stations(:) + tireRadius; roadSurface.Stations(:) - tireRadius], ...
		options.LineSpacing/10, 'DataScale', 1)';
	fineStations = fineStations(fineStations > roadSurface.Stations(1) & fineStations < roadSurface.Stations(end));
	fineStations = [roadSurface.Stations(1), fineStations, roadSurface.Stations(end)];

	% The highest the circle must be held, piece of road by piece of road. On a
	% straight piece it rests where the road is square to the spoke, or on the
	% end of the piece that is nearest to that
	heights = -Inf(size(roadHeights,1), numel(fineStations));
	for ith_piece = 1:numel(roadStations)-1
		pieceStart = roadStations(ith_piece);
		pieceEnd = roadStations(ith_piece + 1);
		slopes = (roadHeights(:,ith_piece + 1) - roadHeights(:,ith_piece))/(pieceEnd - pieceStart);
		inReach = find(fineStations >= pieceStart - tireRadius, 1):find(fineStations <= pieceEnd + tireRadius, 1, 'last');
		touchStations = min(max(fineStations(inReach) + tireRadius*slopes./sqrt(1 + slopes.^2), pieceStart), pieceEnd);
		lifts = sqrt(max(0, tireRadius^2 - (touchStations - fineStations(inReach)).^2)) - tireRadius;
		heights(:,inReach) = max(heights(:,inReach), roadHeights(:,ith_piece) + slopes.*(touchStations - pieceStart) + lifts);
	end

	linesToKeep = fcn_INTERNAL_linesToKeep(fineStations, heights, options.HeightTolerance);
	envelopeSurface.Stations = fineStations(linesToKeep);
	envelopeSurface.Heights = heights(:,linesToKeep);
end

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
if flag_do_plots && flagIsGrid
	% The transverse line where rolling changed the road the most
	roadOnNewLines = interp1(roadSurface.Stations(:), roadSurface.Heights', envelopeSurface.Stations(:));
	roadOnNewLines = reshape(roadOnNewLines, numel(envelopeSurface.Stations), [])';
	[~, plotRow] = max(max(abs(envelopeSurface.Heights - roadOnNewLines), [], 2));
	figHandle = figure(figNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	plot(axesHandle, roadSurface.Stations, 100*roadSurface.Heights(plotRow,:), '-', 'LineWidth', 4, 'Color', [0.7 0.7 0.7], 'DisplayName', 'road');
	plot(axesHandle, envelopeSurface.Stations, 100*envelopeSurface.Heights(plotRow,:), '-', 'LineWidth', 1.5, 'Color', [0 0.4470 0.7410], ...
		'DisplayName', sprintf('rolled over by a tire of %g m radius', tireRadius));
	xlabel(axesHandle, 'Station [m]');
	ylabel(axesHandle, 'Height [cm]');
	title(axesHandle, sprintf('Along the line at transverse position %g m', roadSurface.Transverse(plotRow)));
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

%% fcn_INTERNAL_linesToKeep
function isKept = fcn_INTERNAL_linesToKeep(stations, heights, tolerance)
% The fewest-lines grid that a simple search finds: start with the two ends;
% where the heights between two kept lines leave the straight line between
% them by more than the tolerance, keep the worst one and look at both halves
isKept = false(1, numel(stations));
isKept([1 end]) = true;
stretches = [1 numel(stations)];
while ~isempty(stretches)
	first = stretches(end,1);
	last = stretches(end,2);
	stretches(end,:) = [];
	if last - first < 2, continue, end
	between = first+1:last-1;
	fractions = (stations(between) - stations(first))/(stations(last) - stations(first));
	straightHeights = heights(:,first) + fractions.*(heights(:,last) - heights(:,first));
	[largestGap, worst] = max(max(abs(heights(:,between) - straightHeights), [], 1));
	if largestGap > tolerance
		isKept(between(worst)) = true;
		stretches = [stretches; first between(worst); between(worst) last]; %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_linesToKeep
