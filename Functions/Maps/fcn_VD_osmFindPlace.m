function [placeLatLon, placeName, placeIndex] = fcn_VD_osmFindPlace(osmData, placeName, options)
%% fcn_VD_osmFindPlace
% Finds a place by its name in map data read by fcn_VD_osmRead, and gives
% its latitude and longitude: the point itself, or the middle of a
% building's outline. Upper and lower case do not matter. If no name
% matches exactly, a name that CONTAINS the words given is used, as long
% as only one place's name does ("Creamery" finds "Berkey Creamery");
% if several do, the error lists them so the right one can be chosen.
%
% FORMAT:
%
%      [placeLatLon, placeName, placeIndex] = fcn_VD_osmFindPlace( ...
%          osmData, placeName, (FigNum=...))
%
% INPUTS:
%
%      osmData: the structure from fcn_VD_osmRead.
%
%      placeName: the name to look for, text (for example "Reber
%      Building").
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the named places, with the one found
%      marked (longitude across, latitude up). If -1, skips input checks
%      and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      placeLatLon: 1 x 2 [latitude longitude], degrees.
%
%      placeName: the name as the map spells it (string).
%
%      placeIndex: its row in osmData.Places.
%
% DEPENDENCIES:
%
%      (none; osmData comes from fcn_VD_osmRead)
%
% EXAMPLES:
%
%      osmData = fcn_VD_osmRead(fullfile('Data','OSM_PennStateUniversityPark', ...
%          'OSM_PennStateUniversityPark_2026_12_11.osm'));
%      reberLatLon = fcn_VD_osmFindPlace(osmData, "Reber Building");
%      [creameryLatLon, fullName] = fcn_VD_osmFindPlace(osmData, "creamery");
%
%     See the script: script_test_fcn_VD_osmFindPlace
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmFindPlace
%   % * First write (W096): from the prototype's exact-name search, now
%   %   any case, and a unique part of a name.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_osmFindPlace
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - Street addresses (addr:street, addr:housenumber) if students need them.

arguments
	osmData
	placeName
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
	if ~isstruct(osmData) || ~isfield(osmData, 'Places')
		error('fcn_VD_osmFindPlace:osmData', 'osmData must be the structure from fcn_VD_osmRead (with Places).');
	end
	if ~(ischar(placeName) || (isstring(placeName) && isscalar(placeName))) || strlength(strtrim(string(placeName))) == 0
		error('fcn_VD_osmFindPlace:placeName', 'placeName must be one piece of text.');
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
wanted = lower(strtrim(string(placeName)));
allNames = lower([osmData.Places.Name]');
placeIndex = find(allNames == wanted, 1);
if isempty(placeIndex)
	partMatches = find(contains(allNames, wanted));
	distinctNames = unique([osmData.Places(partMatches).Name], 'stable');
	if isempty(partMatches)
		error('fcn_VD_osmFindPlace:notFound', 'No place in the map data is named "%s".', placeName);
	elseif numel(distinctNames) > 1
		error('fcn_VD_osmFindPlace:ambiguous', 'Several places match "%s": %s. Give the full name.', ...
			placeName, strjoin(distinctNames(1:min(10,end)), '; '));
	end
	placeIndex = partMatches(1);
end
placeLatLon = osmData.Places(placeIndex).LatLon;
placeName = osmData.Places(placeIndex).Name;

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	allLatLon = vertcat(osmData.Places.LatLon);
	plot(axesHandle, allLatLon(:,2), allLatLon(:,1), '.', 'Color', [0.6 0.6 0.6]);
	plot(axesHandle, placeLatLon(2), placeLatLon(1), 'p', 'MarkerSize', 18, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
	text(axesHandle, placeLatLon(2), placeLatLon(1), "  " + placeName, 'FontWeight', 'bold');
	daspect(axesHandle, [1 cosd(placeLatLon(1)) 1]);
	xlabel(axesHandle, 'Longitude (deg)');
	ylabel(axesHandle, 'Latitude (deg)');
	title(axesHandle, sprintf('fcn\\_VD\\_osmFindPlace: %s (grey: every named place)', placeName));
	subtitle(axesHandle, 'Map data (c) OpenStreetMap contributors (ODbL)');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
