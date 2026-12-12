function figHandle = fcn_VD_demoFigure(figureName, options)
%% fcn_VD_demoFigure
% Opens, or clears, the named window a demo draws in, without moving a
% window the user has arranged. The menu's demos all draw in figure 1, so
% that window may be new, left by the same demo, or left by another demo:
%
%   new window         : given WindowSize, in the middle of the screen
%   same demo, again   : keeps its place and size (D137)
%   left by another    : keeps its top left corner, and is given WindowSize,
%     demo               since that demo may have needed a smaller window
%   docked             : stays docked, as it is
%
% FORMAT:
%
%      figHandle = fcn_VD_demoFigure(figureName, (WindowSize=...), (FigNum=...))
%
% INPUTS:
%
%      figureName: the name on the window, text (for example "Workflow 3a").
%      It is also how the demo's own window is recognized the next time.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      WindowSize: [] (default: the size is left as it is) or 1 x 2
%      [width height] in pixels. On a small screen the window is made
%      smaller, to fit.
%
%      FigNum: the figure's number. Default 1, the figure the menu's demos
%      share.
%
% OUTPUTS:
%
%      figHandle: the figure, cleared, with a white background.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      figDemo = fcn_VD_demoFigure("My demo", WindowSize=[1400 900]);
%
%     See the script: script_test_fcn_VD_demoFigure
%     for a full test suite.
%
% This function was written on 2026_12_12 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoFigure
%   % * First write (W106): three demos set their window's size and place at
%   %   every run, so the window jumped when a demo was run again (Sean,
%   %   2026-12-12 3:38 AM)

% TO-DO:
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu
% - (none)

arguments
	figureName
	options.WindowSize = []
	options.FigNum = 1
end

%% Debugging and Input checks
% (There is no fast mode: the figure is what this function is for.)
flag_do_debug = 0;
flag_check_inputs = 1;
MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
	flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
	flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

if flag_check_inputs
	if ~(ischar(figureName) || isstring(figureName)) || strlength(string(figureName)) == 0
		error('fcn_VD_demoFigure:figureName', 'figureName must be text, and not empty.');
	end
	if ~isempty(options.WindowSize) && (~isnumeric(options.WindowSize) || numel(options.WindowSize) ~= 2 || any(options.WindowSize <= 0))
		error('fcn_VD_demoFigure:windowSize', 'WindowSize must be [width height] in pixels, or [].');
	end
	if ~isnumeric(options.FigNum) || ~isscalar(options.FigNum) || options.FigNum < 1
		error('fcn_VD_demoFigure:figNum', 'FigNum must be a figure number, 1 or more.');
	end
end

%% Main code starts here
openFigure = findall(groot, 'Type', 'figure', 'Number', options.FigNum);
wasOpen = ~isempty(openFigure);
isThisDemos = wasOpen && strcmp(get(openFigure(1), 'Name'), figureName);

figHandle = figure(options.FigNum);
clf(figHandle);
set(figHandle, 'Name', char(figureName), 'NumberTitle', 'off', 'Color', 'w');

isDocked = strcmp(get(figHandle, 'WindowStyle'), 'docked');   % setting a place would undock it
if ~isempty(options.WindowSize) && ~isThisDemos && ~isDocked
	screenSize = get(groot, 'ScreenSize');
	% (80 and 140 pixels leave room for the window's frame and the taskbar)
	windowSize = min(reshape(options.WindowSize, 1, 2), max(screenSize(3:4) - [80 140], [400 300]));
	if wasOpen
		placeNow = get(figHandle, 'Position');
		topEdge = placeNow(2) + placeNow(4);
		set(figHandle, 'Position', [placeNow(1) topEdge-windowSize(2) windowSize]);
		movegui(figHandle, 'onscreen');
	else
		set(figHandle, 'Position', [max(screenSize(1:2) + (screenSize(3:4) - windowSize)/2, 1) windowSize]);
	end
end

%% Plot the results (for debugging)?
% (This function's purpose is the figure; there is nothing more to draw.)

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
