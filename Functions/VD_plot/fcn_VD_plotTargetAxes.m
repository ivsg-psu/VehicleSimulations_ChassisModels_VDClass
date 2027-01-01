function axesHandle = fcn_VD_plotTargetAxes(figNum, figureName, flagClearFigure)
%% fcn_VD_plotTargetAxes
% Finds the axes a fcn_VD_plot... function should draw into, so that every
% plot function in the family can draw either into its own figure (as
% always) or into one tile of a bigger "story" figure (W051).
%
% The plot functions take a last input, figNum. It may now be:
%   * an axes handle: the plot is drawn into that axes, with hold on;
%     nothing else in its figure is touched (no clearing, no renaming).
%     This is how a demo puts several plots in one tiled figure.
%   * a figure number: that figure is used, as before. If
%     flagClearFigure is true the figure is cleared and given new axes
%     (the newer functions did this); if false, the plot is added to the
%     figure's current axes (the older functions did this, so several
%     calls can draw on top of each other).
%   * empty: a new figure, with new axes.
%
% FORMAT:
%
%      axesHandle = fcn_VD_plotTargetAxes(figNum, figureName, flagClearFigure)
%
% INPUTS:
%
%      figNum: an axes handle, a figure number, or [] (see above).
%
%      figureName: the name the figure gets (not used for an axes handle).
%
%      flagClearFigure: true to clear a numbered figure first, false to
%      add to its current axes.
%
% OUTPUTS:
%
%      axesHandle: the axes to draw into, with hold on. It is also made
%      the current axes (without showing a hidden figure).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % Two plots side by side in one figure
%      tiles = tiledlayout(figure(1), 1, 2);
%      fcn_VD_plotTimeYawRate((0:0.1:1)', sin(0:0.1:1)', nexttile(tiles));
%      fcn_VD_plotTimeYaw((0:0.1:1)', cos(0:0.1:1)', nexttile(tiles));
%
%     See the script: script_test_fcn_VD_plotTargetAxes
%     for a full test suite.
%
% This function was written on 2026_12_08 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTargetAxes
%   % * First write (VDClass W051): one place for the plot family's choice
%   %   of figure or axes
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTargetAxes
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu
% - (none)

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
% The inputs are not checked here

%% Main code
if ~isempty(figNum) && isscalar(figNum) && isgraphics(figNum, 'axes')
	% Draw into the given axes only
	axesHandle = figNum;
elseif isempty(figNum)
	figHandle = figure;
	set(figHandle, 'Name', figureName);
	axesHandle = axes(figHandle);
else
	figHandle = figure(figNum);
	set(figHandle, 'Name', figureName);
	if flagClearFigure
		clf(figHandle);
		axesHandle = axes(figHandle);
	else
		axesHandle = get(figHandle, 'CurrentAxes');
		if isempty(axesHandle)
			axesHandle = axes(figHandle);
		end
	end
end
hold(axesHandle, 'on');

% Make it the current axes too, so older plot code that draws into "the
% current axes" (plot, xlabel with no handle) lands here. Done through
% groot, not figure(), which would make a hidden figure visible.
figHandle = ancestor(axesHandle, 'figure');
set(groot, 'CurrentFigure', figHandle);
set(figHandle, 'CurrentAxes', axesHandle);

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
% Nothing more is plotted here

end % Ends main function
