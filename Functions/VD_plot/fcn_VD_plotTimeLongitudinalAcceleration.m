function hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, longitudinalAcceleration, varargin)
%% fcn_VD_plotTimeLongitudinalAcceleration
%   fcn_VD_plotTimeLongitudinalAcceleration plots the longitudinal
%   acceleration versus time
%
% FORMAT:
%
%       hPlots = fcn_VD_plotTimeLongitudinalAcceleration(time, longitudinalAcceleration, (figNum))
%
% INPUTS:
%
%     time: an Nx1 vector of times [sec]
%
%     longitudinalAcceleration: an Nx1 vector of the longitudinal
%     acceleration [m/s^2]
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number, or an axes handle (a tile or subplot), to plot into. -1 skips input checks and
%     plotting (fast mode). If left out or empty, a new figure is made.
%
% OUTPUTS:
%
%     hPlots: the handle of the plotted line (empty in fast mode)
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_plotTimeLongitudinalAcceleration
%     for a full test suite.
%
% This function was written on 2021_07_03 by Satya Prasad and is maintained
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - Wrote the code originally (now fcn_VD_plotTimeLongitudinalAcceleration_OLD)
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeLongitudinalAcceleration
%   % * Rewritten in the form of its sibling fcn_VD_plotTimeLateralVelocity
%   %   (same inputs and output), because the st5dof/dt7dof scripts call it
%   %   and only the _OLD copy existed (W035). Plot calls name their axes.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeLongitudinalAcceleration
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - figNum may also be an axes handle: the plot then goes into that axes
%   (a tile or subplot), other axes are left alone (W051, through
%   fcn_VD_plotTargetAxes). Calls with a figure number work as before.

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Retire fcn_VD_plotTimeLongitudinalAcceleration_OLD once Sean has reviewed this.

%% Debugging and Input checks
MAX_NARGIN = 3; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
	flag_do_debug = 0;
	flag_check_inputs = 0;
	flag_max_speed = 1;
else
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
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
if 0==flag_max_speed && flag_check_inputs
	narginchk(2,MAX_NARGIN);
	fcn_DebugTools_checkInputsToFunctions(time, '1column_of_numbers',[1 2]);
	Ndata = size(time,1);
	fcn_DebugTools_checkInputsToFunctions(longitudinalAcceleration, '1column_of_numbers',[Ndata Ndata]);
end

% Which figure? A plotting function always plots, except in fast mode
flag_do_plots = ~flag_max_speed;
figNum = [];
if 3 <= nargin && ~flag_max_speed
	figNum = varargin{1};
end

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
hPlots = [];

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
	hPlots = fcn_INTERNAL_plotOneSignal(time, longitudinalAcceleration, figNum, ...
		'fcn_VD_plotTimeLongitudinalAcceleration', 'Longitudinal acceleration', ...
		'Longitudinal Acceleration $[m/s^2]$');
end

if flag_do_debug
	fprintf(1, 'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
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

%% fcn_INTERNAL_plotOneSignal
% Plots one signal versus time, with the family's labels and axis limits
function hPlots = fcn_INTERNAL_plotOneSignal(time, signal, figNum, figName, displayName, yLabelString)
% A given axes, or figure figNum cleared, or a new figure (W051)
axesHandle = fcn_VD_plotTargetAxes(figNum, figName, true);

hPlots = plot(axesHandle, time, signal, '-', 'Linewidth', 1, 'DisplayName', displayName);

maxValue = max(signal, [], 'all');
minValue = min(signal, [], 'all');
offset = 0.1*(maxValue - minValue);
if 0 == offset
	offset = 0.5;
end

grid(axesHandle, 'on');
legend(axesHandle, 'Interpreter','latex','Fontsize',13, 'NumColumns',1,'Location','best');
set(axesHandle, 'Fontsize', 13);
xlabel(axesHandle, 'Time $[s]$','Interpreter','latex','Fontsize',18);
ylabel(axesHandle, yLabelString,'Interpreter','latex','Fontsize',18);
ylim(axesHandle, [minValue-offset maxValue+offset]);
if time(end) > time(1)
	xlim(axesHandle, [time(1) time(end)]);
end
end % Ends fcn_INTERNAL_plotOneSignal
