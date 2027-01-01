function fcn_VD_plotTimeAligningMoment(time, aligningMoments, varargin)
%% fcn_VD_plotTimeAligningMoment
%   fcn_VD_plotTimeAligningMoment plots the tire aligning moment(s) versus
%   time, one line per tire (one column per tire).
%
% FORMAT:
%
%       fcn_VD_plotTimeAligningMoment(time, aligningMoments, (figNum))
%
% INPUTS:
%
%     time: an Nx1 vector of times [sec]
%
%     aligningMoments: an NxM matrix of the aligning moments of M tires
%     [N-m], in the order FL, RL, RR, FR if 4 columns (README C5;
%     before 2026-12-19, FL FR RL RR), or F and R if 2 columns
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number, or an axes handle (a tile or subplot), to plot into. -1 skips input checks (fast
%     mode). If left out or empty, a new figure is made.
%
% OUTPUTS:
%
%     (none)
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_plotTimeAligningMoment
%     for a full test suite.
%
% This function was written on 2021_07_03 by Satya Prasad and is maintained
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - Wrote the code originally (now fcn_VD_plotTimeAligningMoment_OLD)
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeAligningMoment
%   % * Rewritten in the form of its sibling
%   %   fcn_VD_plotTimeLongitudinalTireForce (same inputs, line styles and
%   %   labels), because the st5dof aligning-moment test called it and only
%   %   the _OLD copy existed (W035). Plot calls name their axes.
%   % * Kept positional (time, aligningMoments, (figNum)) like the other
%   %   fcn_VD_plotTime* functions, so the family has one interface.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeAligningMoment
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - figNum may also be an axes handle: the plot then goes into that axes
%   (a tile or subplot), other axes are left alone (W051, through
%   fcn_VD_plotTargetAxes). Calls with a figure number work as before.

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Four columns are read in README C5's order FL, RL, RR, FR (W018,
%   D223; was FL, FR, RL, RR). Each wheel keeps its line: left thick,
%   right thin, front solid, rear dashed.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeAligningMoment
%   % * Solid lines only, told apart by color and width (L037, W147)

% TO-DO:
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu
% - Retire fcn_VD_plotTimeAligningMoment_OLD once Sean has reviewed this.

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
	fcn_DebugTools_checkInputsToFunctions(aligningMoments, '1orMorecolumn_of_numbers',[Ndata Ndata]);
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
Ntires = size(aligningMoments,2);
if 4==Ntires
	% README C5's order FL RL RR FR. All solid, a color each; each
	% line thinner than the one before, so lines on top of each other show
	colorStrings = {'b','m','g','r'};
	lineWidths = [4; 3; 2; 1];
	labelStrings = {'FL','RL','RR','FR'};
elseif 2==Ntires
	colorStrings = {'b','r'};
	lineWidths = [2.4; 2.4];
	labelStrings = {'F','R'};
else
	error('fcn_VD_plotTimeAligningMoment:numberOfTires', ...
		'Plotting is set up for 2 or 4 tires, not %.0f.', Ntires);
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
if flag_do_plots
	% A given axes, or figure figNum cleared, or a new figure (W051)
	axesHandle = fcn_VD_plotTargetAxes(figNum, 'fcn_VD_plotTimeAligningMoment', true);

	for ith_tire = 1:Ntires
		plot(axesHandle, time, aligningMoments(:,ith_tire), colorStrings{ith_tire}, ...
			'Linewidth', lineWidths(ith_tire), 'DisplayName', labelStrings{ith_tire});
	end

	maxValue = max(aligningMoments, [], 'all');
	minValue = min(aligningMoments, [], 'all');
	offset = 0.1*(maxValue - minValue);
	if 0 == offset
		offset = 0.5;
	end

	grid(axesHandle, 'on');
	legend(axesHandle, 'Interpreter','latex','Fontsize',13, 'NumColumns',1,'Location','best');
	set(axesHandle, 'Fontsize', 13);
	ylabel(axesHandle, 'Aligning Moment $[N \cdot m]$','Interpreter','latex','Fontsize',18);
	xlabel(axesHandle, 'Time $[s]$','Interpreter','latex','Fontsize',18);
	ylim(axesHandle, [minValue-offset maxValue+offset]);
	if time(end) > time(1)
		xlim(axesHandle, [time(1) time(end)]);
	end
end

if flag_do_debug
	fprintf(1, 'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
end

end % Ends main function
