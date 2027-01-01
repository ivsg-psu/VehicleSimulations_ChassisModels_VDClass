function hPlots = fcn_VD_plotTimeYawRate(time, yawRate, varargin)
%% fcn_VD_plotTimeYawRate
%   fcn_VD_plotTimeYawRate plots the yaw rate versus time
%
% FORMAT:
%
%       hPlots = fcn_VD_plotTimeYawRate(time, yawRate, (figNum))
%
% INPUTS:
%
%     time: an Nx1 vector representing time [sec]
%
%     yawRate: an Nx1 vector representing the yaw rate in
%     units of [rad/s]
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results, or an axes handle to plot
%     into (a tile or subplot; other axes are left alone).
%
% OUTPUTS:
%
%     hPlots: a cell array of the handles to the resulting plots
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_plotTimeYawRate
%     for a full test suite.
%
% This function was written on 2021_07_03 by Satya Prasad and is maintained
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% As: script_test_fcn_VD_plotTimeYawRate
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_plotTimeYawRate
%   % * Wrote the code originally
% 
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotTimeYawRate
%   % * Updated the format to repo standards
%   % * Used fcn_VD_plotTimeLateralVelocity as a template
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeYawRate
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - figNum may also be an axes handle: the plot then goes into that axes
%   (a tile or subplot), other axes are left alone (W051, through
%   fcn_VD_plotTargetAxes). Calls with a figure number work as before.
% - The set call names its axes instead of gca (style MUST 11)

% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - BUG fix (B002): fast mode (figNum -1) no longer opens a figure or
%   plots; with no figNum, a new figure is still made, as before

% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeYawRate
%   % * The same values in degrees on a second axis on the right, by
%   %   fcn_VD_plotAddDegreeAxis (card #44, W126, D187)

% TO-DO:
%
% 2026_11_13 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotTimeYawRate
%   % * Add to-do items here

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 3; % The largest Number of argument inputs to the function
flag_max_speed = 0; % The default. This runs code with all error checking
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
    MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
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
if 0==flag_max_speed
    if flag_check_inputs
        % Are there the right number of inputs?
        narginchk(MAX_NARGIN-1,MAX_NARGIN);

        % Check the time input to be sure it has 1 column and 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(time, '1column_of_numbers',[1 2]);
        Ndata = size(time,1);

        % Check the yawRate input to be sure it has 1 column and 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(yawRate, '1column_of_numbers',[Ndata Ndata]);

    end
end


% 
%   Set the start values
% [flag_start_is_a_point_type, start_zone_definition] = fcn_Laps_checkZoneType(start_zone_definition, 'start_definition', -1);
% 
% 
%   The following area checks for variable argument inputs (varargin)
% 
%   Does the user want to specify the end_definition?
%   Set defaults first:
% end_zone_definition = start_zone_definition; % Default case
% flag_end_is_a_point_type = flag_start_is_a_point_type; % Inheret the start case
%   Check for user input
% if 3 <= nargin
%     temp = varargin{1};
%     if ~isempty(temp)
%         % Set the end values
%         [flag_end_is_a_point_type, end_zone_definition] = fcn_Laps_checkZoneType(temp, 'end_definition', -1);
%     end
% end
% 
%   Does the user want to specify excursion_definition?
% flag_use_excursion_definition = 0; % Default case
% flag_excursion_is_a_point_type = 1; % Default case
% if 4 <= nargin
%     temp = varargin{2};
%     if ~isempty(temp)
%         % Set the excursion values
%         [flag_excursion_is_a_point_type, excursion_definition] = fcn_Laps_checkZoneType(temp, 'excursion_definition',-1);
%         flag_use_excursion_definition = 1;
%     end
% end



% Does user want to show the plots?
flag_do_plots = ~flag_max_speed; % A plot function: it plots unless in fast mode (B002)
figNum = [];
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp; 
        flag_do_plots = 1;
    end
end

if flag_do_plots && isempty(figNum)
    fig = figure;
    figNum = fig.Number;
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
% Differential equation for 5-DOF model

hPlots = []; %#ok<NASGU>

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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

    max_value = max(yawRate, [], 'all');
    min_value = min(yawRate, [], 'all');
    offset    = 0.1*(max_value-min_value);
    if 0 == offset
        offset = 0.5;
    end

    % A given axes, or figure figNum (not cleared: plots overlay), or a new figure (W051)
    axesHandle = fcn_VD_plotTargetAxes(figNum, 'fcn_VD_plotTimeYawRate', false);
    % width = 600; height = 400; right = 100; bottom = 400;
    % set(gcf, 'position', [right, bottom, width, height])
    hold on

    
	hPlots = plot(time,yawRate, '-','Linewidth',1.2, 'DisplayName', 'Yaw rate');
    
    grid on
    legend('Interpreter','latex','Fontsize',13,...
		'NumColumns',1,'Location','best')

	set(axesHandle,'Fontsize',13)
	xlabel('Time $[s]$','Interpreter','Latex','Fontsize',18)
	ylabel('Yaw Rate $[rad/s]$','Interpreter','Latex','Fontsize',18)
	ylim([min_value-offset max_value+offset])
	xlim([time(1) time(end)])
	% The same values in degrees on the right (card #44, D187)
	fcn_VD_plotAddDegreeAxis(axesHandle, FigNum=-1);


    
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

