function hPlots = fcn_VD_plotTimeSlipAngle(time, slipAngles, varargin)
%% fcn_VD_plotTimeSlipAngle
%   fcn_VD_plotTimeSlipAngle plots the slip angle(s) versus time where the
%   columns are slip angles of each tire. 
%
% FORMAT:
%
%       hPlots = fcn_VD_plotTimeSlipAngle(time, slipAngles, (figNum))
%
% INPUTS:
%
%     time: an Nx1 vector representing time [sec]
%
%     slipAngles: an NxM vector representing the slip angle(s) of M tires
%     [rad], in the following order: FL, RL, RR, FR if 4 columns (README
%     C5; before 2026-12-19, FL FR RL RR), or F and R if 2 columns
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
%     See the script: script_test_fcn_VD_plotTimeSlipAngle
%     for a full test suite.
%
% This function was written on 2021_08_13 by Satya Prasad and is maintained
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2021_07_03 by Satya Prasad, szm888@psu.edu
% - In fcn_VD_plotTimeSlipAngle
%   % * Wrote the code originally
% 
% 2026_01_07 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotTimeSlipAngle
%   % * Fixed header formatting to standard form
%   % * Renamed "slip_+angle" variable to be slipAngles
% 
% 2026_11_11 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotTimeSlipAngle
%   % * Added plot handles as output
%   % * Removed plot clearing
%   % * Updated figure naming
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeSlipAngle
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
% - In fcn_VD_plotTimeSlipAngle
%   % * The same values in degrees on a second axis on the right, by
%   %   fcn_VD_plotAddDegreeAxis (card #44, W126, D187)

% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Four columns are read in README C5's order FL, RL, RR, FR (W018,
%   D223; was FL, FR, RL, RR). Each wheel keeps its line: left thick,
%   right thin, front solid, rear dashed.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotTimeSlipAngle
%   % * Solid lines only, told apart by color and width (L037, W147)

% TO-DO:
%
% 2026_01_07 by Sean Brennan, sbrennan@psu.edu
% - Need to fill in the tire ordering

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
        narginchk(2,MAX_NARGIN);

        % Check the time input to be sure it has 1 column and 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(time, 'positive_1column_of_numbers',[1 2]);
        Ndata = size(time,1);

        % Check the slipAngles input to be sure it has 1 column and 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(slipAngles, '1orMorecolumn_of_numbers',[Ndata Ndata]);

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

Ntires = size(slipAngles,2);
hPlots = cell(Ntires,1);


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

    max_value = max(slipAngles, [], 'all');
    min_value = min(slipAngles, [], 'all');
    offset    = 0.1*(max_value-min_value);
    if 0 == offset
        offset = 0.5;
    end

    % A given axes, or figure figNum (not cleared: plots overlay), or a new figure (W051)
    axesHandle = fcn_VD_plotTargetAxes(figNum, 'fcn_VD_plotTimeSlipAngle', false);
    % width = 600; height = 400; right = 100; bottom = 400;
    % set(gcf, 'position', [right, bottom, width, height])
    % clf
    hold on

    if 4==Ntires
        % README C5's order FL RL RR FR. All solid, a color each; each
        % line thinner than the one before, so lines on top of each other show
        colorStrings = {'b','m','g','r'};
        lineWidths = [4; 3; 2; 1];
        labelStrings = {'FL','RL','RR','FR'};
    elseif 2== Ntires
        colorStrings = {'b','r'};
        lineWidths = [2.4; 2.4];
        labelStrings = {'F','R'};
    else
        error('Plotting not set up yet to plot %.0f tires. Throwing an error.',Ntires);
    end

    for ith_tire = 1:Ntires
        hPlots{ith_tire} = plot(time,slipAngles(:,ith_tire),colorStrings{ith_tire},'Linewidth',lineWidths(ith_tire), 'DisplayName', labelStrings{ith_tire});
    end

    grid on
    legend('Interpreter','latex','Fontsize',13,...
        'NumColumns',1,'Location','best')

    set(axesHandle,'Fontsize',13)
    ylabel('Slip Angle $[rad]$','Interpreter','latex','Fontsize',18)
    xlabel('Time $[s]$','Interpreter','latex','Fontsize',18)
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



