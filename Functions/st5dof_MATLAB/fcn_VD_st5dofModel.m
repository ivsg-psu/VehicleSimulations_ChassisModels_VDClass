function [dydt, acceleration] = fcn_VD_st5dofModel( t, y,...
    steering_amplitude ,Period, wheel_torque,...
    vehicle, road_properties, friction_coefficient, type_of_transfer, varargin)

%% fcn_VD_st5dofModel
%   fcn_VD_st5dofModel sets-up a 5-DoF Single-Track vehicle model using
%   Brush tire model. This works without a controller but with
%   time-dependent inputs.
%
%
% FORMAT:
%
%       [dydt, acceleration] = fcn_VD_st5dofModel( t, y,...
%       steering_amplitude, Period, wheel_torque,...
%       vehicle, road_properties, friction_coefficient, type_of_transfer, (figNum), (previous_acceleration))
% with
%       dydt ~ [dUdt; dVdt; drdt; domegadt1 (to 4); dXdt; dYdt; dPhidt];
%
% INPUTS:
%
%     t: A number indicating time corresponding to y.
%
%     y: A 8x1 vector of velocities and pose consisting of:
%           [U; 
%            V; 
%            r; 
%            omega; 
%            X; 
%            Y; 
%            Phi]
% 
%     steering_amplitude: the amplitude of steering input
%
%     Period: the period of the sinewave steering input
%
%     wheel_torque: the input torque to the wheels
%
%     vehicle: MATLAB structure containing vehicle properties.
%
%     road_properties: MATLAB structure containing road properties.
%
%     friction_coefficient: A 2x1 vector of friction coefficients.
%     [Front; Rear]
%
%     type_of_transfer: To decide type of load transfer, as one of
%     following:
%         'longitudinal': Only longitudinal weight transfer
%         'default': No weight transfer. Any non-matching string argument
%                    will give this result.
%
%     (OPTIONAL INPUTS)
%
%     figNum: a figure number to plot results. If -1, skips input checks
%     (fast mode).
%
%     previous_acceleration: the longitudinal and lateral accelerations of
%     the time step before, 2x1, m/s^2: they set the load transfer. Use
%     [0; 0] in the first step. Without this input the model takes them
%     from global variables, as it did until 2026-12-23, warns once, and
%     can be changed by an earlier run.
%
% OUTPUTS:
%
%      dydt: A 8x1 vector of accelerations and velocities.
%           [longitudinal acceleration; 
%            lateral acceleration; 
%            yaw acceleration;
%            wheel angular acceleration_Front; 
%            wheel_angular_acceleration_Rear] 
%
%      acceleration: the accelerations at time t, 5x1: [longitudinal;
%           lateral (m/s^2); yaw; front wheel; rear wheel (rad/s^2)].
%           Give acceleration(1:2) back as previous_acceleration in the next
%           time step.
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_st5dofModel
%     for a full test suite.
%
% This function was written on 2021_08_13 by Satya Prasad and is maintained
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2021_08_13 by Satya Prasad, szm888@psu.edu
% - Wrote the code originally
% 
% 2025_12_30 by Sean Brennan, sbrennan@psu.edu
% - Fixed header formatting to standard form
% - Fixed input checking to standard form
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * Calls fcn_VD_body2GlobalCoordinatesDerivatives instead of the
%   %   deprecated fcn_VD_Body2GlobalCoordinates, whose input check
%   %   stopped the model (same rotation) (W035)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * The last step's acceleration goes in as previous_acceleration and
%   %   comes out as a second output (W135): the model keeps no memory, so
%   %   one run cannot change the next. Calls without it work as before,
%   %   and warn once
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2025_11_21 by Sean Brennan, sbrennan@psu.edu
% - Need to update the output argument list correctly (with clarity)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin{1}) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 11; % The largest Number of argument inputs to the function
flag_max_speed = 0; % The default. This runs code with all error checking
if (nargin>=10 && isequal(varargin{1},-1))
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
        narginchk(9,MAX_NARGIN);

        % Check the t input to be sure it has 1 column and 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(t, 'positive_1column_of_numbers',[1 1]);

        % Check the y input to be sure it has 1 column, 8 rows
        fcn_DebugTools_checkInputsToFunctions(y, '1column_of_numbers',[8 8]);

        % Check the steering_amplitude input to be sure it has 1 col, 1 row
        fcn_DebugTools_checkInputsToFunctions(steering_amplitude, '1column_of_numbers',[1 1]);

        % Check the Period input to be sure it has 1 col, 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(Period, 'positive_1column_of_numbers',[1 1]);

        % Check the wheel_torque input to be sure it has 1 column, 2 rows
        fcn_DebugTools_checkInputsToFunctions(wheel_torque, '1column_of_numbers',[2 2]);

        % Check the vehicle input to be sure it is right structure
        template_structure = struct('m',{},'Izz',{},'Iw',{},'Re',{},'a',{},'L',{},'b',{},'d',{},'h_cg',{},'Ca',{},'Cx',{});
        fcn_DebugTools_checkInputsToFunctions(vehicle, 'likestructure',template_structure);

        % Check the vehicle input to be sure it is right structure
        template_structure2 = struct('grade',{},'bank_angle',{});
        fcn_DebugTools_checkInputsToFunctions(road_properties, 'likestructure',template_structure2);
        
        % Check the friction_coefficient input to be sure it has 1 column, 2 rows
        fcn_DebugTools_checkInputsToFunctions(friction_coefficient, '1column_of_numbers',[2 2]);

        % Check the type_of_transfer input to be sure its either char or
        % string
        fcn_DebugTools_checkInputsToFunctions(type_of_transfer, '_of_char_strings');

        % % Check the inputs
        % fcn_DebugTools_checkInputsToFunctions(t, 'positive_1column_of_numbers', 1);
        % fcn_DebugTools_checkInputsToFunctions(y, '1column_of_numbers', 8);
        % fcn_DebugTools_checkInputsToFunctions(friction_coefficient, '1column_of_numbers', 2);
        % fcn_DebugTools_checkInputsToFunctions(type_of_transfer, '_of_char_strings');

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

% Did the user give the last step's acceleration?
flag_old_way = nargin<11 || isempty(varargin{2});
if ~flag_old_way
    previous_acceleration = varargin{2};
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (10 <= nargin) 
    temp = varargin{1};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp; %#ok<NASGU>
        flag_do_plots = 1;
    end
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

%% Differential equation for 5-DOF model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% Implement 5-DoF Vehicle Model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _       
%  |  \/  |     (_)      
%  | \  / | __ _ _ _ __  
%  | |\/| |/ _` | | '_ \ 
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
U = y(1); % longitudinal velocity [m/s]
V = y(2); % lateral velocity [m/s]
r = y(3); % yaw rate [rad/s]
omega = y(4:5); % angular velocity of wheels [rad/s]
pose  = y(6:8); % position and orientation of the vehicle

%% Steering Input
delta_f = (1-1*(0<t-Period))*steering_amplitude*sin((2*pi/Period)*t); % front steering angle [rad]
steering_angle = [delta_f; 0];

%% Slips
% Slip Angle/Lateral Slip
slip_angle = fcn_VD_wheelsSlipAngles(U,V,r,steering_angle,vehicle);
% Wheel Slip/Longitudinal Slip
wheel_slip = fcn_VD_wheelsSlipRatios(U,V,r,omega,steering_angle,vehicle);

%% Normal Forces
% Load transfer is calculated from the acceleration of the previous time-step
flag_first_call = false;
if flag_old_way
    [previous_acceleration, flag_first_call] = fcn_INTERNAL_oldWayAcceleration();
end
normal_force = fcn_VD_wheelsNormalForces(previous_acceleration(1:2),vehicle,...
    road_properties,type_of_transfer, NumberOfWheels=2);

%% Tire Forces
tire_force = fcn_VD_tireBrushForces(slip_angle,wheel_slip,normal_force,...
    friction_coefficient,vehicle);

%% Newtonian Dynamics
acceleration = fcn_VD_wheelsBodyAcceleration(tire_force,wheel_torque,...
    steering_angle,vehicle,road_properties);
DvelDt = fcn_VD_wheelsStateEquation(t,y(1:5),acceleration);
if flag_old_way && flag_first_call
    fcn_INTERNAL_oldWaySave(acceleration);
end

%% Body2Global coordinates
% (fcn_VD_Body2GlobalCoordinates is deprecated, and its input check now
% rejects a column pose; its replacement does the same rotation, W035)
DposeDt = fcn_VD_body2GlobalCoordinatesDerivatives(pose, [U; V; r], -1);

%% Write to output
dydt = [DvelDt; DposeDt];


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
    
    % % plot the final XY result
    % figure(figNum);
    % clf;
    % 
    % % Everything put together
    % subplot(1,2,1);
    % hold on;
    % grid on
    % title('Results of breaking data into laps');
    % 
    % 
    % 
    % % Plot the indices per lap
    % all_ones = ones(length(input_path(:,1)),1);
    % 
    % % fill in data
    % start_of_lap_x = [];
    % start_of_lap_y = [];
    % lap_x = [];
    % lap_y = [];
    % end_of_lap_x = [];
    % end_of_lap_y = [];
    % for ith_lap = 1:Nlaps
    %     start_of_lap_x = [start_of_lap_x; cell_array_of_entry_indices{ith_lap}; NaN]; %#ok<AGROW>
    %     start_of_lap_y = [start_of_lap_y; all_ones(cell_array_of_entry_indices{ith_lap})*ith_lap; NaN]; %#ok<AGROW>;
    %     lap_x = [lap_x; cell_array_of_lap_indices{ith_lap}; NaN]; %#ok<AGROW>
    %     lap_y = [lap_y; all_ones(cell_array_of_lap_indices{ith_lap})*ith_lap; NaN]; %#ok<AGROW>;
    %     end_of_lap_x = [end_of_lap_x; cell_array_of_exit_indices{ith_lap}; NaN]; %#ok<AGROW>
    %     end_of_lap_y = [end_of_lap_y; all_ones(cell_array_of_exit_indices{ith_lap})*ith_lap; NaN]; %#ok<AGROW>;
    % end
    % 
    % % Plot results
    % plot(start_of_lap_x,start_of_lap_y,'g-','Linewidth',3,'DisplayName','Prelap');
    % plot(lap_x,lap_y,'b-','Linewidth',3,'DisplayName','Lap');
    % plot(end_of_lap_x,end_of_lap_y,'r-','Linewidth',3,'DisplayName','Postlap');
    % 
    % h_legend = legend;
    % set(h_legend,'AutoUpdate','off');
    % 
    % xlabel('Indices');
    % ylabel('Lap number');
    % axis([0 length(input_path(:,1)) 0 Nlaps+0.5]);
    % 
    % 
    % subplot(1,2,2);
    % % Plot the XY coordinates of the traversals
    % hold on;
    % grid on
    % title('Results of breaking data into laps');
    % axis equal
    % 
    % cellArrayOfPathsToPlot = cell(Nlaps+1,1);
    % cellArrayOfPathsToPlot{1,1}     = input_path;
    % for ith_lap = 1:Nlaps
    %     temp_indices = cell_array_of_lap_indices{ith_lap};
    %     if length(temp_indices)>1
    %         dummy_path = input_path(temp_indices,:);
    %     else
    %         dummy_path = [];
    %     end
    %     cellArrayOfPathsToPlot{ith_lap+1,1} = dummy_path;
    % end
    % h = fcn_Laps_plotLapsXY(cellArrayOfPathsToPlot,figNum);
    % 
    % % Make input be thin line
    % set(h(1),'Color',[0 0 0],'Marker','none','Linewidth', 0.75);
    % 
    % % Make all the laps have thick lines
    % for ith_plot = 2:(length(h))
    %     set(h(ith_plot),'Marker','none','Linewidth', 5);
    % end
    % 
    % % Add legend
    % legend_text = {};
    % legend_text = [legend_text, 'Input path'];
    % for ith_lap = 1:Nlaps
    %     legend_text = [legend_text, sprintf('Lap %d',ith_lap)]; %#ok<AGROW>
    % end
    % 
    % h_legend = legend(legend_text);
    % set(h_legend,'AutoUpdate','off');
    % 
    % 
    % 
    % %     % Plot the start, excursion, and end conditions
    % %     % Start point in green
    % %     if flag_start_is_a_point_type==1
    % %         Xcenter = start_zone_definition(1,1);
    % %         Ycenter = start_zone_definition(1,2);
    % %         radius  = start_zone_definition(1,3);
    % %         INTERNAL_plot_circle(Xcenter, Ycenter, radius, [0 .7 0], 4);
    % %     end
    % %
    % %     % End point in red
    % %     if flag_end_is_a_point_type==1
    % %         Xcenter = end_definition(1,1);
    % %         Ycenter = end_definition(1,2);
    % %         radius  = end_definition(1,3);
    % %         INTERNAL_plot_circle(Xcenter, Ycenter, radius, [0.7 0 0], 2);
    % %     end
    % %     legend_text = [legend_text, 'Start condition'];
    % %     legend_text = [legend_text, 'End condition'];
    % %     h_legend = legend(legend_text);
    % %     set(h_legend,'AutoUpdate','off');
    % 
    % % Plot start zone
    % h_start_zone = fcn_Laps_plotZoneDefinition(start_zone_definition,'g-',figNum);
    % 
    % % Plot end zone
    % h_end_zone = fcn_Laps_plotZoneDefinition(end_zone_definition,'r-',figNum);

    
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

%% fcn_INTERNAL_oldWayAcceleration
function [previous_acceleration, flag_first_call] = fcn_INTERNAL_oldWayAcceleration()
% The way until 2026-12-23, for callers that do not give
% previous_acceleration: the caller sets the global flag_update to true
% before each Runge-Kutta step, and the acceleration travels in the global
% global_acceleration. The model then remembers the run before: start each
% run with global_acceleration = zeros
global flag_update global_acceleration %#ok<GVMIS>
persistent delayed_acceleration flag_warned
if isempty(flag_warned)
	warning('VDClass:deprecatedCall', ['fcn_VD_st5dofModel was called without previous_acceleration, so it takes the last ' ...
		'step''s acceleration from global variables, and one run can change the next. Give it as the last input: ' ...
		'[dydt, acceleration] = fcn_VD_st5dofModel(..., type_of_transfer, figNum, previous_acceleration). To silence: warning(''off'', ''VDClass:deprecatedCall'')']);
	flag_warned = true;
end
flag_first_call = flag_update;
if flag_update
	delayed_acceleration = global_acceleration;
end
previous_acceleration = delayed_acceleration;
end % Ends fcn_INTERNAL_oldWayAcceleration

%% fcn_INTERNAL_oldWaySave
function fcn_INTERNAL_oldWaySave(acceleration)
% Saves this step's acceleration for the next step, on the step's first
% call only
global flag_update global_acceleration %#ok<GVMIS>
global_acceleration = acceleration;
flag_update = false;
end % Ends fcn_INTERNAL_oldWaySave
