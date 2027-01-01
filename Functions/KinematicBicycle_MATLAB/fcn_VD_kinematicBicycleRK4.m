function [stateTrajectory, t, steeringUsed] = fcn_VD_kinematicBicycleRK4(initialStates, deltaT, timeInterval, inputsVsTime, parameters, varargin)

%% fcn_VD_kinematicBicycleRK4
%   Simulates the bicycle kinematic model using Runga Kutta 4th-order
%
% FORMAT:
%
%      [stateTrajectory, t, steeringUsed] =
%      fcn_VD_kinematicBicycleRK4(initialStates, deltaT,
%      timeInterval, inputsVsTime, parameters, (figNum))
%
% INPUTS:
%
%      initialStates: A 1x3 vector of inital global pose in form of
%         [X Y Phi], which stand for:
% 
%         X: Global X position in meters
%
%         Y: Global Y position in meters
%
%         phi: Global yaw angle in radians, measured positive from X axis
%         to Y axis
%
%      deltaT: a 1x1 positive number denoting the time step to use, in
%      seconds
%
%      timeInterval: a 1x2 vector denoting [startTime endTime] in seconds
%
%      inputsVsTime: a Mx2 vector denoting 
%      [steeringTime steeringValues] 
%      in units of [sec rad] respectively. This is interpolated using
%      linear interpolation at the sampling times. For times outside the
%      given interval, zero values are used.
%
%      parameters: a structure with the following subfields
%
%          parameters.U: A 1x1 positive numeric value representing the
%          longitudinal velocity, in [m/s]
%
%          parameters.L: wheelbase [m]
%
%      (OPTIONAL INPUTS)
%
%      figNum: a FID number to print results. If set to -1, skips any
%      input checking or debugging, no prints will be generated, and sets
%      up code to maximize speed.
%
% OUTPUTS:
%
%      stateTrajectory: An Nx3 vector of the state trajectory, with the
%      columns as [X Y Phi] in units of [m],[m],[rad]
%
%      t: An Nx1 vector of the simulation times, in seconds
%
%      steeringUsed: An Nx1 vector of the steering values used in the sim,
%      in units of [rad]
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%      fcn_VD_kinematicBicycleDerivatives
%      fcn_VD_simulateRungeKutta
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_kinematicBicycleRK4
%     for a full test suite.
%
% This function was written on 2026_01_26 
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% As: fcn_VD_kinematicBicycleModel
%
% 2026_01_26 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicBicycleModelRK4
%   % * First write of fcn_VD_kinematicBicycleModelRK4 function
%
% As: fcn_VD_kinematicBicycleModelRK4
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicBicycleModelRK4
%   % * Renamed function to indicate that it is for derivatives only
%   % * Improved header comments
%   % * Fixed input checking to use DebugTools
%   % * Set plot handle DisplayName for RK4 MATLAB plot.
%
% 2026_09_03 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicBicycleModelRK4
%   % * Changed input arguments for consistency
%
% 2026_10_20 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_kinematicBicycleModelRK4
%   % * Fixed header errors where inputs were incorrect
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleModelRK4
%   % * Simulates with fcn_VD_simulateRungeKutta, the column-wise solver
%   %   (W057), instead of its own loop. Same inputs and outputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleRK4
%   % * Renamed from fcn_VD_kinematicBicycleModelRK4 so the name points to its folder (W043, D066)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleRK4
%   % * The plot reads X and Y by name, not by column number (W006)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2026_01_26 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 6; % The largest Number of argument inputs to the function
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

        % Validate that the initialStates input has 3 column, 1 row
        fcn_DebugTools_checkInputsToFunctions(initialStates, '3column_of_numbers',[1 1]);

        % Validate that the deltaT input has 1 column, 1 row
        fcn_DebugTools_checkInputsToFunctions(deltaT, '1column_of_numbers',[1 1]);

        % Validate that the timeInterval input has 2 columns, 1 row
        fcn_DebugTools_checkInputsToFunctions(timeInterval, '2column_of_numbers',[1 1]);

        % Validate that the inputsVsTime input has 2 columns, 2+
		% rows
        fcn_DebugTools_checkInputsToFunctions(inputsVsTime, '2column_of_numbers',[2 3]);

		% Check the parameters input is a structure
        assert(isstruct(parameters));

    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp; 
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
% Implements Bicycle Model
%% RK4 in MATLAB Script
startTime = timeInterval(1);
endTime = timeInterval(2);
simulationTimes = (startTime:deltaT:endTime)';

% Fill in parameters
U = parameters.U;
L = parameters.L;

steeringUsed = interp1(inputsVsTime(:,1), inputsVsTime(:,2), simulationTimes,'linear',0);

% Simulate with the column-wise solver (W057, 2026_12_02); the steering
% at each time is held for the step that follows it, as before. (Before
% 2026_12_02 this loop was written here around fcn_VD_RungeKutta.)
[stateTrajectory, t] = fcn_VD_simulateRungeKutta( ...
	@(thisTime, columnStates, inputFrontRoadWheelAngleRadians) ...
		fcn_VD_kinematicBicycleDerivatives(columnStates, inputFrontRoadWheelAngleRadians, U, L, -1), ...
	initialStates(:), simulationTimes, Inputs=steeringUsed, FigNum=-1);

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
    
    % plot the outputs
    namedStates = fcn_VD_statesToStruct(stateTrajectory, 'kinematicBicycle', FigNum=-1);   % the states by name
    h_plot = fcn_VD_plotTrajectory([namedStates.X namedStates.Y],(figNum));
	set(h_plot,'DisplayName','XY Trajectory stKinematic (MATLAB RK4)')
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

