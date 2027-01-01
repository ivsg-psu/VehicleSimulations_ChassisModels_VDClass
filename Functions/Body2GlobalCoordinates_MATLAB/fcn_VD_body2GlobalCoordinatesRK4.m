function [stateTrajectory, t, steeringUsed] = fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT, timeInterval, inputsVsTime, parameters, varargin)

%% fcn_VD_body2GlobalCoordinatesRK4
%   Simulates the body-fixed to global coordinate conversion using Runga
%   Kutta 4th-order
%
% FORMAT:
%
%      [stateTrajectory, t, steeringUsed] =
%      fcn_VD_body2GlobalCoordinatesRK4(initialStates, deltaT,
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
%      parameters: a structure containing subfields of the following:
%
%          parameters.U: A 1x1 positive numeric value representing the
%          longitudinal velocity, in [m/s]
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
%      fcn_VD_simulateRungeKutta
%      fcn_VD_body2GlobalCoordinatesDerivatives
%      fcn_VD_plotTrajectory
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_body2GlobalCoordinatesRK4
%     for a full test suite.
%
% This function was written on 2026_09_10 
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% As: fcn_VD_kinematicPointMassModel
%
% 2026_01_26 by Sean Brennan, sbrennan@psu.edu
% - First write of fcn_VD_body2GlobalCoordinateRK4 function
%
% As: fcn_VD_body2GlobalCoordinateRK4
%
% 2026_09_10 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_body2GlobalCoordinateRK4
%   % * First write of fcn_VD_body2GlobalCoordinateRK4 function, using
%   %   % fcn_VD_kinematicPointMassModel as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_body2GlobalCoordinateRK4
%   % * BUG FIX (W062): the Runge-Kutta derivative used the pose at the
%   %   start of the step (X) instead of the trial state y, so the
%   %   heading did not turn within a step. Now uses y.
%   % * The unfinished rotation/translation lines (Tmatrix was never
%   %   defined, so the function always stopped with an error) are kept
%   %   as comments; see TO-DO.
%   % * Simulates with fcn_VD_simulateRungeKutta (W057) instead of its
%   %   own loop around fcn_VD_RungeKutta. Same inputs and outputs.
%   % * DEPENDENCIES and FORMAT corrected (the 5th input is parameters,
%   %   with field U; the input is the yaw rate)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_body2GlobalCoordinatesRK4
%   % * Renamed from fcn_VD_body2GlobalCoordinateRK4 so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_body2GlobalCoordinatesRK4
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2026_09_10 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)
% - 2026_12_02 by Sean Brennan, sbrennan@psu.edu
%   % * Finish or drop the per-step rotation/translation idea (Tmatrix)
%   %   left as comments in the main loop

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

% The input (named steering in the outputs) is the yaw rate, in rad/s,
% interpolated at each simulation time
steeringUsed = interp1(inputsVsTime(:,1), inputsVsTime(:,2), simulationTimes,'linear',0);
U = parameters.U;

% Simulate with classic Runge-Kutta (fcn_VD_simulateRungeKutta). The
% states are a 3x1 column [X; Y; Phi] inside the solver; the yaw rate is
% held over each step (zero-order hold), as the earlier loop did. The
% body-fixed velocities are [U; 0; yawRate].
[stateTrajectory, t] = fcn_VD_simulateRungeKutta( ...
	@(time, states, yawRate) fcn_VD_body2GlobalCoordinatesDerivatives(states, [U; 0; yawRate], -1), ...
	initialStates(:), simulationTimes, Inputs=steeringUsed, FigNum=-1);

% (Unfinished idea, kept from the 2026_09_10 version; see TO-DO:
% solve for the equivalent rotation and translation of each step,
%   deltaTranslation = y(1:2,1) - currentStates(1,1:2)';
%   deltaRotation = y(3) - currentStates(3);
%   newPoint = Tmatrix*currentStates;   % Tmatrix was never defined)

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
    h_plot = fcn_VD_plotTrajectory(stateTrajectory(:,1:2),(figNum));
	set(h_plot,'DisplayName','XY Trajectory (MATLAB RK4)')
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

