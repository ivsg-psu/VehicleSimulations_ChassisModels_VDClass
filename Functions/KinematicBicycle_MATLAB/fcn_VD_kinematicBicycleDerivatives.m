function dXdt = fcn_VD_kinematicBicycleDerivatives( X, inputFrontRoadWheelAngleRadians, U, L, varargin)

%% fcn_VD_kinematicBicycleDerivatives
%   Fill in the pose derivatives for the bicycle kinematic model
%
% FORMAT:
%
%      dXdt = fcn_VD_kinematicBicycleDerivatives( X, inputFrontRoadWheelAngleRadians, U, L, (figNum))
%
% INPUTS:
%
%      X: A 3x1 vector of global pose in the form of
%         [X; Y; Phi], or 3 x K for K vehicles (or K maneuvers) at once,
%         one column each (D044: used by fcn_VD_simulateRungeKutta with
%         MultipleRuns=true). The rows stand for:
% 
%         X: Global X position in meters
%
%         Y: Global Y position in meters
%
%         phi: Global yaw angle in radians, measured positive from X axis
%         to Y axis
%
%      inputFrontRoadWheelAngleRadians: the angle of the front wheel of the
%      vehicle relative to the ground (input: rad). With K columns of X:
%      one value for all, or K values (one per column, as a row or a
%      column).
%
%      U: Longitudinal velocity [m/s]
%
%      L: wheelbase [m]
%
%      (OPTIONAL INPUTS)
%
%      figNum: a FID number to print results. If set to -1, skips any
%      input checking or debugging, no prints will be generated, and sets
%      up code to maximize speed.
%
% OUTPUTS:
%
%   dXdt: A 3x1 vector of linear velocities and rotational velocities
%   (3 x K for K columns of X)
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_kinematicBicycleDerivatives
%     for a full test suite.
%
% This function was written on 2026_01_26 
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% As: fcn_VD_kinematicBicycleModel
%
% 2026_01_26 by Sean Brennan, sbrennan@psu.edu
% - First write of function, using fcn_VD_bicycle2dofModel as starter
%
% As: fcn_VD_derivativesKinematicBicycleModel
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_derivativesKinematicBicycleModel
%   % * Renamed function to indicate that it is for derivatives only
%   % * Improved header comments
%
% 2026_09_16 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_derivativesKinematicBicycleModel
%   % * Typo fix where variable X used twice in different contexts
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_derivativesKinematicBicycleModel
%   % * BUG FIX (W062): the plot still used X and Y after the 2026_09_16
%   %   rename, so any call with a figure number stopped with "Y
%   %   undefined". The plot now uses globalX = X(1), globalY = X(2).
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_derivativesKinematicBicycleModel
%   % * X may be 3 x K (K vehicles or maneuvers at once), with one
%   %   steering angle for all or one per column (W040 step 2, D044).
%   %   A 3 x 1 call gives the same numbers as before. The plot shows the
%   %   first column.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleDerivatives
%   % * Renamed from fcn_VD_derivativesKinematicBicycleModel so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_kinematicBicycleDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2026_01_26 by Sean Brennan, sbrennan@psu.edu
%   % (add items here)

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the figNum variable input
% argument (varargin) is given a number of -1, which is not a valid figure
% number.
MAX_NARGIN = 5; % The largest Number of argument inputs to the function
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

        % Check the X input: 3 rows, one column per vehicle (K >= 1)
        if ~isnumeric(X) || ~ismatrix(X) || size(X,1)~=3 || isempty(X)
            error('fcn_VD_kinematicBicycleDerivatives:badPose', ...
                'X must be 3 x 1 [X; Y; Phi], or 3 x K for K vehicles; it is %d x %d.', size(X,1), size(X,2));
        end

        % Check the steering: one value, or one per column of X
        if ~isnumeric(inputFrontRoadWheelAngleRadians) || ~isvector(inputFrontRoadWheelAngleRadians) ...
                || ~any(numel(inputFrontRoadWheelAngleRadians)==[1 size(X,2)])
            error('fcn_VD_kinematicBicycleDerivatives:badSteering', ...
                'The steering angle must be one number, or one per column of X (%d).', size(X,2));
        end

        % Check the U input to be sure it has 1 col, 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(U, 'positive_1column_of_numbers',[1 1]);

        % Check the L input to be sure it has 1 col, 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(L, 'positive_1column_of_numbers',[1 1]);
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
% Each column of X is one vehicle; every line below works on all columns
% at once (no loop), so 1 vehicle or a million use the same code (D040).
yaw = X(3,:); % Yaw angle of each vehicle (1 x K)
steeringRow = reshape(inputFrontRoadWheelAngleRadians, 1, []);   % 1 x 1 or 1 x K

%%%%
%  Kinematics of CG
DvelDt = [U*cos(yaw); U*sin(yaw)];

%%%%
%  Pose kinematics from steering (one value, or one per vehicle)
DyawDt = (U/L)*tan(steeringRow).*ones(1, size(X,2));

%%%%
%  Output
dXdt = [DvelDt; DyawDt];

% For the plot: the first vehicle only
globalX = X(1,1);
globalY = X(2,1);
yaw = X(3,1);
inputFrontRoadWheelAngleRadians = steeringRow(1);
DvelDt = DvelDt(:,1);
DyawDt = DyawDt(1);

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
    
    % plot the derivative outputs as a vector
    figure(figNum);
	hold on;
	axis equal;

	% Plot the car as a simple stick figure
	rearLocationXY = [globalX globalY];
	frontLocationXY = rearLocationXY + L*[cos(yaw) sin(yaw)];
	axisLine = [rearLocationXY; frontLocationXY];
	plot(axisLine(:,1),axisLine(:,2),'-','LineWidth',5);

	wheelRadius = 0.35;
	fcn_INTERNAL_plotWheel(rearLocationXY, wheelRadius, yaw);
	fcn_INTERNAL_plotWheel(frontLocationXY, wheelRadius, yaw+inputFrontRoadWheelAngleRadians);

	quiver(globalX,globalY,DvelDt(1), DvelDt(2), 0);
	hold on;
	axis equal;
	axis padded;

	% Plot the rotation. this is done by putting a small, grey vector at
	% the end that points in the direction and magnitude of the rotation.
	rotationAngle = DyawDt;
	changeVector = [DvelDt(1) DvelDt(2)];
	newChange = changeVector*[cos(rotationAngle) sin(rotationAngle); -sin(rotationAngle) cos(rotationAngle)];
	rotationStartPoint = [globalX globalY]+changeVector;
	rotationEndPoint = [globalX globalY]+newChange;
	differenceVector = rotationEndPoint - rotationStartPoint;
	quiver(rotationStartPoint(1),rotationStartPoint(2), differenceVector(1), differenceVector(2),0,'Color',0.8*[1 1 1]);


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

function h_wheel = fcn_INTERNAL_plotWheel(wheelCenterXY, wheelRadius, wheelYaw)
wheelLine = [...
	wheelCenterXY - wheelRadius*[cos(wheelYaw) sin(wheelYaw)];
	wheelCenterXY + wheelRadius*[cos(wheelYaw) sin(wheelYaw)];
	];
h_wheel = plot(wheelLine(:,1), wheelLine(:,2),'-','LineWidth',10,'Color',0.2*[1 1 1]);
end % Ends fcn_INTERNAL_plotWheel
