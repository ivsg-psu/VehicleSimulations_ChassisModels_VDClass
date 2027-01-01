function dydt = fcn_VD_FirstOrderEngineModelDerivatives( y, inputTorqueNewtonMeters, J, B, varargin)

%% fcn_VD_FirstOrderEngineModelDerivatives
%   Fill in the state derivatives for the first order engine model
%
% FORMAT:
%
%      dydt = fcn_VD_FirstOrderEngineModelDerivatives( y, inputTorqueNewtonMeters, J, B, (figNum))
%
% INPUTS:
%
%      y: A 1x1 vector of the states, specifically where:
% 
%         omegaMotor: the rotational velocity of the motor (rad/sec)
%
%      inputTorqueNewtonMeters: the input torque (input: N-m)
%
%      J: The rotational lumped mass of the motor in kg-m^2
%
%      B: The viscous damping on the motor, in units of (N-m)/(rad/s)
%
%      (OPTIONAL INPUTS)
%
%      figNum: a FID number to print results. If set to -1, skips any
%      input checking or debugging, no prints will be generated, and sets
%      up code to maximize speed.
%
% OUTPUTS:
%
%   dydt: A 1x1 vector of the derivatives of state, namely d(omegaMotor)/dt
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_FirstOrderEngineModelDerivatives
%     for a full test suite.
%
% This function was written on 2026_09_02 
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% As: fcn_VD_derivativesFirstOrderEngineModel
%
% 2026_09_02 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_derivativesFirstOrderEngineModel
%   % * First write of function,
%   % * Using fcn_VD_derivativesKinematicBicycleModel as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_derivativesFirstOrderEngineModel
%   % * State renamed Omega -> omegaMotor (README C6 name; VDCore Q091,
%   %   D110). Local variables only; same inputs, outputs and numbers.
%   % * "Pose dynamics" comment corrected to "Motor speed dynamics".
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_FirstOrderEngineModelDerivatives
%   % * Renamed from fcn_VD_derivativesFirstOrderEngineModel so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_FirstOrderEngineModelDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2026_09_02 by Sean Brennan, sbrennan@psu.edu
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

        % Check the y input to be sure it has 1 column, 1 rows
        fcn_DebugTools_checkInputsToFunctions(y, '1column_of_numbers',[1 1]);

        % Check the inputTorqueNewtonMeters input to be sure it has 1 column and 1 row
        fcn_DebugTools_checkInputsToFunctions(inputTorqueNewtonMeters, '1column_of_numbers',[1 1]);

        % Check the U input to be sure it has 1 col, 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(J, 'positive_1column_of_numbers',[1 1]);

        % Check the L input to be sure it has 1 col, 1 row, positive
        fcn_DebugTools_checkInputsToFunctions(B, 'positive_1column_of_numbers',[1 1]);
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
% Implements Differential Equation for First Order Engine Rotation
omegaMotor = y(1);

%%%%
%  Motor speed dynamics
DomegaMotorDt = (1/J)*(-B*omegaMotor + inputTorqueNewtonMeters);

%%%%
%  Output
dydt = DomegaMotorDt;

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

	% % Plot the car as a simple stick figure
	% rearLocationXY = [X Y];
	% frontLocationXY = rearLocationXY + B*[cos(yaw) sin(yaw)];
	% axisLine = [rearLocationXY; frontLocationXY];
	% plot(axisLine(:,1),axisLine(:,2),'-','LineWidth',5);
    % 
	% wheelRadius = 0.35;
	% fcn_INTERNAL_plotWheel(rearLocationXY, wheelRadius, yaw);
	% fcn_INTERNAL_plotWheel(frontLocationXY, wheelRadius, yaw+inputTorqueNewtonMeters);
    % 
	% quiver(X,Y,DvelDt(1), DvelDt(2), 0);
	% hold on;
	% axis equal;
	% axis padded;
    % 
	% % Plot the rotation. this is done by putting a small, grey vector at
	% % the end that points in the direction and magnitude of the rotation.
	% rotationAngle = DposeDt;
	% changeVector = [DvelDt(1) DvelDt(2)];
	% newChange = changeVector*[cos(rotationAngle) sin(rotationAngle); -sin(rotationAngle) cos(rotationAngle)];
	% rotationStartPoint = [X Y]+changeVector;
	% rotationEndPoint = [X Y]+newChange;
	% differenceVector = rotationEndPoint - rotationStartPoint;
	% quiver(rotationStartPoint(1),rotationStartPoint(2), differenceVector(1), differenceVector(2),0,'Color',0.8*[1 1 1]);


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

% function h_wheel = fcn_INTERNAL_plotWheel(wheelCenterXY, wheelRadius, wheelYaw)
% wheelLine = [...
% 	wheelCenterXY - wheelRadius*[cos(wheelYaw) sin(wheelYaw)];
% 	wheelCenterXY + wheelRadius*[cos(wheelYaw) sin(wheelYaw)];
% 	];
% h_wheel = plot(wheelLine(:,1), wheelLine(:,2),'-','LineWidth',10,'Color',0.2*[1 1 1]);
% end