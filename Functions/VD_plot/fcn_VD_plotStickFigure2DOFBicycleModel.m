function [h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, varargin)

%% fcn_VD_plotStickFigure2DOFBicycleModel
%   This function plots the 2DOF bicycle model as a stick figure
%
% FORMAT:
%
%      [h_fig, xyPlottingPoints] = fcn_VD_plotStickFigure2DOFBicycleModel(vehicleParameters, vehicleGlobalStates, steeringAnglesInRadians, (flagPlotFromRear), (figNum))
%
% INPUTS:
%
%      vehicleParameters: a structure with the following subfields
%          % Example below is approximately a Ford Taurus
%            vehicleParameters(1).U          = 20;     % x-axis velocity, in m/s
%            vehicleParameters(1).m          = 1031.9; % mass in kg
%            vehicleParameters(1).Iz         = 1850;   % z-axis rotational inertia in kg-m^2
%            vehicleParameters(1).a          = 0.9271; % distance from front axle to CG, in meters
%            vehicleParameters(1).b          = 1.5621; % distance from rear axle to CG, in meters
%            vehicleParameters(1).Caf        = 77500;  % Cornering stiffness of front axle, N/rad;
%            vehicleParameters(1).Car	     = 116250; % Cornering stiffness of rear axle, N/rad;
%
%      vehicleGlobalStates: a 1x3 (or 3x1) vector denoting the [X, Y, yaw]
%      positions respectively, in units of [m m rad]
%
%      steeringAnglesInRadians: a 2x1 vector denoting 
%      [frontSteering rearSteering] 
%      in units of [rad]. This is the road wheel angle.
%
%      (OPTIONAL INPUTS)
%
%      flagPlotFromRear: set equal to true to plot vehicle from
%      measurements at rear axle, rather than at CG. Default is "false".
%
%      figNum: a FID number to print results. If set to -1, skips any
%      input checking or debugging, no prints will be generated, and sets
%      up code to maximize speed.
%
% OUTPUTS:
%
%      h_fig: a cell array of the figure handles for the plots
%
%      xyPlottingPoints: an Nx2 matrix of the [x y] points being plotted
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_plotStickFigure2DOFBicycleModel
%     for a full test suite.
%
% This function was written on 2026_10_26 
% by Sean Brennan. Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
% 
% As: fcn_VD_plotStickFigure2DOFBicycleModel
%
% 2026_10_26 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Used fcn_VD_slipAngles+BicycleModel as starter
% 
% 2026_10_30 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Added xyPlottingPoints as an output
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * vehicleGlobalStates may be 1x3 or 3x1 (W062): the parking
%   %   functions pass a column, which the input check rejected, so 3
%   %   parking tests stopped here. The code already used linear indexing.
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Fixed the check for a given wheelbase L: isfield had its two
%   %   inputs reversed, so it was always false and a given L was always
%   %   replaced by a + b (VDClass W057; test BUG 90002)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotStickFigure2DOFBicycleModel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
% - 2026_10_22 by Sean Brennan, sbrennan@psu.edu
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

		% Check the vehicleParameters input is a structure
        assert(isstruct(vehicleParameters));

		% Validate that the steeringAngles input has 1 column, 1 row
        fcn_DebugTools_checkInputsToFunctions(steeringAnglesInRadians, '1column_of_numbers',[2 2]);

		% Validate that the vehicleGlobalStates input has 3 numbers, as a
		% 1x3 row or a 3x1 column (the parking functions pass a column;
		% the code below reads it by linear index, so both work)
        if 3==size(vehicleGlobalStates,1)
            fcn_DebugTools_checkInputsToFunctions(vehicleGlobalStates', '3column_of_numbers',[1 1]);
        else
            fcn_DebugTools_checkInputsToFunctions(vehicleGlobalStates, '3column_of_numbers',[1 1]);
        end

    end
end

% Does user want to specify the flagPlotFromRear input?
flagPlotFromRear = false; % Default is plot from the CG
if 4 <= nargin
    temp = varargin{1};
    if ~isempty(temp)
        flagPlotFromRear = temp;
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
figNum = [];
if (0==flag_max_speed) && (MAX_NARGIN == nargin) 
    temp = varargin{end};
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp; 
        flag_do_plots = 1;
    end
end

if isempty(figNum)
	figNum = gcf;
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
% Calculate Slip-Angles
% Nothing to do in main

h_fig = cell(3,1);

% The wheelbase L: used as given, or found from a and b when not given
if ~isfield(vehicleParameters,'L')
	vehicleParameters.L = vehicleParameters.a + vehicleParameters.b;
end


X = vehicleGlobalStates(1);
Y = vehicleGlobalStates(2);
yawAngle = vehicleGlobalStates(3);

% Calculate the vehicle position
angleRad = yawAngle;
rotation = [cos(angleRad) sin(angleRad); -sin(angleRad) cos(angleRad)];
if flagPlotFromRear
	offsetVehicle = [vehicleParameters.L 0; 0 0]*rotation + [X*ones(2,1) Y*ones(2,1)] ;
else
	offsetVehicle = [vehicleParameters.a 0; -vehicleParameters.b 0]*rotation + [X*ones(2,1) Y*ones(2,1)] ;
end

% Plot the tires
L = vehicleParameters.a+vehicleParameters.b;
tireRadius = L/10;
tireWidth = tireRadius/2.5;

% Fill in front and rear tires
frontTirePoints = fcn_INTERNAL_calcTireBox(tireRadius, tireWidth, steeringAnglesInRadians(1,1), [offsetVehicle(1,:) yawAngle]);
rearTirePoints = fcn_INTERNAL_calcTireBox(tireRadius, tireWidth, steeringAnglesInRadians(2,1), [offsetVehicle(2,:) yawAngle]);

xyPlottingPoints = [offsetVehicle; nan nan; frontTirePoints; nan nan; rearTirePoints];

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
	% Plot results
	figure(figNum);
	hold on;

	% Plot the vehicle as a stick figure
	h_fig{1} = plot(xyPlottingPoints(:,1), xyPlottingPoints(:,2),'-','LineWidth',5,'DisplayName','2DOF Bicycle Model');

	axis equal;
	grid on;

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


function tirePoints = fcn_INTERNAL_calcTireBox(tireRadius, tireWidth, tireSteeringAngle, tireXYphi)
% Fill in the tire box
tireBox = [...
	tireRadius tireWidth/2; 
	-tireRadius tireWidth/2; 
	-tireRadius -tireWidth/2; 
	tireRadius -tireWidth/2;
	tireRadius tireWidth/2; 
	];

% Rotate and translate tire
angleRad = tireSteeringAngle + tireXYphi(1,3);
rotation = [cos(angleRad) sin(angleRad); -sin(angleRad) cos(angleRad)];
Npoints = length(tireBox(:,1));
tirePoints = tireBox*rotation + ones(Npoints,1)*tireXYphi(1,1:2);

% For debugging
if 1==0
	plot(tirePoints(:,1),tirePoints(:,2),'.-');
end

end % Ends fcn_INTERNAL_calcTireBox
