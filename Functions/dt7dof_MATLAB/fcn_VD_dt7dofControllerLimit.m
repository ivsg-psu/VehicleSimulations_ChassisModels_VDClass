function limitValue = fcn_VD_dt7dofControllerLimit(controller, limitName, options)
%% fcn_VD_dt7dofControllerLimit
% One limit of the dt7dof path-following controllers: the controller
% structure's own value, or the default when it has no such field. The
% MATLAB controllers (fcn_VD_dt7dofLookAheadLatController,
% fcn_VD_dt7dofVelocityController) and the "limitation" blocks of the three
% dt7dof path-following Simulink models all call it, so both tools always
% use the same limits.
%
% FORMAT:
%
%      limitValue = fcn_VD_dt7dofControllerLimit(controller, limitName, (FigNum=...))
%
% INPUTS:
%
%      controller: the controller structure of those functions and models.
%      It may have the fields named below.
%
%      limitName: which limit, one of
%          "MaxSteeringAngle": front road-wheel angle, rad, either way.
%                              Default 30 degrees
%          "MaxDriveTorque"  : most drive torque of ONE wheel, N-m.
%                              Default 200
%          "MaxBrakeTorque"  : most brake torque of ONE wheel, N-m (a
%                              positive number). Default 400
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips input checks (fast mode). There is no plot.
%      Default [].
%
% OUTPUTS:
%
%      limitValue: the limit, a positive number.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_dt7dofControllerLimit
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofControllerLimit
%   % * First write (W135): these limits were typed into three Simulink
%   %   models and two MATLAB controllers
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofControllerLimit
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	controller (1,1) struct
	limitName (1,1) string
	options.FigNum = []
end

%% Debugging and Input checks
flag_check_inputs = ~isequal(options.FigNum,-1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the limits and their defaults (the 2021 values)
defaultLimits = struct( ...
	'MaxSteeringAngle', 30*pi/180, ... % rad
	'MaxDriveTorque', 200, ...         % N-m, one wheel
	'MaxBrakeTorque', 400);            % N-m, one wheel
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ~isfield(defaultLimits, limitName)
	error('fcn_VD_dt7dofControllerLimit:limitName', 'There is no limit "%s"; the limits are %s.', limitName, strjoin(fieldnames(defaultLimits), ', '));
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
% The arguments block above checks the inputs; the rest is checked where it is used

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
if isfield(controller, limitName)
	limitValue = controller.(limitName);
	if flag_check_inputs && ~(isnumeric(limitValue) && isscalar(limitValue) && limitValue >= 0)
		error('fcn_VD_dt7dofControllerLimit:value', 'controller.%s must be one number, 0 or more.', limitName);
	end
else
	limitValue = defaultLimits.(limitName);
end

%% Plot the results (for debugging)?
% Nothing to plot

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

% (none)
