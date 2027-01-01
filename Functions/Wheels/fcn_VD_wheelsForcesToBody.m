function bodyForces = fcn_VD_wheelsForcesToBody(wheelForces, steeringAngles, options)
%% fcn_VD_wheelsForcesToBody
% Turns each wheel's force (or any other pair of numbers) from the wheel's
% own axes into the car's axes, through its steering angle. Any number of
% wheels, one row each.
%
% FORMAT:
%
%      bodyForces = fcn_VD_wheelsForcesToBody( ...
%          wheelForces, steeringAngles, (FigNum=...))
%
% INPUTS:
%
%      wheelForces: N x 2, [along the wheel, to its left].
%
%      steeringAngles: N x 1 [rad], positive to the left.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      bodyForces: N x 2, [forward, leftward] in the car's axes.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      bodyForces = fcn_VD_wheelsForcesToBody([0 1000; 0 1000], [10*pi/180; 0]);
%
%     See the script: script_test_fcn_VD_wheelsForcesToBody
%     for a full test suite.
%
% The formulas were written by Satya Prasad (2021).
% This function was written on 2026_12_23 by
% S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsForcesToBody
%   % * First write (W172, Q391 B): one function in place of the twins
%   %   fcn_VD_st5dofWheel2BodyCoordinates and
%   %   fcn_VD_dt7dofWheel2BodyCoordinates.
%   %   The formulas are theirs, unchanged
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsForcesToBody
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	wheelForces
	steeringAngles
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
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
if flag_check_inputs
	validateattributes(wheelForces, {'numeric'}, {'2d','nonnan','ncols',2}, mfilename, 'wheelForces');
	validateattributes(steeringAngles, {'numeric'}, {'column','nonnan','numel',size(wheelForces,1)}, mfilename, 'steeringAngles');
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
bodyForces = [wheelForces(:,1).*cos(steeringAngles) - wheelForces(:,2).*sin(steeringAngles), ...
	wheelForces(:,1).*sin(steeringAngles) + wheelForces(:,2).*cos(steeringAngles)];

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
% Nothing more is plotted here

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (none)
