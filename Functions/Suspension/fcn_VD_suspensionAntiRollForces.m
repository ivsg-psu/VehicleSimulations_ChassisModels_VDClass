function antiRollForces = fcn_VD_suspensionAntiRollForces(springElongations, antiRollStiffness, options)
%% fcn_VD_suspensionAntiRollForces
% The forces of an anti-roll bar: a spring between the two wheels of an axle.
% It pushes only when one side's suspension is shorter than the other's:
%
%              [          body          ]
%               |   shorter      |   longer
%      pushed up|   side         |   side: pulled down
%               |================|     the bar twists
%             (   )            (   )
%
%      force up on the body at one side = stiffness*(other side's elongation - its own)
%
% The two forces are always opposite. So the bar makes roll stiffer and leaves
% heave alone; and it carries a bump under one wheel to the other side.
%
% FORMAT:
%
%      antiRollForces = fcn_VD_suspensionAntiRollForces(springElongations, antiRollStiffness, (FigNum=...))
%
% INPUTS:
%
%      springElongations: 2 x N, m, positive is longer than at rest: one row per
%      side of the car, one column per axle.
%
%      antiRollStiffness: one number for all axles, or 1 x N: the force at each
%      wheel, in N, per meter that one side is shorter than the other. 0 is no
%      bar.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      antiRollForces: 2 x N, N: up on the body, down on the wheels. They add to
%      the forces of springs and dampers (fcn_VD_suspensionForces).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % The right suspension is 2 cm shorter than the left one
%      antiRollForces = fcn_VD_suspensionAntiRollForces([0; -0.02], 15000);    % [-300; 300]
%
%     See the script: script_test_fcn_VD_suspensionAntiRollForces
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionAntiRollForces
%   % * First write (W191, Q427)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	springElongations
	antiRollStiffness
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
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
	if ~isnumeric(springElongations) || size(springElongations,1) ~= 2 || ~all(isfinite(springElongations(:)))
		error('fcn_VD_suspensionAntiRollForces:springElongations', 'springElongations must be 2 x N and finite, in m: one row per side, one column per axle.');
	end
	if ~isnumeric(antiRollStiffness) || ~(isscalar(antiRollStiffness) || isequal(size(antiRollStiffness), [1 size(springElongations,2)])) ...
			|| ~all(isfinite(antiRollStiffness)) || any(antiRollStiffness < 0)
		error('fcn_VD_suspensionAntiRollForces:antiRollStiffness', 'antiRollStiffness must be one number of N/m, 0 or more, or 1 x N, one per axle.');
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
antiRollForces = antiRollStiffness.*(springElongations([2 1],:) - springElongations);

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
% (nothing to plot)

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
