function [dStatesDt, forces] = fcn_VD_suspensionQuarterCarDerivatives(states, roadHeight, roadHeightRate, corner, options)
%% fcn_VD_suspensionQuarterCarDerivatives
% The derivatives of the quarter-car, in its two forms:
%
%      2 states, [z zDot]          : a rigid tire that moves as the road does
%      4 states, [z zDot zt ztDot] : a tire that can be compressed, so the
%                                    wheel has a height and a speed of its own
%
% It shows how a model is built from the shared functions: they give the
% forces, for any number of wheels, and the model adds its body equation.
% The quarter-car's body is a point mass, so that is one line:
%
%      bodyAcceleration = suspensionForce/bodyMass - g
%
% A half-car or a four-wheel car calls the same functions with more rows, and
% has a longer body equation: one body on several forces.
%
% FORMAT:
%
%      [dStatesDt, forces] = fcn_VD_suspensionQuarterCarDerivatives(states, roadHeight, roadHeightRate, corner, (FigNum=...))
%
% INPUTS:
%
%      states: 2 x 1 or 4 x 1, see above: heights in m from rest, and their
%      speeds in m/s, of the body (z) and of the wheel (zt).
%
%      roadHeight, roadHeightRate: the road under the tire now, m from rest,
%      and how fast it changes, m/s (fcn_VD_suspensionRoadMotion).
%
%      corner: the structure from fcn_VD_fillSuspensionCorners, for one
%      wheel.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      dStatesDt: as many as states: each state's rate of change.
%
%      forces: a structure with fields, in N
%          SuspensionForce : up on the body, down on the wheel
%          TireForce       : up on the wheel; NaN for the rigid tire, whose
%                            force also needs the road's acceleration
%
% DEPENDENCIES:
%
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionTireForces
%      fcn_VD_suspensionWheelAccelerations
%
% EXAMPLES:
%
%      % The body 2 cm below rest on a level road: which way does it go?
%      corner = fcn_VD_fillSuspensionCorners(306);
%      dStatesDt = fcn_VD_suspensionQuarterCarDerivatives([-0.02; 0], 0, 0, corner);
%
%     See the script: script_test_fcn_VD_suspensionQuarterCarDerivatives
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarDerivatives
%   % * First write (W190, D336), from the fcn_INTERNAL_derivatives of
%   %   fcn_VD_suspensionQuarterCarRigidTire and ...FlexibleTire

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	states
	roadHeight
	roadHeightRate
	corner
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
	isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
	if ~isnumeric(states) || ~iscolumn(states) || ~any(numel(states) == [2 4]) || ~all(isfinite(states))
		error('fcn_VD_suspensionQuarterCarDerivatives:states', 'states must be a finite column: [z; zDot] for a rigid tire, or [z; zDot; zt; ztDot].');
	end
	if ~isFiniteScalar(roadHeight) || ~isFiniteScalar(roadHeightRate)
		error('fcn_VD_suspensionQuarterCarDerivatives:road', 'roadHeight and roadHeightRate must each be one finite number, in m and m/s.');
	end
	if ~isstruct(corner) || ~isscalar(corner) || ~isfield(corner, 'BodyMasses') || ~isscalar(corner.BodyMasses)
		error('fcn_VD_suspensionQuarterCarDerivatives:corner', 'corner must be the structure from fcn_VD_fillSuspensionCorners, for one wheel.');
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
bodyHeight = states(1);
bodyRate = states(2);
isTireFlexible = numel(states) == 4;
if isTireFlexible
	wheelHeight = states(3);
	wheelRate = states(4);
else
	% A rigid tire moves as the road does
	wheelHeight = roadHeight;
	wheelRate = roadHeightRate;
end

% The shared part: the forces
suspensionForce = fcn_VD_suspensionForces(bodyHeight - wheelHeight, bodyRate - wheelRate, corner, FigNum=-1);

% This model's own part: the body equation, of a point mass
bodyAcceleration = suspensionForce/corner.BodyMasses - corner.Gravity;
dStatesDt = [bodyRate; bodyAcceleration];

% The wheel, shared again
tireForce = NaN;
if isTireFlexible
	tireForce = fcn_VD_suspensionTireForces(roadHeight - wheelHeight, roadHeightRate - wheelRate, corner, FigNum=-1);
	wheelAcceleration = fcn_VD_suspensionWheelAccelerations(suspensionForce, tireForce, corner, FigNum=-1);
	dStatesDt = [dStatesDt; wheelRate; wheelAcceleration];
end

if nargout > 1
	forces = struct('SuspensionForce', suspensionForce, 'TireForce', tireForce);
end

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
