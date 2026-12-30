function [dStatesDt, forces] = fcn_VD_suspensionHalfCarDerivatives(states, roadHeights, roadHeightRates, corners, body, options)
%% fcn_VD_suspensionHalfCarDerivatives
% The derivatives of a half-car: one stiff body on two wheels. The body moves
% up and down (heave) and turns. Seen from the side, the wheels are the front
% and the rear one and the turn is pitch:
%
%               [        body         ]     height z of its center of mass,
%                 |  |           |  |       angle, mass m, inertia I
%            spring, damper   spring, damper
%                 |  |           |  |
%                (    )         (    )      each wheel: height zt, mass mt
%            ----------- road -----------
%
% Seen from the rear, the same equations hold for the left and the right
% wheel, and the turn is roll. Only the arms differ: how much higher the body
% gets above each wheel, per radian of turn.
%
%      height of the body above a wheel = z + arm*angle
%
%      pitch, positive nose down      : arms = [-a; b], front then rear, with
%                                       a and b the distances from the center
%                                       of mass to the front and rear axle
%      roll, positive right side down : arms = [track/2; -track/2], left
%                                       then right
%
% The forces come from the functions every suspension model shares; the body
% equation is this model's own, two lines instead of the quarter-car's one:
%
%      bodyAcceleration    = sum(suspensionForces)/m - g
%      angularAcceleration = sum(arms.*suspensionForces)/I
%
% A car that rolls may have an anti-roll bar, a spring between its two wheels; its
% forces add to the suspension's.
%
% Angles are taken as small: at 5 degrees, the heights are 0.1% off.
%
% WHEN THE TWO ENDS DO NOT FEEL EACH OTHER: a push F at one wheel moves the body
% above the other one with F*(1/m + arm1*arm2/I). For pitch that is
% F*(1/m - a*b/I), so it is 0 when I = m*a*b. Then each end moves as a
% quarter-car. With a larger I the other end moves the same way, with a smaller
% one the opposite way.
%
% FORMAT:
%
%      [dStatesDt, forces] = fcn_VD_suspensionHalfCarDerivatives(states, roadHeights, roadHeightRates, corners, body, (FigNum=...))
%
% INPUTS:
%
%      states: 8 x 1, [z zDot angle angleDot zt1 zt1Dot zt2 zt2Dot]: heights in
%      m from rest, the angle in rad, and their rates per s.
%
%      roadHeights, roadHeightRates: 2 x 1, the road under each tire now, m
%      from rest, and how fast it changes, m/s (fcn_VD_suspensionRoadMotion).
%
%      corners: the structure from fcn_VD_fillSuspensionCorners, for the two
%      wheels. Its BodyMasses are what each wheel carries at rest.
%
%      body: a structure with fields
%          Mass    : of the body, kg: the sum of corners.BodyMasses
%          Inertia : about its center of mass, for this turn, kg*m^2
%          Arms    : 2 x 1, m, see above
%          AntiRollStiffness : optional, N/m: a bar between the two wheels
%                    (fcn_VD_suspensionAntiRollForces). Default 0, no bar
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      dStatesDt: 8 x 1, each state's rate of change.
%
%      forces: a structure with fields, 2 x 1 in N
%          SuspensionForces : of spring and damper, up on the body, down on
%                             the wheels
%          AntiRollForces   : of the bar, the same way
%          TireForces       : up on the wheels
%
% DEPENDENCIES:
%
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionAntiRollForces
%      fcn_VD_suspensionTireForces
%      fcn_VD_suspensionWheelAccelerations
%
% EXAMPLES:
%
%      % The nose 1 degree down on a level road: which way does it go?
%      corners = fcn_VD_fillSuspensionCorners([370; 242]);
%      body = struct('Mass', 612, 'Inertia', 750, 'Arms', [-1.07; 1.63]);
%      dStatesDt = fcn_VD_suspensionHalfCarDerivatives([0; 0; pi/180; 0; 0; 0; 0; 0], [0; 0], [0; 0], corners, body);
%
%     See the script: script_test_fcn_VD_suspensionHalfCarDerivatives
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionHalfCarDerivatives
%   % * First write (W187)
%   % * An anti-roll bar, for the car that rolls (W191, Q427)

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	states
	roadHeights
	roadHeightRates
	corners
	body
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
	isFinitePair = @(value) isnumeric(value) && isequal(size(value), [2 1]) && all(isfinite(value));
	isPositive = @(value) isnumeric(value) && isscalar(value) && isfinite(value) && value > 0;
	if ~isnumeric(states) || ~isequal(size(states), [8 1]) || ~all(isfinite(states))
		error('fcn_VD_suspensionHalfCarDerivatives:states', 'states must be 8 x 1 and finite: [z; zDot; angle; angleDot; zt1; zt1Dot; zt2; zt2Dot].');
	end
	if ~isFinitePair(roadHeights) || ~isFinitePair(roadHeightRates)
		error('fcn_VD_suspensionHalfCarDerivatives:road', 'roadHeights and roadHeightRates must each be 2 x 1 and finite, in m and m/s.');
	end
	if ~isstruct(corners) || ~isscalar(corners) || ~isfield(corners, 'BodyMasses') || numel(corners.BodyMasses) ~= 2
		error('fcn_VD_suspensionHalfCarDerivatives:corners', 'corners must be the structure from fcn_VD_fillSuspensionCorners, for two wheels.');
	end
	if ~isstruct(body) || ~isscalar(body) || ~all(isfield(body, {'Mass','Inertia','Arms'})) || ~isPositive(body.Mass) || ~isPositive(body.Inertia) || ~isFinitePair(body.Arms)
		error('fcn_VD_suspensionHalfCarDerivatives:body', 'body must be a structure with Mass and Inertia, each more than 0, and Arms, 2 x 1 in m.');
	end
	if isfield(body, 'AntiRollStiffness') && ~isPositive(body.AntiRollStiffness) && ~isequal(body.AntiRollStiffness, 0)
		error('fcn_VD_suspensionHalfCarDerivatives:antiRollStiffness', 'body.AntiRollStiffness must be one number of N/m, 0 (no bar) or more.');
	end
	% What the springs carry at rest must be the body's weight, with its center
	% of mass between the wheels where the arms say
	if abs(sum(corners.BodyMasses) - body.Mass) > 1E-6*body.Mass || abs(sum(body.Arms.*corners.BodyMasses)) > 1E-6*body.Mass*max(abs(body.Arms))
		error('fcn_VD_suspensionHalfCarDerivatives:balance', 'At rest the body must balance on its springs: corners.BodyMasses must add up to body.Mass, and body.Arms.*corners.BodyMasses to 0.');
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
bodyRate = states(2);
angleRate = states(4);
wheelHeights = states([5 7]);
wheelRates = states([6 8]);

% The body right above each wheel
bodyHeights = states(1) + body.Arms*states(3);
bodyRates = bodyRate + body.Arms*angleRate;

% The shared part: the forces, one row per wheel
suspensionForces = fcn_VD_suspensionForces(bodyHeights - wheelHeights, bodyRates - wheelRates, corners, FigNum=-1);
tireForces = fcn_VD_suspensionTireForces(roadHeights - wheelHeights, roadHeightRates - wheelRates, corners, FigNum=-1);
antiRollForces = zeros(2,1);
if isfield(body, 'AntiRollStiffness') && body.AntiRollStiffness > 0
	antiRollForces = fcn_VD_suspensionAntiRollForces(bodyHeights - wheelHeights, body.AntiRollStiffness, FigNum=-1);
end
bodyForces = suspensionForces + antiRollForces;                % up on the body, down on the wheels
wheelAccelerations = fcn_VD_suspensionWheelAccelerations(bodyForces, tireForces, corners, FigNum=-1);

% This model's own part: the body equation, of one stiff body on two springs
bodyAcceleration = sum(bodyForces)/body.Mass - corners.Gravity;
angularAcceleration = sum(body.Arms.*bodyForces)/body.Inertia;

dStatesDt = [bodyRate; bodyAcceleration; angleRate; angularAcceleration; ...
	wheelRates(1); wheelAccelerations(1); wheelRates(2); wheelAccelerations(2)];
if nargout > 1
	forces = struct('SuspensionForces', suspensionForces, 'AntiRollForces', antiRollForces, 'TireForces', tireForces);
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
