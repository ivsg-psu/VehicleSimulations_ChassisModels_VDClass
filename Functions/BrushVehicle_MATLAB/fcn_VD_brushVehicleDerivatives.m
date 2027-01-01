function [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_brushVehicleDerivatives(states, inputs, vehicle, delayedAcceleration, frictionCoefficient, roadProperties, loadTransfer, wheelLayout, varargin)
%% fcn_VD_brushVehicleDerivatives
% The derivative of a car with brush tires, for any arrangement of wheels:
% the single-track st5dof model (2 wheels) and the double-track dt7dof
% model (4 wheels) are the same equations with a different wheelLayout. The
% states are the car's velocities U, V, r, each wheel's spin speed, and the
% global pose.
%
% fcn_VD_st5dofDerivatives and fcn_VD_dt7dofDerivatives are this function
% with their own layout; use them to work with one model. The solver
% fcn_VD_brushVehicleRK4 calls this one.
%
% The equations, for wheel i at (X_i, Y_i) from the CG:
%   wheel velocity  x: U - Y_i r,  y: V + X_i r
%   slip angle      alpha_i = atan(Vy_i / Vx_i) - delta_i
%   wheel slip      kappa_i = (Re_i omega_i - Vw_i) / Vw_i, Vw_i the speed
%                   along the wheel (0 if the wheel moves backward), held
%                   between -0.99 and 1
%   normal force    static share on grade and bank, plus (if asked) the
%                   transfer front to rear, m ax h / L, and side to side,
%                   m ay h / d, split between the axles by b/L and a/L;
%                   never below zero (a lifted wheel)
%   tire force      brush model with combined slip (fcn_VD_tireBrushForces)
%   body            ax = sum(Fx_body)/m - g cos(bank) sin(grade) - drag/m
%                   ay = sum(Fy_body)/m + g sin(bank)
%                   dr/dt = [sum(X_i Fy_i) - sum(Y_i Fx_i)] / Izz
%   wheels          domega_i/dt = (T_i - Re_i Fx_i) / Iw_i
%   states          dU/dt = ax + r V,  dV/dt = ay - r U
%
% The formulas are written out here, not called, for speed: the solver runs
% them four times per substep. They are those of fcn_VD_wheelsSlipAngles,
% fcn_VD_wheelsSlipRatios, fcn_VD_wheelsNormalForces, fcn_VD_tireBrushForces,
% fcn_VD_wheelsForcesToBody, fcn_VD_wheelsBodyAcceleration and
% fcn_VD_wheelsStateEquation, and the tests of the two models' derivatives
% check that they agree.
%
% FORMAT:
%
%      [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = ...
%          fcn_VD_brushVehicleDerivatives(states, inputs, vehicle, ...
%          delayedAcceleration, frictionCoefficient, roadProperties, ...
%          loadTransfer, wheelLayout, (figNum))
%
% INPUTS:
%
%      (N is the number of wheels: 2 in the order [front; rear], or 4 in
%      README C5's order [FL; RL; RR; FR])
%
%      states: (6 + N) x 1, [U; V; r; each wheel's spin speed; X; Y; Phi];
%      or (6 + 2N) x 1, with each tire's lateral ground force (N) after
%      them: the tires then have a relaxation length (W131); or (6 + 3N) x 1,
%      with each tire's stretch along and across the wheel (no units) after
%      them: slip is then a state, and the car can stand still (W202,
%      fcn_VD_tireSlipStates). A negative torque is then a brake: it works
%      against the wheel's turning, either way, and holds a standing wheel.
%
%      inputs: 1 + N values, [front steering angle, each wheel's torque];
%      or 2N, [each wheel's steering angle, each wheel's torque].
%
%      vehicle, delayedAcceleration, frictionCoefficient, roadProperties:
%      as in fcn_VD_dt7dofDerivatives, one value per wheel where it says so.
%      With slip states, vehicle.TireSlipStates is the structure of
%      fcn_VD_tireSlipStates, with two more fields, N x 1, that the solver
%      keeps: Locked (true: the brake holds the wheel) and SpinDirection
%      (1, 0 or -1, the way the wheel turns, or would turn).
%
%      loadTransfer: 'both' (4 wheels only), 'longitudinal', or 'none'
%      ('default' is an older name for it).
%
%      wheelLayout: from fcn_VD_wheelsLayout(N, vehicle).
%
%      (OPTIONAL INPUTS)
%
%      figNum: -1 skips the input checks (fast mode). Nothing is plotted.
%
% OUTPUTS:
%
%      dStatesDt: the time derivative of the states, the same size.
%
%      acceleration: (3 + N) x 1, [ax; ay; dr/dt; each wheel's domega/dt].
%
%      tireForce: N x 2 [Fx Fy] per wheel, in the wheel's own frame, N.
%
%      steadyLateralForce: N x 1, the tire model's Fy before any relaxation.
%
%      wheelSlip: N x 1, the slip ratios used (with slip states, the stretch
%      along each wheel).
%
% DEPENDENCIES:
%
%      (none: see above)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_brushVehicleDerivatives
%     for a full test suite.
%
% The model was first written by Satya Prasad (2021).
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleDerivatives
%   % * First write (W173, Q391 B): the equations of
%   %   fcn_VD_dt7dofDerivatives, for any wheelLayout, so that they serve
%   %   fcn_VD_st5dofDerivatives too. Same answers as both, bit for bit;
%   %   one rule is new for the single-track car: a wheel's load cannot go
%   %   below zero (it takes about 2 g of braking to reach that)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_brushVehicleDerivatives
%   % * Slip as a state (W202, D383, after SAE 950311): with 6 + 3N states
%   %   the car can start from rest, stop and stand on a hill. With the
%   %   other sizes the answers are unchanged, bit for bit

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Take K columns of states at once (vectorized), as the envelope work
%   needs (Q049).
% - Ackermann steering (inner wheel steers more) as an option.

%% Debugging and Input checks
MAX_NARGIN = 9; % The largest Number of argument inputs to the function
flag_max_speed = 0;
if (nargin==MAX_NARGIN && isequal(varargin{end},-1))
	flag_do_debug = 0;
	flag_check_inputs = 0;
	flag_max_speed = 1;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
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
if 0==flag_max_speed && flag_check_inputs
	narginchk(MAX_NARGIN-1, MAX_NARGIN);
	if ~isstruct(wheelLayout) || ~all(isfield(wheelLayout, {'IsFront','Side','LoadShare','X','Y'}))
		error('fcn_VD_brushVehicleDerivatives:wheelLayout', 'wheelLayout must come from fcn_VD_wheelsLayout.');
	end
	numberOfWheels = numel(wheelLayout.IsFront);
	if ~isnumeric(states) || ~any(numel(states)==[6 + numberOfWheels, 6 + 2*numberOfWheels, 6 + 3*numberOfWheels]) || ~iscolumn(states)
		error('fcn_VD_brushVehicleDerivatives:states', 'states must be a column [U; V; r; each wheel''s spin speed; X; Y; Phi], or that with each tire''s relaxed lateral force, or its two slip states, after it.');
	end
	if numel(states)==6 + 2*numberOfWheels && ~isfield(vehicle, 'TireRelaxationLength')
		error('fcn_VD_brushVehicleDerivatives:relaxation', 'With relaxed lateral forces in the states, vehicle needs the field TireRelaxationLength (m).');
	end
	if numel(states)==6 + 3*numberOfWheels && ~isfield(vehicle, 'TireSlipStates')
		error('fcn_VD_brushVehicleDerivatives:slipStates', 'With slip states, vehicle needs the field TireSlipStates (see fcn_VD_tireSlipStates).');
	end
	if ~isnumeric(inputs) || ~any(numel(inputs)==[1 + numberOfWheels, 2*numberOfWheels])
		error('fcn_VD_brushVehicleDerivatives:inputs', 'inputs must be [front steering, each wheel''s torque] or [each wheel''s steering, each wheel''s torque].');
	end
	requiredFields = {'m','Izz','Iw','Re','a','b','L','h_cg','Ca','Cx'};
	if numberOfWheels==4
		requiredFields{end+1} = 'd';
	end
	missingFields = requiredFields(~isfield(vehicle, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_brushVehicleDerivatives:vehicle', 'vehicle is missing: %s (make it with fcn_VD_brushModelParameters).', strjoin(missingFields, ', '));
	end
	if ~any(numel(vehicle.Ca)==[1 numberOfWheels])
		error('fcn_VD_brushVehicleDerivatives:vehicle', 'vehicle.Ca must have one value, or one per wheel (%d).', numberOfWheels);
	end
	if ~isnumeric(delayedAcceleration) || numel(delayedAcceleration) < 2
		error('fcn_VD_brushVehicleDerivatives:delayedAcceleration', 'delayedAcceleration must be [ax; ay].');
	end
	if ~isstruct(roadProperties) || ~all(isfield(roadProperties, {'grade','bank_angle'}))
		error('fcn_VD_brushVehicleDerivatives:road', 'roadProperties must have fields grade and bank_angle (rad).');
	end
	if ~any(strcmpi(loadTransfer, {'both','longitudinal','none','default'})) || (numberOfWheels==2 && strcmpi(loadTransfer,'both'))
		error('fcn_VD_brushVehicleDerivatives:loadTransfer', 'loadTransfer must be ''both'' (4 wheels only), ''longitudinal'' or ''none''.');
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
g = 9.81; % m/s^2, as in the old model
U = states(1); V = states(2); r = states(3);
N = numel(wheelLayout.X);   % the number of wheels
front = wheelLayout.Front;  % 1 for a front wheel, 0 for a rear one
rear = wheelLayout.Rear;    % the other way round
omega = states(4:3+N);
Phi = states(6+N);
if numel(inputs)==2*N
	% A steering angle for each wheel (W018, D220)
	steeringAngle = reshape(inputs(1:N), N, 1);
	wheelTorque = reshape(inputs(N+1:2*N), N, 1);
else
	wheelTorque = inputs(2:1+N);
	wheelTorque = wheelTorque(:);
	steeringAngle = inputs(1)*front;   % the front wheels only
end
mu = frictionCoefficient(:);         % one value, or one per wheel
rollingRadius = vehicle.Re(:).*ones(N,1);    % one value per wheel
flagSlipStates = numel(states) == 6 + 3*N;   % slip is a state (W202)

% Velocity of each wheel, in the body frame: [x y] (fcn_VD_wheelsVelocities)
wheelVelocity = [U - wheelLayout.Y*r, V + wheelLayout.X*r];

% Slip angles (fcn_VD_wheelsSlipAngles)
slipAngle = atan(wheelVelocity(:,2)./wheelVelocity(:,1)) - steeringAngle;

% Wheel slip (fcn_VD_wheelsSlipRatios): only while the wheel rolls forward
wheelForwardVelocity = wheelVelocity(:,1).*cos(steeringAngle) + wheelVelocity(:,2).*sin(steeringAngle);
wheelForwardVelocity(0==wheelForwardVelocity) = eps;
wheelSlip = zeros(N,1);
rollingForward = wheelForwardVelocity > 0;
wheelSlip(rollingForward) = (rollingRadius(rollingForward).*omega(rollingForward) ...
	- wheelForwardVelocity(rollingForward))./wheelForwardVelocity(rollingForward);
% Limited to -0.99 (not the old model's -1): the combined slip below
% divides by (1 + wheel slip), so a fully locked wheel gave huge or NaN
% forces. At -0.99 the tire is fully sliding anyway.
wheelSlip = min(max(wheelSlip, -0.99), 1);
if flagSlipStates
	wheelSlip = states(7+N:6+2*N);
end

% Friction that falls with the sliding speed (optional, W138): higher while
% the patch still grips, so the braking force has a peak (Svendenius 2003,
% eq. 4.14, p. 74; fcn_VD_tireBrushStaticRatio)
if isfield(vehicle, 'BrushStaticRatio')
	slidingSpeedRatios = hypot(wheelSlip, tan(slipAngle));
	mu = mu.*(1 + (vehicle.BrushStaticRatio(:) - 1).*exp(-(slidingSpeedRatios/vehicle.BrushSpeedScale).^vehicle.BrushVelocityExponent));
end

% Normal forces (fcn_VD_wheelsNormalForces): grade and bank, then load transfer
frontLever = vehicle.b - vehicle.h_cg*tan(roadProperties.grade);
rearLever  = vehicle.a + vehicle.h_cg*tan(roadProperties.grade);
flagTransfer = strcmpi(loadTransfer,'longitudinal');
if N==4
	% Half of each axle's load on each wheel, and the roll moment of the
	% bank and of the sideways acceleration on each axle's two wheels
	flagSideToSide = strcmpi(loadTransfer,'both');
	flagTransfer = flagTransfer || flagSideToSide;
	weightShare = 0.5*vehicle.m*g*cos(roadProperties.bank_angle)*cos(roadProperties.grade)/vehicle.L;
	rollShares = wheelLayout.Side.*(vehicle.b*front + vehicle.a*rear)/vehicle.L;
	normalForce = weightShare*(frontLever*front + rearLever*rear) + vehicle.m*g*sin(roadProperties.bank_angle)*(vehicle.h_cg/vehicle.d)*rollShares;
else
	flagSideToSide = false;
	normalForce = vehicle.m*(g*cos(roadProperties.bank_angle)*cos(roadProperties.grade)/vehicle.L)*[frontLever; rearLever];
end
if flagTransfer
	normalForce = normalForce + vehicle.m*delayedAcceleration(1)*(vehicle.h_cg/vehicle.L)*wheelLayout.FrontToRear;
end
if flagSideToSide
	normalForce = normalForce - vehicle.m*delayedAcceleration(2)*(vehicle.h_cg/vehicle.d)*rollShares;
end
% A wheel cannot pull the road: below zero, it has lifted off
normalForce = max(normalForce, 0);

% Brush tire forces with combined slip (fcn_VD_tireBrushCombinedSlips, fcn_VD_tireBrushForces)
if flagSlipStates
	[sigmaX, sigmaY, dSlipStatesDt] = fcn_INTERNAL_stretchedTires(states(7+N:6+2*N), states(7+2*N:6+3*N), ...
		wheelForwardVelocity, wheelVelocity(:,2).*cos(steeringAngle) - wheelVelocity(:,1).*sin(steeringAngle), ...
		rollingRadius.*omega, mu.*normalForce, normalForce, vehicle);
else
	sigmaX = wheelSlip./(wheelSlip + 1);
	sigmaY = tan(slipAngle)./(wheelSlip + 1);
end
sigma = sqrt(sigmaX.^2 + sigmaY.^2);
sigma(0==sigma) = eps;
Psi = sqrt((vehicle.Cx(:).*sigmaX).^2 + (vehicle.Ca(:).*sigmaY).^2)./max(abs(3*mu.*normalForce), realmin);
Psi(1<=Psi) = 1;
adhesionX = vehicle.Cx(:).*sigmaX.*((1-Psi).^2);
adhesionY = -vehicle.Ca(:).*sigmaY.*((1-Psi).^2);
slidingNormal = normalForce.*(Psi.^2).*(3-2*Psi);
slidingX = (sigmaX./sigma).*mu.*slidingNormal;
slidingY = -(sigmaY./sigma).*mu.*slidingNormal;
tireForce = [adhesionX + slidingX, adhesionY + slidingY];   % wheel frame [Fx Fy]

% Wheel frame to body frame (fcn_VD_wheelsForcesToBody)
% (With a relaxation length, the ground pushes sideways with the lagged
% force, a state, not with the tire model's force of this instant. It is
% capped at what the friction circle leaves after the longitudinal force,
% which does not lag; the lag's equation has no such limit: Q337 A. A
% wheel off the ground gets no force)
steadyLateralForce = tireForce(:,2);
flagRelaxation = numel(states) == 6 + 2*N;
if flagRelaxation
	largestLateralForce = sqrt(max((mu.*normalForce).^2 - tireForce(:,1).^2, 0));
	tireForce(:,2) = min(max(states(7+N:6+2*N), -largestLateralForce), largestLateralForce);
end
bodyForce = [tireForce(:,1).*cos(steeringAngle) - tireForce(:,2).*sin(steeringAngle), ...
	tireForce(:,1).*sin(steeringAngle) + tireForce(:,2).*cos(steeringAngle)];

% Drag and rolling resistance (not in the old model; 0 if not given)
resistanceForce = 0;
if isfield(vehicle,'AeroDragFactor')
	resistanceForce = resistanceForce + vehicle.AeroDragFactor*U*abs(U);
end
if isfield(vehicle,'RollingResistanceCoefficient') && U > 0
	resistanceForce = resistanceForce + vehicle.RollingResistanceCoefficient*vehicle.m*g;
end
if flagSlipStates && isfield(vehicle,'RollingResistanceCoefficient')
	% Against the motion either way, and fading out below 0.05 m/s, so that
	% it does not push a standing car
	resistanceForce = vehicle.RollingResistanceCoefficient*vehicle.m*g*min(max(U/0.05, -1), 1);
	if isfield(vehicle,'AeroDragFactor')
		resistanceForce = resistanceForce + vehicle.AeroDragFactor*U*abs(U);
	end
end

% Force and moment balance (fcn_VD_wheelsBodyAcceleration)
ax = sum(bodyForce(:,1))/vehicle.m - g*cos(roadProperties.bank_angle)*sin(roadProperties.grade) - resistanceForce/vehicle.m;
ay = sum(bodyForce(:,2))/vehicle.m + g*sin(roadProperties.bank_angle);
if N==4
	% The right wheels' forward forces turn the car left, the left wheels'
	% to the right, each at half the track width
	yawMoment = 0.5*vehicle.d*sum(-wheelLayout.Side.*bodyForce(:,1)) ...
		+ vehicle.a*sum(front.*bodyForce(:,2)) - vehicle.b*sum(rear.*bodyForce(:,2));
else
	yawMoment = vehicle.a*bodyForce(1,2) - vehicle.b*bodyForce(2,2);
end
dRdt = yawMoment/vehicle.Izz;
if flagSlipStates
	% A negative torque is a brake: against the wheel's turning, or holding it
	brakeTorque = max(-wheelTorque, 0);
	dOmegaDt = (max(wheelTorque, 0) - brakeTorque.*vehicle.TireSlipStates.SpinDirection - rollingRadius.*tireForce(:,1))./vehicle.Iw(:);
	dOmegaDt(vehicle.TireSlipStates.Locked) = 0;
else
	dOmegaDt = (wheelTorque - rollingRadius.*tireForce(:,1))./vehicle.Iw(:);
end
acceleration = [ax; ay; dRdt; dOmegaDt];

% States (fcn_VD_wheelsStateEquation) and pose (fcn_VD_body2GlobalCoordinatesDerivatives)
dStatesDt = [ax + r*V; ay - r*U; dRdt; dOmegaDt; ...
	U*cos(Phi) - V*sin(Phi); U*sin(Phi) + V*cos(Phi); r];

% The lagged lateral forces: dF/dt = (|V|/sigma)(F_steady - F), V each
% wheel's rolling speed (fcn_VD_tireRelaxation)
if flagRelaxation
	dStatesDt = [dStatesDt; abs(wheelForwardVelocity)./vehicle.TireRelaxationLength(:).*(steadyLateralForce - tireForce(:,2))];
end
if flagSlipStates
	dStatesDt = [dStatesDt; dSlipStatesDt];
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

%% fcn_INTERNAL_stretchedTires
function [sigmaX, sigmaY, dSlipStatesDt] = fcn_INTERNAL_stretchedTires(stretchX, stretchY, forwardSpeed, sidewaysSpeed, treadSpeed, frictionForce, normalForce, vehicle)
% Tires whose slip is a state (fcn_VD_tireSlipStates has the equations and
% their source): the slips to give the brush tire, and the rates of the two
% stretches
g = 9.81;
settings = vehicle.TireSlipStates;
Ca = vehicle.Ca(:); Cx = vehicle.Cx(:);
slidingSpeed = treadSpeed - forwardSpeed;

% What undoes the stretch: rolling, or sliding once friction holds no more
% (the brush tire slides fully where hypot(Cx sigmaX, Ca sigmaY) = 3 mu Fz;
% 1 N keeps a lifted wheel from dividing by zero)
relaxingSpeed = max(abs(treadSpeed), hypot(Cx.*slidingSpeed, Ca.*sidewaysSpeed)./max(3*frictionForce, 1));

% Where that would be too fast for the time step, over a longer distance;
% the stretch it settles to is the same
fastestRate = 1/settings.LongestStep;
lengthX = max(settings.LongitudinalLength, relaxingSpeed/fastestRate);
lengthY = max(settings.LateralLength, relaxingSpeed/fastestRate);
stretchXRate = (slidingSpeed - relaxingSpeed.*stretchX)./lengthX;
stretchYRate = (sidewaysSpeed - relaxingSpeed.*stretchY)./lengthY;
dSlipStatesDt = [stretchXRate; stretchYRate];

% Damping, as a part of the stretch. Along the wheel: of the whole car if the
% brake holds the wheel, of the wheel alone if it can turn. Across it: of
% the car, fading out above a tread speed of about 1 m/s, where rolling
% itself damps the motion. (Time = 2 x damping ratio / natural frequency)
% Both fade out above a sliding speed of 0.15 m/s. Only the spring's own
% motion counts, not what sliding undoes: that part would turn a sliding
% tire's force around each time its load drops
timeX = 2*settings.WheelDampingRatio./sqrt(Cx.*vehicle.Re(:).^2./(vehicle.Iw(:).*settings.LongitudinalLength));
timeXLocked = 2*settings.DampingRatio./sqrt(g*Cx./(max(normalForce, 1).*settings.LongitudinalLength));
timeX = timeX.*ones(size(treadSpeed));
timeX(settings.Locked) = timeXLocked(settings.Locked);
timeY = 2*settings.DampingRatio./sqrt(g*Ca./(max(normalForce, 1).*settings.LateralLength))./(1 + treadSpeed.^2);
notSliding = 1./(1 + (slidingSpeed.^2 + sidewaysSpeed.^2)/0.15^2);
sigmaX = stretchX + notSliding.*timeX.*(slidingSpeed - abs(treadSpeed).*stretchX)./settings.LongitudinalLength;
sigmaY = stretchY + notSliding.*timeY.*(sidewaysSpeed - abs(treadSpeed).*stretchY)./settings.LateralLength;
end % Ends fcn_INTERNAL_stretchedTires
