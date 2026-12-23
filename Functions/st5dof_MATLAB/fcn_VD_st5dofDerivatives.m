function [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_st5dofDerivatives(states, inputs, vehicle, delayedAcceleration, frictionCoefficient, roadProperties, loadTransfer, varargin)
%% fcn_VD_st5dofDerivatives
% The derivative of the 5-DOF single-track (bicycle) model with brush
% tires: longitudinal velocity U, lateral velocity V, yaw rate r, and the
% spin speeds of the front and rear wheels, plus the global pose.
%
% It is the same model as fcn_VD_st5dofModel (Satya Prasad, 2021), with
% two changes that make it usable on its own (W036, D047):
%   * Its inputs (steering and wheel torques) are passed in, not built in
%     (the old model always steers one sine wave with a constant torque).
%   * Load transfer uses the acceleration of the previous time step, which
%     is passed in as delayedAcceleration, not kept in global and
%     persistent variables. So any solver can call it, any number of runs
%     can share a MATLAB, and the caller can see and restart that memory.
% It also adds aerodynamic drag and rolling resistance, if the vehicle
% structure has them (fields AeroDragFactor, RollingResistanceCoefficient;
% both 0 or missing gives exactly the old model).
%
% The equations (Pacejka-style brush tire, single track):
%   slip angle   alpha_i = atan(Vy_i / U) - delta_i,  Vy = [V + a r; V - b r]
%   wheel slip   kappa_i = (Re_i omega_i - Vx_i) / Vx_i   (Vx_i = speed
%                along the wheel; kappa = 0 if the wheel moves backward;
%                limited to -0.99 to 1: the old model's -1, a locked
%                wheel, divided by zero in the combined slip)
%   normal force Fz = static share on grade and bank, plus (if
%                'longitudinal') m ax h / L moved from rear to front
%   tire force   brush model with combined slip (fcn_VD_st5dofTireForcesBrush)
%   body         ax = sum(Fx_body)/m - g cos(bank) sin(grade) - drag/m
%                ay = sum(Fy_body)/m + g sin(bank)
%                dr/dt = (a Fy_front - b Fy_rear) / Izz
%   wheels       domega_i/dt = (T_i - Re_i Fx_i) / Iw_i
%   states       dU/dt = ax + r V,  dV/dt = ay - r U
%
% FORMAT:
%
%      [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_st5dofDerivatives(states, ...
%          inputs, vehicle, delayedAcceleration, frictionCoefficient, ...
%          roadProperties, loadTransfer, (figNum))
%
% INPUTS:
%
%      states: 8 x 1 column [U; V; r; omegaFront; omegaRear; X; Y; Phi],
%      in m/s, m/s, rad/s, rad/s, rad/s, m, m, rad. Or 10 x 1, with the
%      lateral ground forces [FyFront; FyRear] (N) after them: the tires
%      then have a relaxation length (W131), vehicle.TireRelaxationLength
%      (m, 1 x 1 or 2 x 1), and those forces, not the tire model's, move
%      the car. The longitudinal forces do not relax (D261).
%
%      inputs: 3 values [delta, torqueFront, torqueRear]: the front
%      road-wheel steering angle (rad) and the drive (+) or brake (-)
%      torque on each axle (N-m).
%
%      vehicle: the st5dof parameter structure (old field names), as made
%      by fcn_VD_brushModelParameters: m, Izz, Iw, Re, a, b, L,
%      h_cg, Ca, Cx (Iw, Re, Ca, Cx are 2 x 1 or 1 x 1, per axle), and
%      optionally AeroDragFactor (N per (m/s)^2) and
%      RollingResistanceCoefficient.
%
%      Optional fields BrushStaticRatio (one per tire), BrushSpeedScale and
%      BrushVelocityExponent, all from fcn_VD_tireBrushStaticRatio: the
%      friction then falls with the sliding speed, so braking has a peak
%      (W138). Without them the friction is constant, as before.
%
%      delayedAcceleration: 2 x 1 [ax; ay] of the previous time step, in
%      m/s^2, for the load transfer. Use [0; 0] at the start.
%
%      frictionCoefficient: 2 x 1 (or 1 x 1) tire-road friction, [front;
%      rear].
%
%      roadProperties: structure with grade and bank_angle, in radians.
%
%      loadTransfer: 'longitudinal' (load moves forward when braking) or
%      anything else for none (the old model's 'default').
%
%      (OPTIONAL INPUTS)
%
%      figNum: -1 skips the input checks (fast mode). Nothing is plotted.
%
% OUTPUTS:
%
%      dStatesDt: 8 x 1 column, the time derivative of the states.
%
%      acceleration: 5 x 1 [ax; ay; dr/dt; domegaFront/dt; domegaRear/dt],
%      the same as the old model's global_acceleration; its first two
%      values are the next step's delayedAcceleration.
%
%      tireForce: 2 x 2 [Fx Fy] per axle, rows [front; rear], in N, in
%      each wheel's own frame (Fx along the wheel, forward; Fy to its
%      left): the brush-tire forces these derivatives used (with a
%      relaxation length, Fy is the relaxed ground force).
%
%      steadyLateralForce: 2 x 1 [front; rear], N, the tire model's Fy for
%      this instant's slip; the same as tireForce(:,2) unless the forces
%      relax. dStatesDt has the relaxed forces' rates at its end when states
%      has the forces.
%
%      wheelSlip: one per tire, the slip ratio (Re omega - V)/V these
%      derivatives used, limited to -0.99 (locked) to 1.
%
% DEPENDENCIES:
%
%      (none: the formulas are written out here, the same as in
%      fcn_VD_st5dofSlipAngles, fcn_VD_st5dofWheelSlips, fcn_VD_st5dofNormalForces,
%      fcn_VD_st5dofCombinedSlips, fcn_VD_st5dofTireForcesBrush,
%      fcn_VD_st5dofWheel2BodyCoordinates, fcn_VD_st5dofForceEquation,
%      fcn_VD_st5dofStateEquation and fcn_VD_body2GlobalCoordinatesDerivatives;
%      script_test_fcn_VD_st5dofDerivatives checks that they agree)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_st5dofDerivatives
%     for a full test suite, and fcn_VD_st5dofRK4 to simulate.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * First write (W036, D047), from fcn_VD_st5dofModel (Satya Prasad,
%   %   2021_08_13): inputs passed in, load-transfer memory passed in (no
%   %   globals), formulas written out in one place, drag and rolling
%   %   resistance added (off when the fields are 0 or missing).
%   %   Wheel slip limited to -0.99, not -1, so a locked wheel gives a
%   %   sliding force instead of NaN (the old model's only other
%   %   difference).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * A third output, tireForce: the wheel-frame [Fx Fy] of each axle,
%   %   so a run can give out the forces it used (W107). The first two
%   %   outputs are unchanged.
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * Lagged lateral forces as two more states: the tire's relaxation
%   %   length (W131, D261); a fourth output, the tire model's own lateral
%   %   force. With 8 states nothing changes, bit for bit.

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * Optional friction peak (fields BrushStaticRatio, ...; W138, D265)
%   %   and a fifth output, the wheel slip, for the ABS. Without the fields
%   %   nothing changes, bit for bit.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Take K columns of states at once (vectorized), as the envelope work
%   needs (Q049).

%% Debugging and Input checks
MAX_NARGIN = 8; % The largest Number of argument inputs to the function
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

if 0==flag_max_speed && flag_check_inputs
	narginchk(MAX_NARGIN-1, MAX_NARGIN);
	if ~isnumeric(states) || ~any(numel(states)==[8 10]) || ~iscolumn(states)
		error('fcn_VD_st5dofDerivatives:states', 'states must be an 8 x 1 column [U; V; r; omegaF; omegaR; X; Y; Phi], or 10 x 1 with the relaxed lateral forces [FyF; FyR] after it.');
	end
	if numel(states)==10 && ~isfield(vehicle, 'TireRelaxationLength')
		error('fcn_VD_st5dofDerivatives:relaxation', 'With relaxed lateral forces in the states, vehicle needs the field TireRelaxationLength (m).');
	end
	if ~isnumeric(inputs) || numel(inputs)~=3
		error('fcn_VD_st5dofDerivatives:inputs', 'inputs must have 3 values [delta, torqueFront, torqueRear].');
	end
	requiredFields = {'m','Izz','Iw','Re','a','b','L','h_cg','Ca','Cx'};
	missingFields = requiredFields(~isfield(vehicle, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_st5dofDerivatives:vehicle', 'vehicle is missing: %s (make it with fcn_VD_brushModelParameters).', strjoin(missingFields, ', '));
	end
	if ~isnumeric(delayedAcceleration) || numel(delayedAcceleration) < 2
		error('fcn_VD_st5dofDerivatives:delayedAcceleration', 'delayedAcceleration must be [ax; ay].');
	end
	if ~isstruct(roadProperties) || ~all(isfield(roadProperties, {'grade','bank_angle'}))
		error('fcn_VD_st5dofDerivatives:road', 'roadProperties must have fields grade and bank_angle (rad).');
	end
end

%% Main code starts here
g = 9.81; % m/s^2, as in the old model
U = states(1); V = states(2); r = states(3);
omega = states(4:5);
Phi = states(8);
delta = inputs(1);
wheelTorque = [inputs(2); inputs(3)];
steeringAngle = [delta; 0];
mu = frictionCoefficient(:);

% Velocity of each axle's wheel, in the body frame: [x y]
wheelVelocity = [U, V + vehicle.a*r; U, V - vehicle.b*r];

% Slip angles (fcn_VD_st5dofSlipAngles)
slipAngle = atan(wheelVelocity(:,2)./wheelVelocity(:,1)) - steeringAngle;

% Wheel slip (fcn_VD_st5dofWheelSlips): only while the wheel rolls forward
wheelForwardVelocity = wheelVelocity(:,1).*cos(steeringAngle) + wheelVelocity(:,2).*sin(steeringAngle);
wheelForwardVelocity(0==wheelForwardVelocity) = eps;
rollingRadius = vehicle.Re(:).*ones(2,1);    % one value per axle
wheelSlip = zeros(2,1);
rollingForward = wheelForwardVelocity > 0;
wheelSlip(rollingForward) = (rollingRadius(rollingForward).*omega(rollingForward) ...
	- wheelForwardVelocity(rollingForward))./wheelForwardVelocity(rollingForward);
% Limited to -0.99 (not the old model's -1): the combined slip below
% divides by (1 + wheel slip), so a fully locked wheel (-1) gave
% infinities and NaN forces. At -0.99 the tire is fully sliding anyway.
wheelSlip = min(max(wheelSlip, -0.99), 1);

% Friction that falls with the sliding speed (optional, W138): higher while
% the patch still grips, so the braking force has a peak (Svendenius 2003,
% eq. 4.14, p. 74; fcn_VD_tireBrushStaticRatio)
if isfield(vehicle, 'BrushStaticRatio')
	slidingSpeedRatios = hypot(wheelSlip, tan(slipAngle));
	mu = mu.*(1 + (vehicle.BrushStaticRatio(:) - 1).*exp(-(slidingSpeedRatios/vehicle.BrushSpeedScale).^vehicle.BrushVelocityExponent));
end

% Normal forces (fcn_VD_st5dofNormalForces): grade and bank, then load transfer
staticShare = g*cos(roadProperties.bank_angle)*cos(roadProperties.grade)/vehicle.L;
normalForce = vehicle.m*staticShare*[vehicle.b - vehicle.h_cg*tan(roadProperties.grade); ...
	vehicle.a + vehicle.h_cg*tan(roadProperties.grade)];
if strcmpi(loadTransfer,'longitudinal')
	normalForce = normalForce + vehicle.m*delayedAcceleration(1)*(vehicle.h_cg/vehicle.L)*[-1; 1];
end

% Brush tire forces with combined slip (fcn_VD_st5dofCombinedSlips, fcn_VD_st5dofTireForcesBrush)
sigmaX = wheelSlip./(wheelSlip + 1);
sigmaY = tan(slipAngle)./(wheelSlip + 1);
sigma = sqrt(sigmaX.^2 + sigmaY.^2);
sigma(0==sigma) = eps;
Psi = sqrt((vehicle.Cx(:).*sigmaX).^2 + (vehicle.Ca(:).*sigmaY).^2)./abs(3*mu.*normalForce);
Psi(1<=Psi) = 1;
adhesionX = vehicle.Cx(:).*sigmaX.*((1-Psi).^2);
adhesionY = -vehicle.Ca(:).*sigmaY.*((1-Psi).^2);
slidingNormal = normalForce.*(Psi.^2).*(3-2*Psi);
slidingX = (sigmaX./sigma).*mu.*slidingNormal;
slidingY = -(sigmaY./sigma).*mu.*slidingNormal;
tireForce = [adhesionX + slidingX, adhesionY + slidingY];   % wheel frame [Fx Fy]

% Wheel frame to body frame (fcn_VD_st5dofWheel2BodyCoordinates)
% (With a relaxation length, the ground pushes sideways with the relaxed
% force, a state, not with the tire model's force of this instant. It is
% capped at what the friction circle leaves after the longitudinal force,
% which does not relax; the relaxation equation has no such limit: Q337 A)
steadyLateralForce = tireForce(:,2);
flagRelaxation = numel(states) == 10;
if flagRelaxation
	largestLateralForce = sqrt(max((mu.*max(normalForce, 0)).^2 - tireForce(:,1).^2, 0));
	tireForce(:,2) = min(max(states(9:10), -largestLateralForce), largestLateralForce);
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

% Force and moment balance (fcn_VD_st5dofForceEquation)
ax = sum(bodyForce(:,1))/vehicle.m - g*cos(roadProperties.bank_angle)*sin(roadProperties.grade) - resistanceForce/vehicle.m;
ay = sum(bodyForce(:,2))/vehicle.m + g*sin(roadProperties.bank_angle);
dRdt = (vehicle.a*bodyForce(1,2) - vehicle.b*bodyForce(2,2))/vehicle.Izz;
dOmegaDt = (wheelTorque - rollingRadius.*tireForce(:,1))./vehicle.Iw(:);
acceleration = [ax; ay; dRdt; dOmegaDt];

% States (fcn_VD_st5dofStateEquation) and pose (fcn_VD_body2GlobalCoordinatesDerivatives)
dStatesDt = [ax + r*V; ay - r*U; dRdt; dOmegaDt; ...
	U*cos(Phi) - V*sin(Phi); U*sin(Phi) + V*cos(Phi); r];

% The relaxed lateral forces: dF/dt = (|V|/sigma)(F_steady - F), V each
% wheel's rolling speed (fcn_VD_tireRelaxation)
if flagRelaxation
	dStatesDt = [dStatesDt; abs(wheelForwardVelocity)./vehicle.TireRelaxationLength(:).*(steadyLateralForce - tireForce(:,2))];
end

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
