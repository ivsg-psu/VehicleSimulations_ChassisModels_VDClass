function [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_dt7dofDerivatives(states, inputs, vehicle, delayedAcceleration, frictionCoefficient, roadProperties, loadTransfer, varargin)
%% fcn_VD_dt7dofDerivatives
% The derivative of the 7-DOF double-track (four-wheel) model with brush
% tires: longitudinal velocity U, lateral velocity V, yaw rate r, and the
% spin speeds of all four wheels, plus the global pose.
%
% It is the same model as fcn_VD_dt7dofModel (Satya Prasad, 2021), with
% the changes made to the single-track model in fcn_VD_st5dofDerivatives
% (W036, D047):
%   * Its inputs (steering and the four wheel torques) are passed in, not
%     built in (the old model always steers one sine wave).
%   * Load transfer uses the acceleration of the previous time step, which
%     is passed in as delayedAcceleration, not kept in global and
%     persistent variables.
%   * Optional aerodynamic drag and rolling resistance (fields
%     AeroDragFactor, RollingResistanceCoefficient; 0 or missing gives
%     exactly the old model).
%   * Wheel slip is limited to -0.99, not -1, so a locked wheel slides
%     with a finite force.
%   * A wheel's normal force is not allowed below zero: when hard
%     cornering would make it negative, the wheel has lifted and makes no
%     force (the old model let it pull the road down).
% Both front wheels steer by the same angle (no Ackermann), as before,
% unless a steering angle is given for each wheel (8-value inputs).
%
% Wheel order everywhere: README C5's [front left; rear left; rear right;
% front right] (FL RL RR FR, W018, D223; before 2026-12-19 it was
% FL FR RL RR: the old order is new([1 4 2 3]), the new is old([1 3 4 2])).
%
% The equations (Pacejka-style brush tire, double track, track width d):
%   wheel velocity  x: U -/+ (d/2) r (left/right),  y: V + a r (front),
%                   V - b r (rear)
%   slip angle      alpha_i = atan(Vy_i / Vx_i) - delta_i
%   wheel slip      kappa_i = (Re_i omega_i - Vw_i) / Vw_i, Vw_i the speed
%                   along the wheel (0 if the wheel moves backward)
%   normal force    static share on grade and bank, plus (if asked) the
%                   longitudinal transfer m ax h / L and the lateral
%                   transfer m ay h / d, split front/rear by b/L and a/L
%   tire force      brush model with combined slip (fcn_VD_dt7dofTireForcesBrush)
%   body            ax = sum(Fx_body)/m - g cos(bank) sin(grade) - drag/m
%                   ay = sum(Fy_body)/m + g sin(bank)
%                   dr/dt = [ (d/2)(-Fx_FL - Fx_RL + Fx_RR + Fx_FR)
%                            + a (Fy_FL + Fy_FR) - b (Fy_RL + Fy_RR) ] / Izz
%   wheels          domega_i/dt = (T_i - Re_i Fx_i) / Iw_i
%   states          dU/dt = ax + r V,  dV/dt = ay - r U
%
% FORMAT:
%
%      [dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_dt7dofDerivatives(states, ...
%          inputs, vehicle, delayedAcceleration, frictionCoefficient, ...
%          roadProperties, loadTransfer, (figNum))
%
% INPUTS:
%
%      states: 10 x 1 column [U; V; r; omegaFL; omegaRL; omegaRR;
%      omegaFR; X; Y; Phi], in m/s, m/s, rad/s, rad/s (x4), m, m, rad.
%      Or 14 x 1, with the lateral ground forces [FyFL; FyRL; FyRR; FyFR]
%      (N) after them: the tires then have a relaxation length (W131),
%      vehicle.TireRelaxationLength (m, 1 x 1 or 4 x 1), and those forces,
%      not the tire model's, move the car. The longitudinal forces do not
%      lag (D261).
%
%      inputs: 5 values [delta, torqueFL, torqueRL, torqueRR, torqueFR]:
%      the front road-wheel steering angle (rad) and the drive (+) or
%      brake (-) torque on each wheel (N-m). Or 8 values [deltaFL,
%      deltaRL, deltaRR, deltaFR, torqueFL, torqueRL, torqueRR, torqueFR]:
%      a steering angle for each wheel, rear wheels included (W018, D220;
%      for example to steer one wheel alone, as
%      fcn_VD_dt7dofCheckWheelOrder does).
%
%      vehicle: the dt7dof parameter structure (old field names), as made
%      by fcn_VD_brushModelParameters(..., Model="dt7dof"): m, Izz, Iw,
%      Re, a, b, L, d, h_cg, Ca, Cx (Iw, Re, Ca, Cx are 4 x 1 [FL; RL; RR;
%      FR] or 1 x 1, per wheel), and optionally AeroDragFactor (N per (m/s)^2) and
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
%      frictionCoefficient: 4 x 1 [FL; RL; RR; FR] (or 1 x 1) tire-road
%      friction, one per wheel.
%
%      roadProperties: structure with grade and bank_angle, in radians.
%
%      loadTransfer: 'both' (longitudinal and lateral), 'longitudinal', or
%      anything else for none (the old model's 'default').
%
%      (OPTIONAL INPUTS)
%
%      figNum: -1 skips the input checks (fast mode). Nothing is plotted.
%
% OUTPUTS:
%
%      dStatesDt: 10 x 1 column, the time derivative of the states.
%
%      acceleration: 7 x 1 [ax; ay; dr/dt; domegaFL/dt; domegaRL/dt;
%      domegaRR/dt; domegaFR/dt], as the old model's global_acceleration
%      (whose wheels were FL FR RL RR); its first two values are the next
%      step's delayedAcceleration.
%
%      tireForce: 4 x 2 [Fx Fy] per wheel, rows [FL; RL; RR; FR] (the
%      order of the states), in N, in each wheel's own frame
%      (Fx along the wheel, forward; Fy to its left): the brush-tire forces
%      these derivatives used (with a relaxation length, Fy is the lagged
%      ground force).
%
%      steadyLateralForce: 4 x 1 [FL; RL; RR; FR], N, the tire model's Fy
%      for this instant's slip; the same as tireForce(:,2) unless the
%      forces lag. dStatesDt has the lagged forces' rates at its end when
%      states has the forces.
%
%      wheelSlip: one per tire, the slip ratio (Re omega - V)/V these
%      derivatives used, limited to -0.99 (locked) to 1.
%
% DEPENDENCIES:
%
%      (none: the formulas are written out here, the same as in
%      fcn_VD_dt7dofWheelVelocities, fcn_VD_dt7dofSlipAngles, fcn_VD_dt7dofWheelSlips,
%      fcn_VD_dt7dofNormalForces, fcn_VD_dt7dofCombinedSlips, fcn_VD_dt7dofTireForcesBrush,
%      fcn_VD_dt7dofWheel2BodyCoordinates, fcn_VD_dt7dofForceEquation,
%      fcn_VD_dt7dofStateEquation and fcn_VD_body2GlobalCoordinatesDerivatives;
%      script_test_fcn_VD_dt7dofDerivatives checks that they agree)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_dt7dofDerivatives
%     for a full test suite, and fcn_VD_dt7dofRK4 to simulate.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * First write (W036, D047), from fcn_VD_dt7dofModel (Satya Prasad,
%   %   2021_07_07): inputs passed in, load-transfer memory passed in (no
%   %   globals), formulas written out in one place, drag and rolling
%   %   resistance added (off when the fields are 0 or missing), wheel
%   %   slip limited to -0.99, normal forces not below zero.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * A third output, tireForce: the wheel-frame [Fx Fy] of each wheel,
%   %   so a run can give out the forces it used (W107). The first two
%   %   outputs are unchanged.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * inputs may have 8 values: a steering angle per wheel, then the
%   %   four torques (W018, D220). 5 values work exactly as before.
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Wheels in README C5's order FL RL RR FR everywhere: states,
%   %   inputs, vehicle per-wheel values, friction, outputs (W018 stages
%   %   2 and 3, D223, D226). Callers reorder with old(:,[1 3 4 2]).
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Lagged lateral forces as four more states: the tire's relaxation
%   %   length (W131, D261); a fourth output, the tire model's own lateral
%   %   force. With 10 states nothing changes, bit for bit.

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Optional friction peak (fields BrushStaticRatio, ...; W138, D265)
%   %   and a fifth output, the wheel slip, for the ABS. Without the fields
%   %   nothing changes, bit for bit.

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Take K columns of states at once (vectorized), as the envelope work
%   needs (Q049).
% - Ackermann steering (inner wheel steers more) as an option.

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
	if ~isnumeric(states) || ~any(numel(states)==[10 14]) || ~iscolumn(states)
		error('fcn_VD_dt7dofDerivatives:states', 'states must be a 10 x 1 column [U; V; r; omegaFL; omegaRL; omegaRR; omegaFR; X; Y; Phi], or 14 x 1 with the lagged lateral forces [FyFL; FyRL; FyRR; FyFR] after it.');
	end
	if numel(states)==14 && ~isfield(vehicle, 'TireRelaxationLength')
		error('fcn_VD_dt7dofDerivatives:relaxation', 'With lagged lateral forces in the states, vehicle needs the field TireRelaxationLength (m).');
	end
	if ~isnumeric(inputs) || ~any(numel(inputs)==[5 8])
		error('fcn_VD_dt7dofDerivatives:inputs', 'inputs must have 5 values [delta, torqueFL, torqueRL, torqueRR, torqueFR] or 8 [deltaFL, deltaRL, deltaRR, deltaFR, torqueFL, torqueRL, torqueRR, torqueFR].');
	end
	requiredFields = {'m','Izz','Iw','Re','a','b','L','d','h_cg','Ca','Cx'};
	missingFields = requiredFields(~isfield(vehicle, requiredFields));
	if ~isempty(missingFields)
		error('fcn_VD_dt7dofDerivatives:vehicle', 'vehicle is missing: %s (make it with fcn_VD_brushModelParameters(..., Model="dt7dof")).', strjoin(missingFields, ', '));
	end
	if 1~=numel(vehicle.Ca) && 4~=numel(vehicle.Ca)
		error('fcn_VD_dt7dofDerivatives:vehicle', 'vehicle.Ca must have one value per wheel (4); a 2-value (per axle) structure is for st5dof.');
	end
	if ~isnumeric(delayedAcceleration) || numel(delayedAcceleration) < 2
		error('fcn_VD_dt7dofDerivatives:delayedAcceleration', 'delayedAcceleration must be [ax; ay].');
	end
	if ~isstruct(roadProperties) || ~all(isfield(roadProperties, {'grade','bank_angle'}))
		error('fcn_VD_dt7dofDerivatives:road', 'roadProperties must have fields grade and bank_angle (rad).');
	end
end

%% Main code starts here
g = 9.81; % m/s^2, as in the old model
U = states(1); V = states(2); r = states(3);
omega = states(4:7);
Phi = states(10);
if numel(inputs)==8
	% A steering angle for each wheel (W018, D220)
	steeringAngle = reshape(inputs(1:4), 4, 1);
	wheelTorque = reshape(inputs(5:8), 4, 1);
else
	delta = inputs(1);
	wheelTorque = reshape(inputs(2:5), 4, 1);
	steeringAngle = [delta; 0; 0; delta];   % the front wheels: FL and FR
end
mu = frictionCoefficient(:).*ones(4,1);
rollingRadius = vehicle.Re(:).*ones(4,1);    % one value per wheel

% Velocity of each wheel, in the body frame: [x y] (fcn_VD_dt7dofWheelVelocities)
halfTrack = 0.5*vehicle.d;
wheelVelocity = [U - halfTrack*r, V + vehicle.a*r; ...   % front left
	U - halfTrack*r, V - vehicle.b*r; ...                % rear left
	U + halfTrack*r, V - vehicle.b*r; ...                % rear right
	U + halfTrack*r, V + vehicle.a*r];                   % front right

% Slip angles (fcn_VD_dt7dofSlipAngles)
slipAngle = atan(wheelVelocity(:,2)./wheelVelocity(:,1)) - steeringAngle;

% Wheel slip (fcn_VD_dt7dofWheelSlips): only while the wheel rolls forward
wheelForwardVelocity = wheelVelocity(:,1).*cos(steeringAngle) + wheelVelocity(:,2).*sin(steeringAngle);
wheelForwardVelocity(0==wheelForwardVelocity) = eps;
wheelSlip = zeros(4,1);
rollingForward = wheelForwardVelocity > 0;
wheelSlip(rollingForward) = (rollingRadius(rollingForward).*omega(rollingForward) ...
	- wheelForwardVelocity(rollingForward))./wheelForwardVelocity(rollingForward);
% Limited to -0.99 (not the old model's -1): the combined slip below
% divides by (1 + wheel slip), so a fully locked wheel gave huge or NaN
% forces. At -0.99 the tire is fully sliding anyway.
wheelSlip = min(max(wheelSlip, -0.99), 1);

% Friction that falls with the sliding speed (optional, W138): higher while
% the patch still grips, so the braking force has a peak (Svendenius 2003,
% eq. 4.14, p. 74; fcn_VD_tireBrushStaticRatio)
if isfield(vehicle, 'BrushStaticRatio')
	slidingSpeedRatios = hypot(wheelSlip, tan(slipAngle));
	mu = mu.*(1 + (vehicle.BrushStaticRatio(:) - 1).*exp(-(slidingSpeedRatios/vehicle.BrushSpeedScale).^vehicle.BrushVelocityExponent));
end

% Normal forces (fcn_VD_dt7dofNormalForces): grade and bank, then load transfer
staticShare = 0.5*vehicle.m*g*cos(roadProperties.bank_angle)*cos(roadProperties.grade)/vehicle.L;
frontStatic = staticShare*(vehicle.b - vehicle.h_cg*tan(roadProperties.grade));
rearStatic  = staticShare*(vehicle.a + vehicle.h_cg*tan(roadProperties.grade));
% (each column below is [FL; RL; RR; FR])
bankTransfer = vehicle.m*g*sin(roadProperties.bank_angle)*(vehicle.h_cg/vehicle.d)*([vehicle.b; vehicle.a; -vehicle.a; -vehicle.b]/vehicle.L);
normalForce = [frontStatic; rearStatic; rearStatic; frontStatic] + bankTransfer;
if strcmpi(loadTransfer,'both') || strcmpi(loadTransfer,'longitudinal')
	normalForce = normalForce + vehicle.m*delayedAcceleration(1)*(vehicle.h_cg/vehicle.L)*[-0.5; 0.5; 0.5; -0.5];
end
if strcmpi(loadTransfer,'both')
	normalForce = normalForce + vehicle.m*delayedAcceleration(2)*(vehicle.h_cg/vehicle.d)*([-vehicle.b; -vehicle.a; vehicle.a; vehicle.b]/vehicle.L);
end
% A wheel cannot pull the road: below zero, it has lifted off
normalForce = max(normalForce, 0);

% Brush tire forces with combined slip (fcn_VD_dt7dofCombinedSlips, fcn_VD_dt7dofTireForcesBrush)
sigmaX = wheelSlip./(wheelSlip + 1);
sigmaY = tan(slipAngle)./(wheelSlip + 1);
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

% Wheel frame to body frame (fcn_VD_dt7dofWheel2BodyCoordinates)
% (With a relaxation length, the ground pushes sideways with the lagged
% force, a state, not with the tire model's force of this instant. It is
% capped at what the friction circle leaves after the longitudinal force,
% which does not lag; the lag's equation has no such limit: Q337 A. A
% wheel off the ground gets no force)
steadyLateralForce = tireForce(:,2);
flagRelaxation = numel(states) == 14;
if flagRelaxation
	largestLateralForce = sqrt(max((mu.*normalForce).^2 - tireForce(:,1).^2, 0));
	tireForce(:,2) = min(max(states(11:14), -largestLateralForce), largestLateralForce);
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

% Force and moment balance (fcn_VD_dt7dofForceEquation)
ax = sum(bodyForce(:,1))/vehicle.m - g*cos(roadProperties.bank_angle)*sin(roadProperties.grade) - resistanceForce/vehicle.m;
ay = sum(bodyForce(:,2))/vehicle.m + g*sin(roadProperties.bank_angle);
% Rows [FL; RL; RR; FR]: left wheels 1 and 2, right 3 and 4; front 1 and 4
dRdt = (halfTrack*(-bodyForce(1,1) - bodyForce(2,1) + bodyForce(3,1) + bodyForce(4,1)) ...
	+ vehicle.a*(bodyForce(1,2) + bodyForce(4,2)) - vehicle.b*(bodyForce(2,2) + bodyForce(3,2)))/vehicle.Izz;
dOmegaDt = (wheelTorque - rollingRadius.*tireForce(:,1))./vehicle.Iw(:);
acceleration = [ax; ay; dRdt; dOmegaDt];

% States (fcn_VD_dt7dofStateEquation) and pose (fcn_VD_body2GlobalCoordinatesDerivatives)
dStatesDt = [ax + r*V; ay - r*U; dRdt; dOmegaDt; ...
	U*cos(Phi) - V*sin(Phi); U*sin(Phi) + V*cos(Phi); r];

% The lagged lateral forces: dF/dt = (|V|/sigma)(F_steady - F), V each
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
