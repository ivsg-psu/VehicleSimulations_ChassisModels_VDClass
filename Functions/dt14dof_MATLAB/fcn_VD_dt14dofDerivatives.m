function [dStatesDt, forces] = fcn_VD_dt14dofDerivatives(states, inputs, roadHeights, roadHeightRates, car, options)
%% fcn_VD_dt14dofDerivatives
% The derivatives of the four-wheel car on its suspension, dt14dof: one stiff
% body on four springs, dampers, wheels and brush tires. It drives, steers,
% heaves, rolls and pitches: 14 degrees of freedom, order 21 (24 with its place
% on the map).
%
% The forces come from functions that other models use too: springs, dampers and
% the tires' push from the ground are the half-cars', the tires' grip is
% dt7dof's. The equations of motion are this model's own. Their derivation, with
% a free body diagram of each mass, is in
% Documents/Documentation_VDClass_FourWheelSuspension.md, sections 2 and 3.
%
% THE CAR'S AXES TURN with the yaw rate r, so the accelerations over the ground
% are dU/dt - r*V and dV/dt + r*U, not dU/dt and dV/dt alone. The terms r*V and
% r*U stand in four equations, since the same accelerations pitch and roll the
% body. With m the whole car's mass, hc the height of its center of mass, X and
% Y the tires' forces along the car and to its left, S the suspension's forces:
%
%      across and roll, solved together:
%          [  m     -m*hc ] [ dV/dt     ]   [ sum(Y) - m*r*U                          ]
%          [ -m*hc   Jx   ] [ rollAcc   ] = [ m*hc*r*U + m*g*hc*roll + sum(y.*S)      ]
%
%      along and pitch, solved together:
%          [  m      m*hc ] [ dU/dt     ]   [ sum(X) + m*r*V                          ]
%          [  m*hc   Jy   ] [ pitchAcc  ] = [ m*hc*r*V + m*g*hc*pitch - sum(x.*S)     ]
%
%      yaw    Izz*dr/dt    = sum(x.*Y - y.*X)
%      heave  mb*zAcc      = sum(S) - mb*g
%      wheel  mt*ztAcc     = N - S - mt*g        up and down, each wheel
%             Iw*dOmega/dt = T - Re*Fx           its spin
%
% Jx and Jy are the inertias of body and wheels about an axis on the ground.
%
% THE SWING ARMS, if the car has them (ArmPivots in fcn_VD_dt14dofParameters), add
% one more force to S at each wheel, in proportion to its tire's force X along the
% car: -ratio*X in front and ratio*X at the rear, up on the body and down on the
% wheel. The ratio is the braking one while X points backward, and the driving one
% while it points forward. It stays the same while the suspension moves; a real
% arm's changes a little, most of all a short one's. Derivation: section 3.5.
%
% THE ROLL AXIS: with an axle's roll center at the height h (RollCenterHeights), its
% arms also push the body by -(h/y)*Y at each wheel, Y the tire's force to the
% left. The springs then hold less of the rolling moment. The same arms move the
% tire sideways as its wheel goes up and down: at -(h/y) times the rate at which
% the spring gets longer, which adds to the slip angle. The height stays fixed; a
% real roll center moves as the car leans. Derivation: section 3.6.
%
% TIRES THAT MUST ROLL TO BUILD UP FORCE: with 28 states, the last four are the
% side forces on the ground. Each follows the tire model's force over a rolling
% distance, the relaxation length sigma:
%
%      dF/dt = (rolling speed/sigma)*(F_steady - F)
%
% as in dt7dof. F is the push of the tire's bent sidewalls, and the road can only
% hold it up to sqrt((friction*load)^2 - Fx^2). Where the load drops below that,
% the tread slips and the sidewalls spring back, so F falls at once; in the air it
% is 0. When the load returns, F does not: the tire must roll to bend them again.
% Section 3.7.
%
% WHAT IS LEFT OUT:
% products of two rates, camber, and drag and rolling resistance, even when the
% vehicle structure has values for them.
%
% FORMAT:
%
%      [dStatesDt, forces] = fcn_VD_dt14dofDerivatives(states, inputs, ...
%          roadHeights, roadHeightRates, car, (FrictionCoefficient=...), (FigNum=...))
%
% INPUTS:
%
%      states: 24 x 1, in the order of fcn_VD_getStateNames("dt14dof"):
%      [X Y Phi | U V r | omegaFL omegaRL omegaRR omegaFR | z zDot roll rollRate
%      pitch pitchRate | zFL zFLDot zRL zRLDot zRR zRRDot zFR zFRDot]. Heights
%      are from rest. Roll is positive right side down, pitch nose down, yaw to
%      the left (README C1, C2).
%      Or 28 x 1, with each tire's side force on the ground after them, N, in the
%      wheel's own frame: the tires then have a relaxation length,
%      car.Vehicle.TireRelaxationLength (m, one or one per tire).
%
%      inputs: 5 values, [front steering angle (rad), each wheel's torque
%      (N*m)]; or 8, [each wheel's steering angle, each wheel's torque].
%
%      roadHeights, roadHeightRates: 4 x 1, the road under each tire now, m from
%      rest, and how fast it changes, m/s (fcn_VD_suspensionRoadMotion).
%
%      car: the structure from fcn_VD_dt14dofParameters.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FrictionCoefficient: of the road, one value or 4 x 1. Default 0.75, as in
%      fcn_VD_dt7dofRK4.
%
%      FigNum: this function has no plot; -1 is fast mode, which skips the
%      input checks. Default [].
%
% OUTPUTS:
%
%      dStatesDt: as many as states, each state's rate of change.
%
%      forces: a structure with fields, 4 x 1 in N unless noted
%          SuspensionForces  : of spring and damper, up on the body, down on
%                              the wheels
%          AntiRollForces    : of the bars, the same way
%          ArmForces         : of the arms, the same way; 0 without them
%          TireForces        : up on the wheels, 0 in the air
%          LongitudinalForces, LateralForces : of the tires, along each wheel
%                              and to its left
%          LateralForcesSteady : only with 28 states: what the tire model gives
%                              at once; LateralForces is then the force on the ground
%          SlipAngles        : rad
%          SlipRatios        : no unit
%          Acceleration      : 1 x 2, m/s^2, along the car and to its left, of
%                              the point on the ground below it
%
% DEPENDENCIES:
%
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionAntiRollForces
%      fcn_VD_suspensionTireForces
%      fcn_VD_suspensionWheelAccelerations
%      fcn_VD_wheelsSlipAngles
%      fcn_VD_wheelsSlipRatios
%      fcn_VD_tireBrushForces
%      fcn_VD_wheelsForcesToBody
%
% EXAMPLES:
%
%      % 20 m/s, straight ahead on a level road, and the wheels just steered 1 degree
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      car = fcn_VD_dt14dofParameters(vehicleParameters);
%      states = zeros(24,1); states(4) = 20; states(7:10) = 20./car.Vehicle.Re;
%      dStatesDt = fcn_VD_dt14dofDerivatives(states, [pi/180 0 0 0 0], zeros(4,1), zeros(4,1), car);
%
%     See the script: script_test_fcn_VD_dt14dofDerivatives
%     for a full test suite.
%
% This function was written on 2026_12_30 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofDerivatives
%   % * First write (W156, D347 to D350)
%   % * Header only: what the height of the roll axis changes (D351)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt14dofDerivatives
%   % * Added the forces of the swing arms, when the car has them (W157)
%   % * Added the roll axis: roll centers above the road (W197)
%   % * With 28 states, the tires have a relaxation length (W194). With 24, the
%   %   answers are the same as before, bit for bit

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	states
	inputs
	roadHeights
	roadHeightRates
	car
	options.FrictionCoefficient = 0.75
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
	isFiniteFour = @(value) isnumeric(value) && isequal(size(value), [4 1]) && all(isfinite(value));
	if ~isnumeric(states) || ~iscolumn(states) || ~any(numel(states) == [24 28]) || ~all(isfinite(states))
		error('fcn_VD_dt14dofDerivatives:states', 'states must be 24 x 1 and finite, in the order of fcn_VD_getStateNames("dt14dof"), or 28 x 1 with each tire''s side force after them.');
	end
	if ~isnumeric(inputs) || ~any(numel(inputs) == [5 8]) || ~all(isfinite(inputs(:)))
		error('fcn_VD_dt14dofDerivatives:inputs', 'inputs must be [front steering, each wheel''s torque] (5 values) or [each wheel''s steering, each wheel''s torque] (8), finite.');
	end
	if ~isFiniteFour(roadHeights) || ~isFiniteFour(roadHeightRates)
		error('fcn_VD_dt14dofDerivatives:road', 'roadHeights and roadHeightRates must each be 4 x 1 and finite, in m and m/s.');
	end
	if ~isstruct(car) || ~isscalar(car) || ~all(isfield(car, {'Vehicle','Layout','Corners','Body'}))
		error('fcn_VD_dt14dofDerivatives:car', 'car must be the structure from fcn_VD_dt14dofParameters.');
	end
	if numel(states) == 28 && ~isfield(car.Vehicle, 'TireRelaxationLength')
		error('fcn_VD_dt14dofDerivatives:relaxation', 'With side forces in the states, car.Vehicle needs the field TireRelaxationLength, in m (fcn_VD_tireRelaxationLength).');
	end
	friction = options.FrictionCoefficient;
	if ~isnumeric(friction) || ~(isscalar(friction) || isequal(size(friction), [4 1])) || ~all(isfinite(friction)) || any(friction <= 0)
		error('fcn_VD_dt14dofDerivatives:frictionCoefficient', 'FrictionCoefficient must be more than 0: one value, or 4 x 1.');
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
vehicle = car.Vehicle;
corners = car.Corners;
body = car.Body;
x = car.Layout.X;                           % each wheel's place from the center of mass:
y = car.Layout.Y;                           % x forward, y to the left

% The states by name
Phi = states(3); U = states(4); V = states(5); r = states(6);
omega = states(7:10);
zDot = states(12); roll = states(13); rollRate = states(14); pitch = states(15); pitchRate = states(16);
wheelHeights = states(17:2:23);
wheelRates = states(18:2:24);

% The inputs, one per wheel
if numel(inputs) == 8
	steeringAngles = reshape(inputs(1:4), 4, 1);
else
	steeringAngles = inputs(1)*car.Layout.Front;
end
wheelTorques = reshape(inputs(end-3:end), 4, 1);

% Up and down: the body right above each wheel, then the forces of springs,
% dampers, bars and the ground
elongations = states(11) + y*roll - x*pitch - wheelHeights;
elongationRates = zDot + y*rollRate - x*pitchRate - wheelRates;
suspensionForces = fcn_VD_suspensionForces(elongations, elongationRates, corners, FigNum=-1);
antiRollForces = zeros(4,1);
if any(body.AntiRollStiffnesses)
	% The bars' function wants a row per side and a column per axle
	barForces = fcn_VD_suspensionAntiRollForces([elongations([1 2])'; elongations([4 3])'], body.AntiRollStiffnesses, FigNum=-1);
	antiRollForces = [barForces(1,:)'; barForces(2,[2 1])'];
end
bodyForces = suspensionForces + antiRollForces;             % up on the body, down on the wheels
tireForces = fcn_VD_suspensionTireForces(roadHeights - wheelHeights, roadHeightRates - wheelRates, corners, FigNum=-1);

% Along the ground: the grip of each tire under the load it has now. (A load of
% exactly 0 would give 0/0 in the tire; the smallest number gives no force)
slipAngles = fcn_VD_wheelsSlipAngles(U, V, r, steeringAngles, vehicle, FigNum=-1);
centerRatios = zeros(4,1);                                  % height of the roll center over the wheel's place to the left
if isfield(car, 'Arms') && isfield(car.Arms, 'RollCenterHeights') && any(car.Arms.RollCenterHeights)
	centerRatios = car.Arms.RollCenterHeights./y;
	slipAngles = slipAngles - centerRatios.*elongationRates/U;      % the tire moves sideways as its wheel moves up and down
end
slipRatios = fcn_VD_wheelsSlipRatios(U, V, r, omega, steeringAngles, vehicle, FigNum=-1);
gripForces = fcn_VD_tireBrushForces(slipAngles, slipRatios, max(tireForces, realmin), options.FrictionCoefficient.*ones(4,1), vehicle, FigNum=-1);
hasRelaxation = numel(states) == 28;
if hasRelaxation
	% The ground pushes sideways with the force that has built up, as far as the road
	% can hold it now, beside the force along the wheel (Q337 A, as in dt7dof). In
	% the air that is 0
	steadyLateralForces = gripForces(:,2);
	largestLateralForces = sqrt(max((options.FrictionCoefficient.*tireForces).^2 - gripForces(:,1).^2, 0));
	gripForces(:,2) = min(max(states(25:28), -largestLateralForces), largestLateralForces);
	rollingSpeeds = abs((U - y*r).*cos(steeringAngles) + (V + x*r).*sin(steeringAngles));
	lateralForceRates = rollingSpeeds./vehicle.TireRelaxationLength(:).*(steadyLateralForces - gripForces(:,2));
end
groundForces = fcn_VD_wheelsForcesToBody(gripForces, steeringAngles, FigNum=-1);
forceAlong = groundForces(:,1);
forceAcross = groundForces(:,2);

% The arms: a part of each tire's force along the car, up on the body
armForces = zeros(4,1);
if isfield(car, 'Arms') && any([car.Arms.BrakingRatios; car.Arms.DrivingRatios])
	isBraked = forceAlong < 0;
	ratios = isBraked.*car.Arms.BrakingRatios + ~isBraked.*car.Arms.DrivingRatios;
	armForces = (car.Layout.Rear - car.Layout.Front).*ratios.*forceAlong;
end
% And a part of its force across, where the roll centers are above the road
armForces = armForces - centerRatios.*forceAcross;
bodyForces = bodyForces + armForces;
wheelAccelerations = fcn_VD_suspensionWheelAccelerations(bodyForces, tireForces, corners, FigNum=-1);

% This model's own part: the equations of motion (see the header)
m = vehicle.m;
g = corners.Gravity;
massTimesHeight = m*vehicle.h_cg;                           % m*hc
wheelsInertia = sum(corners.WheelMasses.*corners.TireRadii.^2);
Jx = body.RollInertia + body.Mass*body.HeightOfMassCenter^2 + wheelsInertia;
Jy = body.PitchInertia + body.Mass*body.HeightOfMassCenter^2 + wheelsInertia;

acrossAndRoll = [m, -massTimesHeight; -massTimesHeight, Jx] \ ...
	[sum(forceAcross) - m*r*U; massTimesHeight*(r*U + g*roll) + sum(y.*bodyForces)];
alongAndPitch = [m, massTimesHeight; massTimesHeight, Jy] \ ...
	[sum(forceAlong) + m*r*V; massTimesHeight*(r*V + g*pitch) - sum(x.*bodyForces)];
yawAcceleration = sum(x.*forceAcross - y.*forceAlong)/vehicle.Izz;
heaveAcceleration = sum(bodyForces)/body.Mass - g;
spinAccelerations = (wheelTorques - vehicle.Re(:).*gripForces(:,1))./vehicle.Iw(:);

dStatesDt = [ ...
	U*cos(Phi) - V*sin(Phi); U*sin(Phi) + V*cos(Phi); r; ...
	alongAndPitch(1); acrossAndRoll(1); yawAcceleration; ...
	spinAccelerations; ...
	zDot; heaveAcceleration; rollRate; acrossAndRoll(2); pitchRate; alongAndPitch(2); ...
	reshape([wheelRates'; wheelAccelerations'], 8, 1)];
if hasRelaxation
	dStatesDt = [dStatesDt; lateralForceRates];
end

if nargout > 1
	forces = struct('SuspensionForces', suspensionForces, 'AntiRollForces', antiRollForces, 'ArmForces', armForces, 'TireForces', tireForces, ...
		'LongitudinalForces', gripForces(:,1), 'LateralForces', gripForces(:,2), 'SlipAngles', slipAngles, 'SlipRatios', slipRatios, ...
		'Acceleration', [alongAndPitch(1) - r*V, acrossAndRoll(1) + r*U]);
	if hasRelaxation
		forces.LateralForcesSteady = steadyLateralForces;
	end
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
