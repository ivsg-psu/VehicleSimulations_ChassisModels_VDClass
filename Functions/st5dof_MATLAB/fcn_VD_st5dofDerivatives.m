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
%   tire force   brush model with combined slip (fcn_VD_tireBrushForces)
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
%      'none' ('default' is an older name for it).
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
%      fcn_VD_brushVehicleDerivatives (the equations)
%      fcn_VD_wheelsLayout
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
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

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
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_st5dofDerivatives
%   % * The equations are now in fcn_VD_brushVehicleDerivatives, one for
%   %   st5dof and dt7dof (W173, Q391 B); this function is its front door
%   %   for st5dof. Results are unchanged, bit for bit, except that a
%   %   wheel's load cannot go below zero, as in dt7dof
%   % * An unknown loadTransfer now stops with an error (B021), and errors
%   %   carry the shared function's name

% TO-DO:
%
% (none; see fcn_VD_brushVehicleDerivatives)

%% Debugging and Input checks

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
% The shared function called below checks the inputs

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
% The input checks are in the shared function, which skips them when figNum
% is -1
wheelLayout = fcn_VD_wheelsLayout(2, vehicle, FigNum=-1);
[dStatesDt, acceleration, tireForce, steadyLateralForce, wheelSlip] = fcn_VD_brushVehicleDerivatives(states, inputs, ...
	vehicle, delayedAcceleration, frictionCoefficient, roadProperties, loadTransfer, wheelLayout, varargin{:});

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

end % Ends main function
