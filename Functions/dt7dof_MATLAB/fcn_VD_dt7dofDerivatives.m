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
%   tire force      brush model with combined slip (fcn_VD_tireBrushForces)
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
%      'none' ('default' is an older name for it).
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
%      fcn_VD_brushVehicleDerivatives (the equations)
%      fcn_VD_wheelsLayout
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
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * Optional friction peak (fields BrushStaticRatio, ...; W138, D265)
%   %   and a fifth output, the wheel slip, for the ABS. Without the fields
%   %   nothing changes, bit for bit.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofDerivatives
%   % * The equations are now in fcn_VD_brushVehicleDerivatives, one for
%   %   st5dof and dt7dof (W173, Q391 B); this function is its front door
%   %   for dt7dof. Results are unchanged, bit for bit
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
wheelLayout = fcn_VD_wheelsLayout(4, vehicle, FigNum=-1);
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
