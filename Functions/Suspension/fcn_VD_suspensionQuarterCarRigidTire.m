function [bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, options)
%% fcn_VD_suspensionQuarterCarRigidTire
% Simulates a quarter of a car going up and down over a road: a quarter of
% the car's body, held above one rigid tire by a spring and a damper:
%
%            [ body, mass m ]      height z, measured from rest
%               |       |
%             spring  damper       rates k and c
%               |       |
%              ( rigid tire )      height zr, the same as the road's
%            ---- road ----        height zr, given over time
%
%      m*zDotDot = k*(zr - z) + c*(zrDot - zDot)
%
% Both heights are measured from where they are at rest on a flat road, so
% the weight, and the spring's compression that carries it, cancel out. The
% spring is set by how the body should behave: its natural frequency fn and
% damping ratio zeta give
%
%      k = m*(2*pi*fn)^2      c = 2*zeta*m*(2*pi*fn)
%
% So for a given fn and zeta the body's motion does not depend on its mass;
% the spring, the damper and the forces grow in proportion to it.
%
% The tire does not deform and is held on the road, so its center moves
% exactly as the road does, and the tire's own mass does not enter the
% equation. The road acts only at the point below the tire's center: the
% tire's round shape is left out.
%
% LIFT-OFF: the road can push the tire up, but it cannot pull it down. The
% push it takes to hold the tire on the road is
%
%      roadForce = suspension force + TireMass*(g + zrDotDot)
%
% Where that is below 0, a real tire would leave the road. This model finds
% those moments (results.IsLiftOff) but does not let the tire fly: from the
% first one on, the motion is only an approximation.
%
% FORMAT:
%
%      [bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, ...
%          (Mass=...), (NaturalFrequency=...), (DampingRatio=...), ...
%          (TireMass=...), (InitialStates=...), (InternalStep=...), (FigNum=...))
%
% INPUTS:
%
%      roadMotion: a function handle, called as
%          [roadHeight, roadHeightRate] = roadMotion(t)
%      with t a column of times in s; it gives columns of the road's height
%      under the tire, in m, and of that height's rate of change, in m/s.
%      A function rather than a list, since the Runge-Kutta solver also
%      looks at the road between two times. It is also asked for the road
%      0.1 ms before times(1) and after times(end), for the road's
%      acceleration. For a road given as a structure (fcn_VD_roadSurface),
%      driven at some speed, see the second example.
%
%      times: N x 1, the times to give results at, in s, strictly
%      increasing. The steps between them may be long: see InternalStep.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Mass: the body's share on this tire, in kg. Default 306, a quarter
%      of the 2013 Prius' sprung mass, about 1225 kg (an estimate; Sean,
%      D320). A real front corner carries more than a rear one.
%
%      NaturalFrequency: of the body on its spring, in Hz. Default 1.5
%      (Sean, D320).
%
%      DampingRatio: 0 is no damping, 1 is critical damping. Default 0.45
%      (Sean, D320).
%
%      TireMass: tire, wheel and hub together, in kg. Default 39 (Sean,
%      Q430). It changes only the road's push, not the motion.
%
%      InitialStates: [height; vertical speed] of the body at times(1), in m
%      and m/s. Default: [], the body moves with the road at that moment.
%
%      InternalStep: the longest time step taken inside, s. Default 1E-3, the
%      same as in fcn_VD_suspensionQuarterCarFlexibleTire.
%
%      FigNum: [] (default) plots nothing. A number plots the heights and
%      the spring's elongation in that figure. -1 is fast mode: input checks
%      are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      bodyStates: N x 2, [height, vertical speed] of the body, in m and
%      m/s, one row per time.
%
%      results: a structure with fields
%          RoadHeights       : N x 1, m; also the rigid tire's height
%          RoadHeightRates   : N x 1, m/s
%          SpringElongations : N x 1, m: body height minus road height;
%                              positive is longer than at rest
%          SuspensionForces  : N x 1, N: the push of spring and damper up
%                              on the body, and down on the tire; at rest it
%                              is the body's weight
%          RoadForces        : N x 1, N: the road's push up on the tire; at
%                              rest it is the weight of body and tire
%          IsLiftOff         : N x 1, true where RoadForces is below 0: a
%                              real tire would leave the road
%          SpringRate        : N/m
%          DamperRate        : N*s/m
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%      fcn_VD_fillSuspensionCorners
%      fcn_VD_suspensionForces
%      fcn_VD_suspensionQuarterCarDerivatives
%
% EXAMPLES:
%
%      % A road that goes up and down 2 cm, once a second
%      roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));
%      times = (0:0.01:5)';
%      [bodyStates, results] = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, times, FigNum=1);
%
%      % A speed bump from the standard roads, at 5 m/s
%      road = fcn_VD_fillStandardRoadSurface('speedBump');
%      roadMotion = @(t) fcn_VD_suspensionRoadMotion(road, [5*t, -0.9*ones(size(t))], [5 0], FigNum=-1);
%      bodyStates = fcn_VD_suspensionQuarterCarRigidTire(roadMotion, (0:0.001:8)', FigNum=2);
%
%     See the script: script_test_fcn_VD_suspensionQuarterCarRigidTire
%     for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionOneWheel
%   % * First write (W180, D318, Q410), for the one-wheel spring animation
%
% 2026_12_28 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarRigidTire
%   % * Renamed from fcn_VD_suspensionOneWheel: the mass is now a quarter of
%   %   the car's body, above a rigid tire (D320)
%   % * New output SuspensionForces; RoadForces now includes the tire's mass,
%   %   the new input TireMass
%   % * New output IsLiftOff: where the road would have to pull (W182, D321)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarRigidTire
%   % * The forces and the derivatives come from functions shared with the
%   %   other suspension models (W190, D336); same inputs, same answers
%   % * New option InternalStep, 1 ms, so the answer no longer depends on how
%   %   far apart times are; and the solver uses only the road's height, so
%   %   a step can no longer jump over a sharp edge (Q422). Answers change a
%   %   little where times were far apart
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionQuarterCarRigidTire
%   % * The wheel's default mass is 39 kg, not 20 (Sean, Q430)

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - The tire's own spring (a tire that flies after lift-off is in
%   % fcn_VD_suspensionQuarterCarAirborne): W155,
%   % Documents/Documentation_VDClass_SuspensionModels.md, section 2


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadMotion
	times
	options.Mass = 306
	options.NaturalFrequency = 1.5
	options.DampingRatio = 0.45
	options.TireMass = 39
	options.InitialStates = []
	options.InternalStep = 1E-3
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
	if ~isa(roadMotion, 'function_handle')
		error('fcn_VD_suspensionQuarterCarRigidTire:roadMotion', ...
			'roadMotion must be a function handle: [roadHeight, roadHeightRate] = roadMotion(t).');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
		error('fcn_VD_suspensionQuarterCarRigidTire:times', 'times must be a column of two or more finite, strictly increasing times, in s.');
	end
	if ~isFiniteScalar(options.Mass) || options.Mass <= 0
		error('fcn_VD_suspensionQuarterCarRigidTire:mass', 'Mass must be one number of kg, more than 0.');
	end
	if ~isFiniteScalar(options.NaturalFrequency) || options.NaturalFrequency <= 0
		error('fcn_VD_suspensionQuarterCarRigidTire:naturalFrequency', 'NaturalFrequency must be one number of Hz, more than 0.');
	end
	if ~isFiniteScalar(options.DampingRatio) || options.DampingRatio < 0
		error('fcn_VD_suspensionQuarterCarRigidTire:dampingRatio', 'DampingRatio must be one number, 0 or more.');
	end
	if ~isFiniteScalar(options.TireMass) || options.TireMass < 0
		error('fcn_VD_suspensionQuarterCarRigidTire:tireMass', 'TireMass must be one number of kg, 0 or more.');
	end
	if ~isempty(options.InitialStates) && ~(isnumeric(options.InitialStates) && isequal(size(options.InitialStates), [2 1]) ...
			&& all(isfinite(options.InitialStates)))
		error('fcn_VD_suspensionQuarterCarRigidTire:initialStates', 'InitialStates must be a column [height; vertical speed], in m and m/s.');
	end
	if ~isFiniteScalar(options.InternalStep) || options.InternalStep <= 0
		error('fcn_VD_suspensionQuarterCarRigidTire:internalStep', 'InternalStep must be one number of s, more than 0.');
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_suspensionQuarterCarRigidTire:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
	end
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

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
corner = fcn_VD_fillSuspensionCorners(options.Mass, NaturalFrequencies=options.NaturalFrequency, ...
	DampingRatios=options.DampingRatio, WheelMasses=options.TireMass, TravelLimits=[-Inf Inf], FigNum=-1);

[roadHeights, roadHeightRates] = roadMotion(times);
initialStates = options.InitialStates;
if isempty(initialStates)
	initialStates = [roadHeights(1); roadHeightRates(1)];   % the body moves with the road
end

% The small steps: each interval of times is cut into equal steps no longer
% than InternalStep
stepsPerInterval = ceil(diff(times)/options.InternalStep - 1E-9);
sampleIndices = [1; 1 + cumsum(stepsPerInterval)];
smallTimes = interp1(sampleIndices, times, (1:sampleIndices(end))');

% At a sharp edge the road's speed up or down is huge for a moment, and a step
% that jumps over that moment would miss the damper's push. So the solver does
% not use the road's speed. The damper adds (c/m)*zrDot to the body's
% acceleration, and over time that adds up to exactly (c/m)*zr. The solver
% therefore follows
%      w = zDot - (c/m)*zr     in place of zDot
% which needs the road's height only, and that never jumps far
damperShare = corner.DamperRates/corner.BodyMasses;           % c/m, 1/s
solverStates = [initialStates(1); initialStates(2) - damperShare*roadHeights(1)];
derivativeFunction = @(t, states, ~) fcn_INTERNAL_derivatives(t, states, roadMotion, damperShare, corner);
stateHistory = fcn_VD_simulateRungeKutta(derivativeFunction, solverStates, smallTimes, FigNum=-1);
bodyStates = stateHistory(sampleIndices, :);
bodyStates(:,2) = bodyStates(:,2) + damperShare*roadHeights;   % back to zDot

% What the spring and the damper did
springElongations = bodyStates(:,1) - roadHeights;
elongationRates = bodyStates(:,2) - roadHeightRates;
results.RoadHeights = roadHeights;
results.RoadHeightRates = roadHeightRates;
results.SpringElongations = springElongations;
results.SuspensionForces = fcn_VD_suspensionForces(springElongations, elongationRates, corner, FigNum=-1);

% The road's push on the tire. The road's acceleration comes from its rate
% just before and just after each time, so any roadMotion will do
smallStep = 1E-4;   % s
[~, ratesAfter] = roadMotion(times + smallStep);
[~, ratesBefore] = roadMotion(times - smallStep);
roadAccelerations = (ratesAfter - ratesBefore)/(2*smallStep);
results.RoadForces = results.SuspensionForces + options.TireMass*(corner.Gravity + roadAccelerations);
results.IsLiftOff = results.RoadForces < 0;
results.SpringRate = corner.SpringRates;
results.DamperRate = corner.DamperRates;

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
if flag_do_plots
	figHandle = figure(figNum);
	clf(figHandle);
	heightAxes = subplot(2,1,1,'Parent',figHandle);
	hold(heightAxes, 'on');
	grid(heightAxes, 'on');
	plot(heightAxes, times, 100*roadHeights, '-', 'LineWidth', 3, 'Color', [0.55 0.55 0.55], 'DisplayName', 'road and tire');
	plot(heightAxes, times, 100*bodyStates(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'body');
	ylabel(heightAxes, 'Height from rest [cm]');
	legend(heightAxes, 'Location', 'best');
	springAxes = subplot(2,1,2,'Parent',figHandle);
	plot(springAxes, times, 100*springElongations, '-', 'LineWidth', 2, 'Color', [0 0.4470 0.7410]);
	grid(springAxes, 'on');
	xlabel(springAxes, 'Time [s]');
	ylabel(springAxes, 'Spring elongation [cm]');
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

%% fcn_INTERNAL_derivatives
function dStatesDt = fcn_INTERNAL_derivatives(t, solverStates, roadMotion, damperShare, corner)
% The rates of [z w], with w = zDot - (c/m)*zr (see the main code). They are
% the quarter-car's own derivatives, in the form with 2 states, for a road
% that stands still at this height: what its speed adds is already in w
[roadHeight, ~] = roadMotion(t);
bodyRate = solverStates(2) + damperShare*roadHeight;
dStatesDt = fcn_VD_suspensionQuarterCarDerivatives([solverStates(1); bodyRate], roadHeight, 0, corner, FigNum=-1);
end % Ends fcn_INTERNAL_derivatives
