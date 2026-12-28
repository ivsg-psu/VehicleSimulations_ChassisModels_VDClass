function [wheelStates, results] = fcn_VD_suspensionOneWheel(roadMotion, times, options)
%% fcn_VD_suspensionOneWheel
% Simulates one wheel, a mass that can only move up and down, standing on a
% spring and a damper whose lower ends follow the road (a "base-excited"
% mass, spring and damper):
%
%            [ wheel, mass m ]     height z, measured from rest
%               |       |
%             spring  damper       rates k and c
%               |       |
%            ---- road ----        height zr, given over time
%
%      m*zDotDot = k*(zr - z) + c*(zrDot - zDot)
%
% Both heights are measured from where they are at rest on a flat road, so
% the weight, and the spring's compression that carries it, cancel out. The
% spring is set by how the wheel should behave: its natural frequency fn and
% damping ratio zeta give
%
%      k = m*(2*pi*fn)^2      c = 2*zeta*m*(2*pi*fn)
%
% The road acts only at the point below the wheel's center: the wheel's
% round shape is left out. The wheel never leaves the road here: the spring
% would pull it back down. results.RoadForces says whether that happened
% (a real road cannot pull, so a value below 0 means lift-off was missed).
%
% FORMAT:
%
%      [wheelStates, results] = fcn_VD_suspensionOneWheel(roadMotion, times, ...
%          (Mass=...), (NaturalFrequency=...), (DampingRatio=...), ...
%          (InitialStates=...), (FigNum=...))
%
% INPUTS:
%
%      roadMotion: a function handle, called as
%          [roadHeight, roadHeightRate] = roadMotion(t)
%      with t a column of times in s; it gives columns of the road's height
%      under the wheel, in m, and of that height's rate of change, in m/s.
%      A function rather than a list, since the Runge-Kutta solver also
%      looks at the road between two times.
%
%      times: N x 1, the times to simulate, in s, strictly increasing.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Mass: what moves: the tire, wheel and hub together, in kg. Default 20
%      (Sean, Q410).
%
%      NaturalFrequency: in Hz. Default 1.5 (Sean, Q410). This is a soft
%      spring, chosen so its motion can be seen; a tire alone is far
%      stiffer.
%
%      DampingRatio: 0 is no damping, 1 is critical damping. Default 0.45
%      (Sean, Q410).
%
%      InitialStates: [height; vertical speed] of the wheel at times(1), in m
%      and m/s. Default: [], the wheel moves with the road at that moment.
%
%      FigNum: [] (default) plots nothing. A number plots the heights and
%      the spring's elongation in that figure. -1 is fast mode: input checks
%      are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      wheelStates: N x 2, [height, vertical speed] of the wheel, in m and
%      m/s, one row per time.
%
%      results: a structure with fields
%          RoadHeights       : N x 1, m
%          RoadHeightRates   : N x 1, m/s
%          SpringElongations : N x 1, m: wheel height minus road height;
%                              positive is longer than at rest
%          RoadForces        : N x 1, N: the road's push on the wheel, up,
%                              weight included
%          SpringRate        : N/m
%          DamperRate        : N*s/m
%
% DEPENDENCIES:
%
%      fcn_VD_simulateRungeKutta
%
% EXAMPLES:
%
%      % A road that goes up and down 2 cm, once a second
%      roadMotion = @(t) deal(0.02*sin(2*pi*t), 0.02*2*pi*cos(2*pi*t));
%      times = (0:0.01:5)';
%      [wheelStates, results] = fcn_VD_suspensionOneWheel(roadMotion, times, FigNum=1);
%
%     See the script: script_test_fcn_VD_suspensionOneWheel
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

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - The body above the wheel, the tire's own spring and lift-off: W155,
%   % Documents/Documentation_VDClass_SuspensionModels.md, section 2


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadMotion
	times
	options.Mass = 20
	options.NaturalFrequency = 1.5
	options.DampingRatio = 0.45
	options.InitialStates = []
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
		error('fcn_VD_suspensionOneWheel:roadMotion', ...
			'roadMotion must be a function handle: [roadHeight, roadHeightRate] = roadMotion(t).');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || ~all(isfinite(times)) || any(diff(times) <= 0)
		error('fcn_VD_suspensionOneWheel:times', 'times must be a column of two or more finite, strictly increasing times, in s.');
	end
	if ~isFiniteScalar(options.Mass) || options.Mass <= 0
		error('fcn_VD_suspensionOneWheel:mass', 'Mass must be one number of kg, more than 0.');
	end
	if ~isFiniteScalar(options.NaturalFrequency) || options.NaturalFrequency <= 0
		error('fcn_VD_suspensionOneWheel:naturalFrequency', 'NaturalFrequency must be one number of Hz, more than 0.');
	end
	if ~isFiniteScalar(options.DampingRatio) || options.DampingRatio < 0
		error('fcn_VD_suspensionOneWheel:dampingRatio', 'DampingRatio must be one number, 0 or more.');
	end
	if ~isempty(options.InitialStates) && ~(isnumeric(options.InitialStates) && isequal(size(options.InitialStates), [2 1]) ...
			&& all(isfinite(options.InitialStates)))
		error('fcn_VD_suspensionOneWheel:initialStates', 'InitialStates must be a column [height; vertical speed], in m and m/s.');
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_suspensionOneWheel:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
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
gravity = 9.81;                                             % m/s^2
mass = options.Mass;
naturalFrequency = 2*pi*options.NaturalFrequency;           % rad/s
springRate = mass*naturalFrequency^2;                       % N/m
damperRate = 2*options.DampingRatio*mass*naturalFrequency;  % N*s/m

[roadHeights, roadHeightRates] = roadMotion(times);
initialStates = options.InitialStates;
if isempty(initialStates)
	initialStates = [roadHeights(1); roadHeightRates(1)];   % the wheel moves with the road
end

derivativeFunction = @(t, states, ~) fcn_INTERNAL_derivatives(t, states, roadMotion, springRate/mass, damperRate/mass);
wheelStates = fcn_VD_simulateRungeKutta(derivativeFunction, initialStates, times, FigNum=-1);

% What the spring and the damper did
springElongations = wheelStates(:,1) - roadHeights;
elongationRates = wheelStates(:,2) - roadHeightRates;
results.RoadHeights = roadHeights;
results.RoadHeightRates = roadHeightRates;
results.SpringElongations = springElongations;
results.RoadForces = mass*gravity - springRate*springElongations - damperRate*elongationRates;
results.SpringRate = springRate;
results.DamperRate = damperRate;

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
	plot(heightAxes, times, 100*roadHeights, '-', 'LineWidth', 3, 'Color', [0.55 0.55 0.55], 'DisplayName', 'road');
	plot(heightAxes, times, 100*wheelStates(:,1), '-', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], 'DisplayName', 'wheel');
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
function dStatesDt = fcn_INTERNAL_derivatives(t, states, roadMotion, springOverMass, damperOverMass)
% The wheel's speed and acceleration, from its height and speed and the
% road's at that moment
[roadHeight, roadHeightRate] = roadMotion(t);
dStatesDt = [states(2); ...
	springOverMass*(roadHeight - states(1)) + damperOverMass*(roadHeightRate - states(2))];
end % Ends fcn_INTERNAL_derivatives
