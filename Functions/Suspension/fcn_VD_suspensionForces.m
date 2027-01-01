function [suspensionForces, isAtStops] = fcn_VD_suspensionForces(elongations, elongationRates, corners, options)
%% fcn_VD_suspensionForces
% The force of spring, damper and rubber stops at each wheel: how hard they
% push the body up and, equally, the wheel down.
%
%      force = its value at rest - k*elongation - c*(elongation's rate)
%
% A spring longer than at rest pushes less, a shorter one pushes more. Past
% the travel limits a stiff rubber stop adds its own force; its damper works
% only while the stop is being pressed further.
%
% This is the same for every model, with any number of wheels. What differs
% from model to model is what the forces push on, the "body equation":
%
%      quarter-car : m*zDotDot = force - m*g
%      half-car    : one body on two forces, which also pitch it
%      four wheels : one body on four forces, which also pitch and roll it
%
% FORMAT:
%
%      [suspensionForces, isAtStops] = fcn_VD_suspensionForces(elongations, elongationRates, corners, (FigNum=...))
%
% INPUTS:
%
%      elongations: N x 1, how much longer each spring is than at rest, m:
%      the body's height above the wheel minus the wheel's height, both
%      measured from rest.
%
%      elongationRates: N x 1, how fast that grows, m/s.
%
%      corners: the structure from fcn_VD_fillSuspensionCorners, with one row
%      per wheel (or one row for all).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: [] (default) plots nothing. A number plots force against
%      elongation, with these points on it, in that figure. -1 is fast mode:
%      input checks are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      suspensionForces: N x 1, N, up on the body and down on the wheel.
%
%      isAtStops: N x 1, true where a rubber stop is pressed.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % One spring, 3 cm shorter than at rest and getting shorter by 0.2 m/s
%      corner = fcn_VD_fillSuspensionCorners(306);
%      force = fcn_VD_suspensionForces(-0.03, -0.2, corner);
%
%     See the script: script_test_fcn_VD_suspensionForces
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionForces
%   % * First write (W190, D336), taken out of
%   %   fcn_VD_suspensionQuarterCarFlexibleTire, for any number of wheels

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	elongations
	elongationRates
	corners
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
	isFiniteColumn = @(value) isnumeric(value) && iscolumn(value) && ~isempty(value) && all(isfinite(value));
	if ~isFiniteColumn(elongations)
		error('fcn_VD_suspensionForces:elongations', 'elongations must be a column of finite numbers, in m, one per wheel.');
	end
	if ~isFiniteColumn(elongationRates) || numel(elongationRates) ~= numel(elongations)
		error('fcn_VD_suspensionForces:elongationRates', 'elongationRates must be a column of finite numbers, in m/s, as long as elongations.');
	end
	if ~isstruct(corners) || ~isscalar(corners) || ~isfield(corners, 'SpringRates') || ~any(numel(corners.SpringRates) == [1 numel(elongations)])
		error('fcn_VD_suspensionForces:corners', 'corners must be the structure from fcn_VD_fillSuspensionCorners, with one row for all wheels or one per wheel.');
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
[suspensionForces, isAtStops] = fcn_INTERNAL_forces(elongations, elongationRates, corners);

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
	axesHandle = axes(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	reach = 1.2*max(abs(elongations));
	finiteLimits = corners.TravelLimits(isfinite(corners.TravelLimits));
	reach = max([reach; 1.1*abs(finiteLimits(:)); 0.01]);
	curve = linspace(-reach, reach, 401)';
	colors = lines(numel(corners.SpringRates));
	for ith_corner = 1:numel(corners.SpringRates)
		oneCorner = struct('SpringRates', corners.SpringRates(ith_corner), 'DamperRates', corners.DamperRates(ith_corner), ...
			'TravelLimits', corners.TravelLimits(ith_corner,:), 'StopStiffnesses', corners.StopStiffnesses(ith_corner), ...
			'StopDamperRates', corners.StopDamperRates(ith_corner), 'SuspensionRestForces', corners.SuspensionRestForces(ith_corner));
		plot(axesHandle, 100*curve, fcn_INTERNAL_forces(curve, zeros(size(curve)), oneCorner)/1000, '-', 'LineWidth', 2, ...
			'Color', colors(ith_corner,:), 'DisplayName', sprintf('wheel %d, not moving', ith_corner));
	end
	plot(axesHandle, 100*elongations, suspensionForces/1000, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'these forces, damper included');
	xlabel(axesHandle, 'Spring elongation from rest [cm]');
	ylabel(axesHandle, 'Push on the body [kN]');
	legend(axesHandle, 'Location', 'best');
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

%% fcn_INTERNAL_forces
function [suspensionForces, isAtStops] = fcn_INTERNAL_forces(elongations, elongationRates, corners)
% Spring and damper, then the rubber stops where they are pressed
suspensionForces = corners.SuspensionRestForces - corners.SpringRates.*elongations - corners.DamperRates.*elongationRates;
isTooLong = elongations > corners.TravelLimits(:,2);
isTooShort = elongations < corners.TravelLimits(:,1);
isAtStops = isTooLong | isTooShort;
if any(isAtStops)
	% How far into the stop, and how fast it is pressed further
	squeezes = max(0, elongations - corners.TravelLimits(:,2)) + min(0, elongations - corners.TravelLimits(:,1));
	squeezeRates = isTooLong.*max(0, elongationRates) + isTooShort.*min(0, elongationRates);
	suspensionForces = suspensionForces - corners.StopStiffnesses.*squeezes - corners.StopDamperRates.*squeezeRates;
end
end % Ends fcn_INTERNAL_forces
