function [tireForces, compressions, isAirborne] = fcn_VD_suspensionTireForces(roadAboveWheels, roadAboveWheelRates, corners, options)
%% fcn_VD_suspensionTireForces
% How hard the road pushes up on each tire. The tire is a stiff spring with a
% weak damper, which can push but not pull:
%
%      compression = compression at rest + (road height - wheel height)
%      force       = the larger of 0 and kt*compression + ct*(its rate)
%      force       = 0 where the compression is 0 or less: the tire has left
%                    the road
%
% This is the tire's normal force. The same function serves any number of
% wheels, and any model that knows the height of its wheels and of the road.
%
% FORMAT:
%
%      [tireForces, compressions, isAirborne] = fcn_VD_suspensionTireForces(...
%          roadAboveWheels, roadAboveWheelRates, corners, (FigNum=...))
%
% INPUTS:
%
%      roadAboveWheels: N x 1, the road's height minus the wheel's, both
%      measured from rest, m.
%
%      roadAboveWheelRates: N x 1, how fast that grows, m/s.
%
%      corners: the structure from fcn_VD_fillSuspensionCorners, with one row
%      per wheel (or one row for all).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: [] (default) plots nothing. A number plots force against
%      compression, with these points on it, in that figure. -1 is fast mode:
%      input checks are skipped and nothing is plotted.
%
% OUTPUTS:
%
%      tireForces: N x 1, N, up on the wheel; never below 0.
%
%      compressions: N x 1, m, from the tire's unloaded radius; 0 in the air.
%
%      isAirborne: N x 1, true where the tire does not touch the road.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      % A tire 1 cm further up its road than at rest, and one 5 cm above it
%      corner = fcn_VD_fillSuspensionCorners(306);
%      [forces, ~, isAirborne] = fcn_VD_suspensionTireForces([0.01; -0.05], [0; 0], corner);
%
%     See the script: script_test_fcn_VD_suspensionTireForces
%     for a full test suite.
%
% This function was written on 2026_12_29 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_suspensionTireForces
%   % * First write (W190, D332, D336): the fcn_INTERNAL_tireForce of
%   %   fcn_VD_suspensionQuarterCarFlexibleTire, without the road in it, for
%   %   any number of wheels

% TO-DO:
%
% (none)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	roadAboveWheels
	roadAboveWheelRates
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
	if ~isFiniteColumn(roadAboveWheels)
		error('fcn_VD_suspensionTireForces:roadAboveWheels', 'roadAboveWheels must be a column of finite numbers, in m, one per wheel.');
	end
	if ~isFiniteColumn(roadAboveWheelRates) || numel(roadAboveWheelRates) ~= numel(roadAboveWheels)
		error('fcn_VD_suspensionTireForces:roadAboveWheelRates', 'roadAboveWheelRates must be a column of finite numbers, in m/s, as long as roadAboveWheels.');
	end
	if ~isstruct(corners) || ~isscalar(corners) || ~isfield(corners, 'TireStiffnesses') || ~any(numel(corners.TireStiffnesses) == [1 numel(roadAboveWheels)])
		error('fcn_VD_suspensionTireForces:corners', 'corners must be the structure from fcn_VD_fillSuspensionCorners, with one row for all wheels or one per wheel.');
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
compressions = corners.TireRestCompressions + roadAboveWheels;
isAirborne = compressions <= 0;
tireForces = max(0, corners.TireStiffnesses.*compressions + corners.TireDamperRates.*roadAboveWheelRates);
tireForces(isAirborne) = 0;
compressions(isAirborne) = 0;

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
	curve = linspace(-0.02, 1.2*max([compressions; 2*corners.TireRestCompressions]), 201);
	colors = lines(numel(corners.TireStiffnesses));
	for ith_corner = 1:numel(corners.TireStiffnesses)
		plot(axesHandle, 100*curve, corners.TireStiffnesses(ith_corner)*max(0, curve)/1000, '-', 'LineWidth', 2, ...
			'Color', colors(ith_corner,:), 'DisplayName', sprintf('tire %d, not moving', ith_corner));
	end
	plot(axesHandle, 100*compressions, tireForces/1000, 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'these forces, damper included');
	xlabel(axesHandle, 'Tire compression [cm]');
	ylabel(axesHandle, 'Push of the road [kN]');
	legend(axesHandle, 'Location', 'best');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
