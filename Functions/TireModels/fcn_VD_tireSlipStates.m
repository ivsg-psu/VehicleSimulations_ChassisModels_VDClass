function slipStates = fcn_VD_tireSlipStates(requested, vehicle, wheelLoads, options)
%% fcn_VD_tireSlipStates
% Settings for tires whose slip is a state, so that a car can start from
% rest, stop, and stand on a hill (W202, D383). Also gives the natural
% frequencies of the car on such tires, and the longest time step that
% follows them.
%
% Why: a tire's slip is usually a speed divided by the wheel's speed, which
% has no value at rest, and which makes the tires react faster and faster
% as the car slows. Bernard and Clover (SAE 950311, 1995) make slip and slip
% angle states instead: the tire is a spring that sliding stretches and
% rolling relaxes. For one wheel, with stretches zx and zy (no units; they
% settle to the usual slip and slip angle):
%
%      B dzx/dt = (R omega - u) - D zx         (along the wheel)
%      b dzy/dt =  v            - D zy         (across the wheel)
%
% u and v are the wheel center's speeds along and across the wheel, and
% R omega the tread's. Three things differ from the paper:
%   * D is the tread's speed |R omega| (the paper: |u|), because the
%     library's brush tire divides by it.
%   * D is raised while the tire slides, so that the stretch stops where
%     friction cannot hold more. In the paper's equations a tire that
%     slides sideways stretches without limit, and then pushes the car back.
%   * The damping that stops the car from rocking at rest is part of the
%     stretch given to the tire model, so friction limits it too. In the
%     paper it is a force of its own, which holds a parked car even on ice.
% fcn_VD_brushVehicleDerivatives solves these equations. Tests and sources:
% Documents/Documentation_VDClass_Review_LowSpeedTires.md.
%
% FORMAT:
%
%      settings   = fcn_VD_tireSlipStates("defaults")
%      slipStates = fcn_VD_tireSlipStates(requested, vehicle, wheelLoads, ...
%          (FigNum=...))
%
% INPUTS:
%
%      requested: "defaults", or a structure with any of these fields (the
%      others keep their defaults):
%          LateralLength      : b, the rolling distance over which the
%                               sideways stretch settles, m. Default 0.91,
%                               the paper's value
%          LongitudinalLength : B, the same along the wheel, m. Default
%                               0.091, the paper's value; its authors know
%                               of no measured one
%          DampingRatio       : of the car on its tires at rest. Default
%                               0.7, the paper's value
%          WheelDampingRatio  : of a wheel that swings against its tire.
%                               Default 0.5, an estimate
%          StepsPerPeriod     : time steps in one period of the fastest
%                               natural frequency. Default 10 (Sean, D382)
%
%      vehicle: from fcn_VD_brushModelParameters (fields Ca, Cx, Re, Iw).
%
%      wheelLoads: N x 1, the static load on each wheel, N.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode: input checks are skipped. Nothing is
%      plotted. Default [].
%
% OUTPUTS:
%
%      slipStates: the settings, with the two lengths N x 1, and:
%          FrequencyLateral      : N x 1, Hz, the car swinging sideways on
%                                  its tires at rest, sqrt(g Ca/(Fz b))
%                                  (the paper's eq. A-9)
%          FrequencyLongitudinal : N x 1, Hz, lengthways with the wheels
%                                  locked, sqrt(g Cx/(Fz B)) (eq. A-16)
%          FrequencyWheel        : N x 1, Hz, a wheel free to turn,
%                                  swinging against its tire,
%                                  sqrt(Cx R^2/(Iw B)). Not in the paper,
%                                  and much the fastest
%          LongestStep           : s, the fastest one's period divided by
%                                  StepsPerPeriod
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      settings = fcn_VD_tireSlipStates("defaults");
%      settings.LateralLength = 0.5;   % m, then give settings to the solver
%      % fcn_VD_dt7dofRK4(..., TireSlipStates=settings)
%
%     See the script: script_test_fcn_VD_tireSlipStates
%     for a full test suite.
%
% This function was written on 2027_01_01 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireSlipStates
%   % * First write (W202, D383), after SAE 950311

% TO-DO:
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu
% - Find measured relaxation lengths, above all the longitudinal one (W144)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	requested
	vehicle = []
	wheelLoads = []
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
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

defaults = struct('LateralLength', 0.91, 'LongitudinalLength', 0.091, ...
	'DampingRatio', 0.7, 'WheelDampingRatio', 0.5, 'StepsPerPeriod', 10);
flagDefaults = (ischar(requested) || isstring(requested)) && isscalar(string(requested)) && strcmpi(requested, "defaults");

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
if flag_check_inputs && ~flagDefaults
	if ~isstruct(requested) || ~isscalar(requested) || ~all(isfield(defaults, fieldnames(requested)))
		error('fcn_VD_tireSlipStates:badSettings', ...
			'The settings must be "defaults", or a structure with fields among: %s.', strjoin(fieldnames(defaults), ', '));
	end
	for thisName = fieldnames(requested)'
		thisValue = requested.(thisName{1});
		isLength = endsWith(thisName{1}, 'Length');
		isGood = isnumeric(thisValue) && (isscalar(thisValue) || (isLength && numel(thisValue)==numel(wheelLoads))) ...
			&& all(isfinite(thisValue(:))) && all(thisValue(:) > 0);
		if ~isGood
			error('fcn_VD_tireSlipStates:badValue', ...
				'%s must be more than 0: one number (or, for a length, one per wheel).', thisName{1});
		end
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
slipStates = defaults;
if ~flagDefaults
	for thisName = fieldnames(requested)'
		slipStates.(thisName{1}) = requested.(thisName{1});
	end
end

% With a car: one length per wheel, and the natural frequencies
if ~isempty(vehicle)
	g = 9.81; % m/s^2
	N = numel(wheelLoads);
	slipStates.LateralLength = slipStates.LateralLength(:).*ones(N,1);
	slipStates.LongitudinalLength = slipStates.LongitudinalLength(:).*ones(N,1);
	slipStates.FrequencyLateral = sqrt(g*vehicle.Ca(:)./(wheelLoads(:).*slipStates.LateralLength))/(2*pi);
	slipStates.FrequencyLongitudinal = sqrt(g*vehicle.Cx(:)./(wheelLoads(:).*slipStates.LongitudinalLength))/(2*pi);
	slipStates.FrequencyWheel = sqrt(vehicle.Cx(:).*vehicle.Re(:).^2./(vehicle.Iw(:).*slipStates.LongitudinalLength))/(2*pi);
	fastest = max([slipStates.FrequencyLateral; slipStates.FrequencyLongitudinal; slipStates.FrequencyWheel]);
	slipStates.LongestStep = 1/(slipStates.StepsPerPeriod*fastest);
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

% (none)
