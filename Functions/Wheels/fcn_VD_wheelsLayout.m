function wheelLayout = fcn_VD_wheelsLayout(numberOfWheels, vehicle, options)
%% fcn_VD_wheelsLayout
% Says where each wheel of a car is: the one place that knows how the
% single-track and double-track cars differ. The other fcn_VD_wheels...
% functions and the brush-tire car models ask it, so their formulas are
% written once for any number of wheels.
%
% Wheels: 2 rows [front; rear] for a single-track car, 4 rows [FL; RL; RR;
% FR] for a double-track car (README C5).
%
% FORMAT:
%
%      wheelLayout = fcn_VD_wheelsLayout( ...
%          numberOfWheels, vehicle, (FigNum=...))
%
% INPUTS:
%
%      numberOfWheels: 2 (single track) or 4 (double track).
%
%      vehicle: a structure with a and b, the distances from the CG to the
%      front and rear axles [m], and, for 4 wheels, d, the track width [m].
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 skips the input checks (fast mode). Nothing is plotted.
%      Default [].
%
% OUTPUTS:
%
%      wheelLayout: a structure with one row per wheel in each field:
%          IsFront: true for a front wheel
%          Side: +1 left, -1 right, 0 on the center line
%          LoadShare: the wheel's share of its axle, 1 or 0.5
%          X, Y: the wheel's place from the CG [m], X forward, Y left
%      and three that follow from these, kept so that a solver does not
%      work them out at every call:
%          Front, Rear: 1 for a wheel of that axle, 0 for the others, so
%          that sum(Front.*x) adds up the front wheels' values
%          FrontToRear: the wheel's share of the load that moves from the
%          front axle to the rear when the car speeds up, front negative
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      wheelLayout = fcn_VD_wheelsLayout(4, struct('a', 1.2, 'b', 1.4, 'd', 1.6));
%
%     See the script: script_test_fcn_VD_wheelsLayout
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsLayout
%   % * First write (W172, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_wheelsLayout
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

arguments
	numberOfWheels
	vehicle
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if flag_max_speed
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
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
	if ~isnumeric(numberOfWheels) || ~isscalar(numberOfWheels) || ~any(numberOfWheels==[2 4])
		error('fcn_VD_wheelsLayout:numberOfWheels', 'A car has 2 wheels (single track) or 4 (double track) here.');
	end
	neededFields = {'a','b','d'};
	neededFields = neededFields(1:(2 + (numberOfWheels==4)));
	if ~isstruct(vehicle) || ~all(isfield(vehicle, neededFields))
		error('fcn_VD_wheelsLayout:vehicle', 'vehicle must be a structure with the fields %s.', strjoin(neededFields, ', '));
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
if numberOfWheels==4
	isFront = [true; false; false; true];   % FL RL RR FR
	side = [1; 1; -1; -1];
	loadShare = 0.5*ones(4,1);
	halfTrack = 0.5*vehicle.d;
else
	isFront = [true; false];                % front, rear
	side = [0; 0];
	loadShare = [1; 1];
	halfTrack = 0;
end
wheelLayout = struct('IsFront', isFront, 'Side', side, 'LoadShare', loadShare, ...
	'Front', double(isFront), 'Rear', double(~isFront), ...
	'FrontToRear', loadShare.*(~isFront - isFront), ...
	'X', isFront*vehicle.a - ~isFront*vehicle.b, 'Y', side*halfTrack);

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
