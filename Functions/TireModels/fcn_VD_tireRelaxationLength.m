function relaxationLengths = fcn_VD_tireRelaxationLength(requestedLength, rollingRadii, options)
%% fcn_VD_tireRelaxationLength
% The tires' relaxation lengths, from what a user asks for: the distance a
% tire rolls before its lateral force has gone 63% of the way to a new
% value (fcn_VD_tireRelaxation has the equation). The three solvers
% fcn_VD_st2dofClosedLoopRK4, fcn_VD_st5dofRK4 and fcn_VD_dt7dofRK4 read
% their option TireRelaxationLength with it, so "circumference" means the
% same in each (W131, D261).
%
% FORMAT:
%
%      relaxationLengths = fcn_VD_tireRelaxationLength(requestedLength, ...
%          rollingRadii, (FigNum=...))
%
% INPUTS:
%
%      requestedLength: "circumference", one turn of the tire, 2 pi x its
%      rolling radius (Sean Brennan, 2026-12-22: 2 to 2.5 m is typical in
%      his experience, and exact values are not required; an estimate, not
%      yet checked against the literature, W144); or a number in m, more
%      than 0, one for every tire or one per tire (or axle).
%
%      rollingRadii: N x 1, each tire's (or axle's) rolling radius, in m.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: -1 is fast mode: input checks are skipped. Nothing is
%      plotted. Default [].
%
% OUTPUTS:
%
%      relaxationLengths: N x 1, in m.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      fcn_VD_tireRelaxationLength("circumference", [0.316; 0.317])   % [1.99; 1.99] m
%      fcn_VD_tireRelaxationLength(0.5, [0.316; 0.317])               % [0.5; 0.5] m
%
%     See the script: script_test_fcn_VD_tireRelaxationLength
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_tireRelaxationLength
%   % * First write (W131, D261)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - Check the value against the literature, and against cornering stiffness
%   % over carcass stiffness, which grows with the load (W144, Someday)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	requestedLength
	rollingRadii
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

flagCircumference = ischar(requestedLength) || isstring(requestedLength);
if flag_check_inputs
	if flagCircumference
		isGood = isscalar(string(requestedLength)) && strcmpi(requestedLength, "circumference");
	else
		isGood = isnumeric(requestedLength) && any(numel(requestedLength) == [1 numel(rollingRadii)]) ...
			&& all(isfinite(requestedLength(:))) && all(requestedLength(:) > 0);
	end
	if ~isGood
		error('fcn_VD_tireRelaxationLength:badLength', ...
			'The relaxation length must be "circumference", or a number of meters more than 0: one, or one per tire (%d).', numel(rollingRadii));
	end
end

%% Main code starts here
if flagCircumference
	relaxationLengths = 2*pi*rollingRadii(:);
else
	relaxationLengths = requestedLength(:).*ones(numel(rollingRadii), 1);
end

%% Plot the results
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
