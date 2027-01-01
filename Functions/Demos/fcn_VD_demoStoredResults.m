function [results, flagLoaded] = fcn_VD_demoStoredResults(runsFile, settings, computeFunction, options)
%% fcn_VD_demoStoredResults
% Lets a demo start at once: its slow calculations are done one time and
% kept in a file, and loaded from there after that.
%
% The file keeps the settings its results were made with. When any setting
% differs (a speed, a list of gains, the vehicle), the results are computed
% again and the file is rewritten. What it cannot notice is a change in the
% library's own code: for that, Recompute=true computes again and compares,
% and the demos' tests do so.
%
% FORMAT:
%
%      [results, flagLoaded] = fcn_VD_demoStoredResults(runsFile, ...
%          settings, computeFunction, (Recompute=...), (ComputeTime=...), ...
%          (FigNum=...))
%
% INPUTS:
%
%      runsFile: the file's name, by habit
%      fullfile('Data', 'demoData_<topic>.mat').
%
%      settings: a structure with everything the results depend on.
%
%      computeFunction: a function handle, results = computeFunction(settings).
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      Recompute: true computes even when the stored results fit the
%      settings. If the new ones are the same (to 1E-9 of each value), the
%      file is left alone; if not, it is rewritten with a warning. Default
%      false.
%
%      ComputeTime: about how long computing takes, as text for the message
%      the user sees meanwhile, such as "about 10 s". Default "about a
%      minute".
%
%      FigNum: -1 skips the messages. There is no plot. Default [].
%
% OUTPUTS:
%
%      results: what computeFunction gave, now or when it was stored.
%
%      flagLoaded: true when the results came from the file.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_demoStoredResults
%     for a full test suite.
%
% This function was written on 2026_12_22 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoStoredResults
%   % * First write (Sean, 11:10 PM: "Could we simply save the calculations
%   %   in a mat file once"; D275)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoStoredResults
%   % * Option ComputeTime: the message says how long this demo takes
%   %   (it said "about a minute" for all)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_demoStoredResults
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - script_demo_VD_tuneLookAhead and script_demo_VD_workZoneGravel have
%   this written out in full; they could call it

arguments
	runsFile {mustBeTextScalar}
	settings (1,1) struct
	computeFunction (1,1) function_handle
	options.Recompute (1,1) logical = false
	options.ComputeTime {mustBeTextScalar} = "about a minute"
	options.FigNum = []
end

%% Debugging and Input checks
flag_do_print = ~isequal(options.FigNum, -1);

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
% The arguments block above checks the inputs; the rest is checked where it is used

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
results = [];
flagLoaded = false;
if isfile(runsFile)
	stored = load(runsFile);
	if isfield(stored, 'settings') && isfield(stored, 'results') && isequaln(stored.settings, settings)
		results = stored.results;
		flagLoaded = true;
	elseif flag_do_print
		fprintf(1, 'The results stored in %s were made with other settings: computing them again.\n', runsFile);
	end
end

if ~flagLoaded || options.Recompute
	if flag_do_print
		fprintf(1, 'Computing this demo''s results, for %s (once; %s)...\n', runsFile, options.ComputeTime);
	end
	newResults = computeFunction(settings);
	if flagLoaded && fcn_INTERNAL_isSame(results, newResults)
		return   % the stored results still hold
	end
	if flagLoaded
		warning('fcn_VD_demoStoredResults:changed', ...
			'The results in %s no longer match the code: the file is rewritten. Look at the demo before committing it.', runsFile);
	end
	results = newResults;
	flagLoaded = false;
	save(runsFile, 'settings', 'results');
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
% Nothing more is plotted here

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

%% fcn_INTERNAL_isSame
function flagSame = fcn_INTERNAL_isSame(first, second)
% The same, with numbers allowed to differ by 1E-9 of their size (and of
% the largest number beside them), so round-off on another computer passes
if ~strcmp(class(first), class(second)) || ~isequal(size(first), size(second))
	flagSame = false;
elseif isstruct(first)
	names = fieldnames(first);
	flagSame = isequal(sort(names), sort(fieldnames(second)));
	for ith_element = 1:numel(first)
		for ith_name = 1:numel(names)
			flagSame = flagSame && fcn_INTERNAL_isSame(first(ith_element).(names{ith_name}), second(ith_element).(names{ith_name}));
		end
	end
elseif iscell(first)
	flagSame = true;
	for ith_cell = 1:numel(first)
		flagSame = flagSame && fcn_INTERNAL_isSame(first{ith_cell}, second{ith_cell});
	end
elseif isfloat(first)
	finiteValues = abs(first(isfinite(first)));
	allowed = 1E-9*max([1; finiteValues(:)]);
	flagSame = isequal(isnan(first), isnan(second)) && ...
		all(abs(first(:) - second(:)) <= allowed | isnan(first(:)) | first(:) == second(:));
else
	flagSame = isequaln(first, second);
end
end % Ends fcn_INTERNAL_isSame
