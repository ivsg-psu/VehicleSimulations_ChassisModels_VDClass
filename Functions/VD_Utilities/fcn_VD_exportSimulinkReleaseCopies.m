function filesWritten = fcn_VD_exportSimulinkReleaseCopies(sourceModel, options)
%% fcn_VD_exportSimulinkReleaseCopies
% Rebuilds the per-release copies of a Simulink model from its newest copy.
% Several models in this repository are kept once per MATLAB release, for
% example mdl_VD_st2dof_R2018b_SLX.slx ... mdl_VD_st2dof_R2025b_SLX.slx,
% so students on an older MATLAB can open them. Only the newest copy is
% edited; this function saves it again in each older release's file format
% (Simulink.exportToVersion), under the same name with that release's tag.
%
% Nothing in the source model is changed. Copies that exist already are
% overwritten, so after a run every copy matches the source.
%
% FORMAT:
%
%      filesWritten = fcn_VD_exportSimulinkReleaseCopies(sourceModel,
%          (Releases=..., OutputFolder=..., FigNum=...))
%
% INPUTS:
%
%      sourceModel: the name of the newest copy, with or without .slx, for
%      example 'mdl_VD_st2dof_R2025b_SLX'. The name must end in
%      _R<year><a or b>_SLX. It is found on the MATLAB path, or may be given
%      as a full path.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      Releases: the releases to write, as a cell array of text, for example
%      {'R2024a','R2024b'}. Default: every release from R2018b up to the one
%      before the source's (the releases this repository keeps copies for).
%
%      OutputFolder: where the copies go. Default: the source model's folder.
%
%      FigNum: no plot is made. Any value other than -1 prints each file
%      written. -1 skips input checks and printing (fast mode).
%      Default: [] (no printing).
%
% OUTPUTS:
%
%      filesWritten: an Nx1 cell array with the full path of each copy
%      written, in the order of Releases.
%
% DEPENDENCIES:
%
%      Simulink (load_system, Simulink.exportToVersion)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_exportSimulinkReleaseCopies
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_exportSimulinkReleaseCopies
%   % * First write (W013, from VDCore's W041): the per-release .slx
%   %   copies rebuilt from the newest one.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_exportSimulinkReleaseCopies
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	sourceModel (1,:) char
	options.Releases = []
	options.OutputFolder (1,:) char = ''
	options.FigNum = []
end

%% Debugging and Input checks
flag_max_speed = isequal(options.FigNum,-1);
flag_do_debug = 0;
flag_check_inputs = 1;
if ~flag_max_speed
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
else
	flag_check_inputs = 0;
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
end

% The source's name, without folder or .slx, splits into a stem and its
% release tag: mdl_VD_st2dof + R2025b
[sourceFolder, sourceName] = fileparts(sourceModel);
nameParts = regexp(sourceName, '^(?<stem>.+)_(?<release>R\d{4}[ab])_SLX$', 'names');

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
	if isempty(nameParts)
		error('fcn_VD_exportSimulinkReleaseCopies:badName', ...
			'The source model name must end in _R<year><a or b>_SLX, as in mdl_VD_st2dof_R2025b_SLX; got %s.', sourceName);
	end
	if ~isempty(options.Releases) && (~iscell(options.Releases) || ...
			~all(cellfun(@(releaseText) ischar(releaseText) && ~isempty(regexp(releaseText, '^R\d{4}[ab]$', 'once')), options.Releases)))
		error('fcn_VD_exportSimulinkReleaseCopies:badReleases', ...
			'Releases must be a cell array of release names such as {''R2024a'',''R2024b''}.');
	end
end

flag_do_print = ~isempty(options.FigNum) && ~flag_max_speed;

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

% Find the source file
if isempty(sourceFolder)
	sourceFile = which([sourceName '.slx']);
	if isempty(sourceFile)
		error('fcn_VD_exportSimulinkReleaseCopies:notFound', '%s.slx is not on the MATLAB path.', sourceName);
	end
	sourceFolder = fileparts(sourceFile);
else
	sourceFile = fullfile(sourceFolder, [sourceName '.slx']);
end

% Which releases
releasesToWrite = options.Releases;
if isempty(releasesToWrite)
	releasesToWrite = fcn_INTERNAL_releasesBefore(nameParts.release);
end

% Where
outputFolder = options.OutputFolder;
if isempty(outputFolder)
	outputFolder = sourceFolder;
end
if ~isfolder(outputFolder)
	mkdir(outputFolder);
end

% Load the source (and close it afterwards if this function opened it)
flagWasLoaded = bdIsLoaded(sourceName);
if ~flagWasLoaded
	load_system(sourceFile);
	closeSource = onCleanup(@() close_system(sourceName, 0)); %#ok<NASGU>
end

filesWritten = cell(numel(releasesToWrite),1);
for ith_release = 1:numel(releasesToWrite)
	targetName = sprintf('%s_%s_SLX', nameParts.stem, releasesToWrite{ith_release});
	targetFile = fullfile(outputFolder, [targetName '.slx']);
	% A model that is open cannot be overwritten
	if bdIsLoaded(targetName)
		close_system(targetName, 0);
	end
	Simulink.exportToVersion(sourceName, targetFile, releasesToWrite{ith_release});
	filesWritten{ith_release} = targetFile;
	if flag_do_print
		fprintf(1, 'Wrote %s\n', targetFile);
	end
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

%% fcn_INTERNAL_releasesBefore
function releaseList = fcn_INTERNAL_releasesBefore(newestRelease)
% Every release from R2018b up to the one before newestRelease, oldest
% first: R2018b, R2019a, R2019b, ...
newestYear = str2double(newestRelease(2:5));
newestHalf = newestRelease(6);
releaseList = {};
for thisYear = 2018:newestYear
	for thisHalf = 'ab'
		if (thisYear == 2018 && thisHalf == 'a') || (thisYear == newestYear && thisHalf >= newestHalf)
			continue
		end
		releaseList{end+1,1} = sprintf('R%d%s', thisYear, thisHalf); %#ok<AGROW>
	end
end
end % Ends fcn_INTERNAL_releasesBefore
