function swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, curvature, options)
%% fcn_VD_maneuverEnvelopesSwervePaths
% Looks up the paths of all swerves in a table for a road of a given
% curvature, with no new simulation. The table comes from
% fcn_VD_maneuverEnvelopesSwerveTable, which explains the swerve.
%
% The two stored turns nearest to this curvature are blended, by the
% steering that holds the turn.
%
% FORMAT:
%
%      swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, curvature, (FigNum=...))
%
% INPUTS:
%
%      swerveTable: from fcn_VD_maneuverEnvelopesSwerveTable.
%
%      curvature: of the car's own lane line, 1/m, positive for a curve to
%      the left. Outside the table the function stops with an error, also
%      in fast mode.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the swerves at full amplitude. If
%      -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      swerves: a structure, for N instants, P periods and A shares, with
%          Distances         N x P x A, along the car's own lane line, m
%          Offsets           N x P x A, moved to the left of that line, m
%          Headings          N x P x A, the nose's angle from the road, rad
%          Periods           1 x P, s
%          AmplitudeShares   1 x A, from 0 (no swerve) to 1
%          FullAmplitudes    P x 1, rad, for a share of 1
%          HoldingSteering   rad, holds this curve
%          Curvature         the curvature asked for
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      swerves = fcn_VD_maneuverEnvelopesSwervePaths(swerveTable, 1/250);
%      plot(swerves.Distances(:,:,end), swerves.Offsets(:,:,end));
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesSwervePaths
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSwervePaths
%   % * First write (W159, D299, D300)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesSwervePaths
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

arguments
	swerveTable
	curvature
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
	neededFields = {'Paths','PeriodShares','TimesAfter','Periods','AmplitudeShares','FullAmplitudes','Curvatures','HoldingSteering','CurveCurvatures','CurveSteering','Speed'};
	if ~isstruct(swerveTable) || ~all(isfield(swerveTable, neededFields))
		error('fcn_VD_maneuverEnvelopesSwervePaths:badTable', 'swerveTable must come from fcn_VD_maneuverEnvelopesSwerveTable.');
	end
	if ~isnumeric(curvature) || ~isscalar(curvature) || ~isfinite(curvature)
		error('fcn_VD_maneuverEnvelopesSwervePaths:badCurvature', 'curvature must be one finite number (1/m).');
	end
end

flag_do_plots = ~flag_max_speed && ~isempty(options.FigNum);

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
largestCurvature = swerveTable.Curvatures(end);
if abs(curvature) > largestCurvature*(1 + 1E-9)
	error('fcn_VD_maneuverEnvelopesSwervePaths:outsideTable', ...
		'The table holds turns down to a radius of %.1f m; this one is %.1f m.', 1/largestCurvature, 1/abs(curvature));
end

% The two stored turns on either side, and how far between them
holdingSteering = sign(curvature)*interp1(swerveTable.CurveCurvatures, swerveTable.CurveSteering, min(abs(curvature), largestCurvature));
storedSteering = swerveTable.HoldingSteering;
lower = min(max(sum(storedSteering <= holdingSteering), 1), numel(storedSteering) - 1);
upperShare = (holdingSteering - storedSteering(lower))/(storedSteering(lower+1) - storedSteering(lower));
paths = (1 - upperShare)*swerveTable.Paths(:,:,:,:,lower) + upperShare*swerveTable.Paths(:,:,:,:,lower+1);

Ninstants = numel(swerveTable.PeriodShares);
Nperiods = numel(swerveTable.Periods);
Nshares = numel(swerveTable.AmplitudeShares);
steadyDistances = swerveTable.Speed*(swerveTable.PeriodShares*swerveTable.Periods + swerveTable.TimesAfter);
swerves = struct( ...
	'Distances', steadyDistances + reshape(paths(:,1,:,:), Ninstants, Nperiods, Nshares), ...
	'Offsets', reshape(paths(:,2,:,:), Ninstants, Nperiods, Nshares), ...
	'Headings', reshape(paths(:,3,:,:), Ninstants, Nperiods, Nshares), ...
	'Periods', swerveTable.Periods, ...
	'AmplitudeShares', swerveTable.AmplitudeShares, ...
	'FullAmplitudes', (1 - upperShare)*swerveTable.FullAmplitudes(:,lower) + upperShare*swerveTable.FullAmplitudes(:,lower+1), ...
	'HoldingSteering', holdingSteering, ...
	'Curvature', curvature);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plot(axesHandle, swerves.Distances(:,:,end), swerves.Offsets(:,:,end), 'b-', 'LineWidth', 1.5);
	xlabel(axesHandle, 'Distance along the lane (m)');
	ylabel(axesHandle, 'Moved to the left (m)');
	title(axesHandle, sprintf('Swerves of %.1f to %.1f s, curvature %.4f 1/m', swerves.Periods(1), swerves.Periods(end), curvature));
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
