function [flagBlocked, firstContactRow] = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBoxes, options)
%% fcn_VD_maneuverEnvelopesBlocked
% Which maneuvers of an envelope run into an obstacle: THE INVERSE MAP,
% "obstacle -> which maneuvers are unsafe" (design note
% Documentation_VDClass_ManeuverEnvelopes.md, section 2 step 6).
%
% The obstacles must already be grown by the vehicle's size and moved into
% the vehicle frame (fcn_VD_maneuverEnvelopesTransform, then
% fcn_VD_maneuverEnvelopesGrowObstacle), so the vehicle is one point, its CG. Then
% every point of every maneuver is checked against every grown box in one
% vectorized comparison: N x K points, no loop over maneuvers.
%
% The check uses the path's points only, so a box thinner than the
% distance traveled in one time step could be stepped over. A grown box is
% at least the vehicle's length long (about 4.5 m), and at 30 m/s with
% steps of 0.01 s the points are 0.3 m apart, so this does not happen in
% normal use; the time step should stay below (grown length)/(speed).
%
% FORMAT:
%
%      [flagBlocked, firstContactRow] = fcn_VD_maneuverEnvelopesBlocked(envelope, ...
%          grownBoxes, (FigNum=...))
%
% INPUTS:
%
%      envelope: from fcn_VD_maneuverEnvelopesSimulate, in the vehicle frame.
%
%      grownBoxes: B x 4, one grown obstacle per row, [xMin xMax yMin yMax]
%      in the vehicle frame (from fcn_VD_maneuverEnvelopesGrowObstacle).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot blocked (red) and clear (green)
%      maneuvers. If -1, skips input checks and plotting (fast mode).
%      Default [].
%
% OUTPUTS:
%
%      flagBlocked: 1 x K logical, true where maneuver k enters any grown
%      box.
%
%      firstContactRow: 1 x K, the row (time index) of the first contact,
%      NaN where there is none; envelope.Times(firstContactRow) is when.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      [flagBlocked, firstContactRow] = fcn_VD_maneuverEnvelopesBlocked(envelope, [30 35 -1 1], FigNum=1);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesBlocked
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverBlocked
%   % * First write (W040 step 6; design note section 2 step 6)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesBlocked
%   % * Renamed from fcn_VD_maneuverBlocked so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesBlocked
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Moving obstacles: a box per time row.

arguments
	envelope
	grownBoxes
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
	if ~isstruct(envelope) || ~isfield(envelope,'Poses')
		error('fcn_VD_maneuverEnvelopesBlocked:badEnvelope', 'envelope must come from fcn_VD_maneuverEnvelopesSimulate.');
	end
	if isfield(envelope,'PlacedAt')
		error('fcn_VD_maneuverEnvelopesBlocked:placedEnvelope', ...
			'envelope must be in the vehicle frame; move the obstacles into the vehicle frame instead.');
	end
	if ~isnumeric(grownBoxes) || size(grownBoxes,2)~=4 || any(grownBoxes(:,2) < grownBoxes(:,1)) || any(grownBoxes(:,4) < grownBoxes(:,3))
		error('fcn_VD_maneuverEnvelopesBlocked:badBoxes', 'grownBoxes must be B x 4 rows [xMin xMax yMin yMax], min <= max.');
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
[Ntimes, ~, Nmaneuvers] = size(envelope.Poses);
pathX = reshape(envelope.Poses(:,1,:), Ntimes, Nmaneuvers);          % N x K
pathY = reshape(envelope.Poses(:,2,:), Ntimes, Nmaneuvers);          % N x K

flagInside = false(Ntimes, Nmaneuvers);
for ith_box = 1:size(grownBoxes,1)   % a few boxes; the N x K check is vectorized
	box = grownBoxes(ith_box,:);
	flagInside = flagInside | (pathX >= box(1) & pathX <= box(2) & pathY >= box(3) & pathY <= box(4));
end
flagBlocked = any(flagInside, 1);
[~, firstContactRow] = max(flagInside, [], 1);      % first true in each column
firstContactRow = double(firstContactRow);
firstContactRow(~flagBlocked) = NaN;

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	for ith_box = 1:size(grownBoxes,1)
		box = grownBoxes(ith_box,:);
		fill(axesHandle, box([1 2 2 1]), box([3 3 4 4]), [1 0.85 0.85], 'EdgeColor', 'r', 'HandleVisibility', 'off');
	end
	plotEvery = max(1, floor(Nmaneuvers/60));
	for ith_maneuver = 1:plotEvery:Nmaneuvers
		if flagBlocked(ith_maneuver)
			plot(axesHandle, pathX(:,ith_maneuver), pathY(:,ith_maneuver), 'r-', 'HandleVisibility', 'off');
		else
			plot(axesHandle, pathX(:,ith_maneuver), pathY(:,ith_maneuver), 'g-', 'HandleVisibility', 'off');
		end
	end
	plot(axesHandle, nan, nan, 'g-', 'DisplayName', 'clear');
	plot(axesHandle, nan, nan, 'r-', 'DisplayName', 'blocked');
	xlabel(axesHandle, 'x, vehicle frame (m)');
	ylabel(axesHandle, 'y, vehicle frame (m)');
	title(axesHandle, sprintf('%d of %d maneuvers blocked', sum(flagBlocked), Nmaneuvers));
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
