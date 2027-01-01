function envelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, curvature, options)
%% fcn_VD_maneuverEnvelopesCorrectForCurve
% The maneuver envelope of a car that is already in a steady turn, found
% from the curvature of the road by looking it up, not by simulating:
% every point of every path of the base envelope (a car going straight)
% gets its own small shift from the table made by
% fcn_VD_maneuverEnvelopesTurnTable (Sean, D296).
%
% The result starts at the origin, with the car moving along +X, the
% road's direction. So fcn_VD_maneuverEnvelopesPlace puts it on the map
% with the ROAD's heading at that point. (The car's nose points a little
% into the turn: Poses(1,3) holds that angle.)
%
% How it works: the curvature gives the steering that holds the turn; the
% two stored turns on either side of that steering are blended in a
% straight line. A right turn uses the mirror image of the left turn.
%
% FORMAT:
%
%      envelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, ...
%          curvature, (FigNum=...))
%
% INPUTS:
%
%      turnTable: from fcn_VD_maneuverEnvelopesTurnTable.
%
%      curvature: one number, 1/radius of the road, in 1/m. Positive turns
%      left, negative right, 0 is straight. It must lie inside the table:
%      a tighter turn stops with an error, since the table knows nothing
%      about it.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the envelope with and without the
%      correction. If -1, skips input checks and plotting (fast mode; the
%      check that the curvature lies inside the table is always made).
%      Default [].
%
% OUTPUTS:
%
%      envelope: a structure as fcn_VD_maneuverEnvelopesSimulate gives, with
%      one more field, Curvature.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      envelope = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150);
%      placed = fcn_VD_maneuverEnvelopesPlace(envelope, [100 50 pi/4]);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesCorrectForCurve
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCorrectForCurve
%   % * First write (W159, D296, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesCorrectForCurve
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - Many curvatures at once, if a planner needs it.

arguments
	turnTable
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
	if ~isstruct(turnTable) || ~all(isfield(turnTable, {'BaseEnvelope','Corrections','StoredSteering','CurveCurvatures','CurveSteering'}))
		error('fcn_VD_maneuverEnvelopesCorrectForCurve:badTable', 'turnTable must come from fcn_VD_maneuverEnvelopesTurnTable.');
	end
	if ~isnumeric(curvature) || ~isscalar(curvature) || ~isfinite(curvature)
		error('fcn_VD_maneuverEnvelopesCorrectForCurve:badCurvature', 'curvature must be one finite number (1/m).');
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
largestCurvature = turnTable.CurveCurvatures(end);
if abs(curvature) > largestCurvature*(1 + 1E-9)
	error('fcn_VD_maneuverEnvelopesCorrectForCurve:outsideTable', ...
		'A turn of %.1f m radius is tighter than the table''s tightest (%.1f m).', 1/abs(curvature), 1/largestCurvature);
end

% The two stored turns on either side, and how far between them
steering = interp1(turnTable.CurveCurvatures, turnTable.CurveSteering, min(abs(curvature), largestCurvature));
storedSteering = turnTable.StoredSteering;
lowerTurn = find(storedSteering <= steering, 1, 'last');
lowerTurn = min(lowerTurn, numel(storedSteering) - 1);
share = (steering - storedSteering(lowerTurn))/(storedSteering(lowerTurn+1) - storedSteering(lowerTurn));
corrections = (1 - share)*turnTable.Corrections(:,:,:,lowerTurn) + share*turnTable.Corrections(:,:,:,lowerTurn+1);

% A right turn: the mirror image. The paths change places (rightmost and
% leftmost), and left becomes right
if curvature < 0
	corrections = corrections(:,:,end:-1:1).*[1 -1 -1];
end

% Add each point's shift, along and to the left of the base path there
basePoses = turnTable.BaseEnvelope.Poses;
cosBase = cos(basePoses(:,3,:));
sinBase = sin(basePoses(:,3,:));
poses = basePoses;
poses(:,1,:) = basePoses(:,1,:) + cosBase.*corrections(:,1,:) - sinBase.*corrections(:,2,:);
poses(:,2,:) = basePoses(:,2,:) + sinBase.*corrections(:,1,:) + cosBase.*corrections(:,2,:);
poses(:,3,:) = basePoses(:,3,:) + corrections(:,3,:);

Nmaneuvers = size(poses,3);
endPoses = reshape(poses(end,:,:), 3, Nmaneuvers)';
envelope = turnTable.BaseEnvelope;
envelope.Poses = poses;
envelope.EndPoses = endPoses;
envelope.OutlinePath = [poses(:,1:2,1); endPoses(2:end-1,1:2); flipud(poses(:,1:2,Nmaneuvers))];
envelope.SweptArea = polyarea(envelope.OutlinePath(:,1), envelope.OutlinePath(:,2));
envelope.Curvature = curvature;

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	baseOutline = turnTable.BaseEnvelope.OutlinePath;
	plot(axesHandle, baseOutline(:,1), baseOutline(:,2), '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 3, 'DisplayName', 'going straight');
	plot(axesHandle, envelope.OutlinePath(:,1), envelope.OutlinePath(:,2), 'b-', 'LineWidth', 1.5, 'DisplayName', 'corrected for the curve');
	xlabel(axesHandle, 'X, along the road at the start (m)');
	ylabel(axesHandle, 'Y, to its left (m)');
	title(axesHandle, sprintf('Maneuver envelope on a curve of %.4f 1/m (%.1f m/s)', curvature, envelope.Speed));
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
