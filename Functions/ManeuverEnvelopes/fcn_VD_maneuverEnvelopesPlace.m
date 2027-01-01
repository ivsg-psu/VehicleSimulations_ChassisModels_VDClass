function placedEnvelope = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose, options)
%% fcn_VD_maneuverEnvelopesPlace
% Puts a maneuver envelope, computed once in the vehicle frame, at a pose
% in the world: every path point, end pose and outline point is turned
% and shifted (fcn_VD_maneuverEnvelopesTransform). No new simulation is needed,
% because the kinematic bicycle at one speed (and st2dof starting with no
% sideways velocity and no yaw rate) moves the same way from any place and
% heading (design note Documentation_VDClass_ManeuverEnvelopes.md, section
% 2 step 5, section 3).
%
% FORMAT:
%
%      placedEnvelope = fcn_VD_maneuverEnvelopesPlace(envelope, vehiclePose, ...
%          (FigNum=...))
%
% INPUTS:
%
%      envelope: from fcn_VD_maneuverEnvelopesSimulate (vehicle frame).
%
%      vehiclePose: 1 x 3 [X0 Y0 phi], where the vehicle is in the world
%      (m, m, rad).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      FigNum: a figure number to plot the placed envelope. If -1, skips
%      input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      placedEnvelope: the same structure, with Poses, EndPoses and
%      OutlinePath in the world frame, and a new field PlacedAt =
%      vehiclePose. SweptArea does not change.
%
% DEPENDENCIES:
%
%      fcn_VD_maneuverEnvelopesTransform
%
% EXAMPLES:
%
%      placed = fcn_VD_maneuverEnvelopesPlace(envelope, [100 50 pi/4], FigNum=1);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesPlace
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopePlace
%   % * First write (W040 step 6)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPlace
%   % * Renamed from fcn_VD_maneuverEnvelopePlace so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesPlace
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Many poses at once (P x 3), if a planner needs it.

arguments
	envelope
	vehiclePose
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
	if ~isstruct(envelope) || ~all(isfield(envelope, {'Poses','EndPoses','OutlinePath'}))
		error('fcn_VD_maneuverEnvelopesPlace:badEnvelope', 'envelope must come from fcn_VD_maneuverEnvelopesSimulate.');
	end
	if isfield(envelope,'PlacedAt')
		error('fcn_VD_maneuverEnvelopesPlace:alreadyPlaced', 'envelope is already in the world frame; place the vehicle-frame envelope.');
	end
	if ~isnumeric(vehiclePose) || ~isequal(size(vehiclePose),[1 3])
		error('fcn_VD_maneuverEnvelopesPlace:badPose', 'vehiclePose must be 1 x 3 [X0 Y0 phi].');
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

% N x 3 x K  ->  (N K) x 3 rows, one transform for all, then back.
stackedPoses = reshape(permute(envelope.Poses, [1 3 2]), Ntimes*Nmaneuvers, 3);
stackedPlaced = fcn_VD_maneuverEnvelopesTransform(stackedPoses, vehiclePose, FigNum=-1);
placedPoses = permute(reshape(stackedPlaced, Ntimes, Nmaneuvers, 3), [1 3 2]);

placedEnvelope = envelope;
placedEnvelope.Poses = placedPoses;
placedEnvelope.EndPoses = fcn_VD_maneuverEnvelopesTransform(envelope.EndPoses, vehiclePose, FigNum=-1);
placedEnvelope.OutlinePath = fcn_VD_maneuverEnvelopesTransform(envelope.OutlinePath, vehiclePose, FigNum=-1);
placedEnvelope.PlacedAt = vehiclePose;

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	% Added to what is already in the figure, so several placed
	% envelopes can share one plot
	axesHandle = figHandle.CurrentAxes;
	if isempty(axesHandle)
		axesHandle = axes(figHandle);
	end
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	fill(axesHandle, placedEnvelope.OutlinePath(:,1), placedEnvelope.OutlinePath(:,2), [0.85 0.9 1], ...
		'EdgeColor', 'b', 'FaceAlpha', 0.6, 'HandleVisibility', 'off');
	plot(axesHandle, placedEnvelope.EndPoses(:,1), placedEnvelope.EndPoses(:,2), 'k.', 'HandleVisibility', 'off');
	plot(axesHandle, vehiclePose(1), vehiclePose(2), 'ro', 'MarkerFaceColor', 'r', 'HandleVisibility', 'off');
	xlabel(axesHandle, 'X (m)');
	ylabel(axesHandle, 'Y (m)');
	title(axesHandle, 'Maneuver envelope placed by a transform');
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
