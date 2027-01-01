function transformedPoints = fcn_VD_maneuverEnvelopesTransform(points, vehiclePose, options)
%% fcn_VD_maneuverEnvelopesTransform
% Moves points (or poses) between a vehicle's own frame and the world
% frame: one rotation and one shift (a rigid transform), for any number of
% points at once (design note Documentation_VDClass_ManeuverEnvelopes.md,
% section 2 steps 5 and 6).
%
%   vehicle frame: origin at the vehicle's reference point (the CG), x
%                  forward along its heading, y to its left.
%   world frame:   the map's X, Y (ENU), heading measured from +X toward +Y.
%
% vehicle -> world:  [X;Y] = R(phi) [x;y] + [X0;Y0],  heading + phi
% world -> vehicle:  [x;y] = R(phi)' ([X;Y] - [X0;Y0]), heading - phi
% where R(phi) = [cos(phi) -sin(phi); sin(phi) cos(phi)] and vehiclePose
% = [X0 Y0 phi].
%
% Placing an envelope computed once in the vehicle frame is "vehicle ->
% world"; moving an obstacle into the vehicle frame (the inverse map) is
% "world -> vehicle".
%
% FORMAT:
%
%      transformedPoints = fcn_VD_maneuverEnvelopesTransform(points, vehiclePose, ...
%          (Direction=...), (FigNum=...))
%
% INPUTS:
%
%      points: M x 2 [x y] points, or M x 3 [x y heading] poses (m, m,
%      rad). Rows of NaN stay NaN.
%
%      vehiclePose: 1 x 3 [X0 Y0 phi], the vehicle's pose in the world
%      (m, m, rad).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      Direction: "vehicleToWorld" (default) or "worldToVehicle".
%
%      FigNum: a figure number to plot the points before and after. If
%      -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      transformedPoints: the same size as points, in the other frame.
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      corners = [10 -1; 12 -1; 12 1; 10 1];         % a box, world frame
%      inVehicleFrame = fcn_VD_maneuverEnvelopesTransform(corners, [5 0 pi/2], ...
%          Direction="worldToVehicle");
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesTransform
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverTransform
%   % * First write (W040 step 6). Plain rotation and shift, so that M can
%   %   be very large; fcn_VD_createTransformMatrix gives the same 4 x 4
%   %   homogeneous form (checked in the test script).
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesTransform
%   % * Renamed from fcn_VD_maneuverTransform so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesTransform
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)

arguments
	points
	vehiclePose
	options.Direction = "vehicleToWorld"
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
	if ~isnumeric(points) || ~ismatrix(points) || ~any(size(points,2)==[2 3])
		error('fcn_VD_maneuverEnvelopesTransform:badPoints', 'points must be M x 2 [x y] or M x 3 [x y heading].');
	end
	if ~isnumeric(vehiclePose) || ~isequal(size(vehiclePose),[1 3])
		error('fcn_VD_maneuverEnvelopesTransform:badPose', 'vehiclePose must be 1 x 3 [X0 Y0 phi].');
	end
	if ~any(options.Direction==["vehicleToWorld","worldToVehicle"])
		error('fcn_VD_maneuverEnvelopesTransform:badDirection', 'Direction must be "vehicleToWorld" or "worldToVehicle".');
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
cosPhi = cos(vehiclePose(3));
sinPhi = sin(vehiclePose(3));
transformedPoints = points;
if options.Direction=="vehicleToWorld"
	transformedPoints(:,1) = vehiclePose(1) + cosPhi*points(:,1) - sinPhi*points(:,2);
	transformedPoints(:,2) = vehiclePose(2) + sinPhi*points(:,1) + cosPhi*points(:,2);
	headingChange = vehiclePose(3);
else
	shiftedX = points(:,1) - vehiclePose(1);
	shiftedY = points(:,2) - vehiclePose(2);
	transformedPoints(:,1) =  cosPhi*shiftedX + sinPhi*shiftedY;
	transformedPoints(:,2) = -sinPhi*shiftedX + cosPhi*shiftedY;
	headingChange = -vehiclePose(3);
end
if 3==size(points,2)
	transformedPoints(:,3) = points(:,3) + headingChange;
end

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	plot(axesHandle, points(:,1), points(:,2), 'b.-', 'DisplayName', 'given');
	plot(axesHandle, transformedPoints(:,1), transformedPoints(:,2), 'r.-', 'DisplayName', 'transformed');
	plot(axesHandle, vehiclePose(1), vehiclePose(2), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'vehicle pose');
	quiver(axesHandle, vehiclePose(1), vehiclePose(2), cosPhi, sinPhi, 0, 'k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
	xlabel(axesHandle, 'x or X (m)');
	ylabel(axesHandle, 'y or Y (m)');
	title(axesHandle, sprintf('Transform %s', options.Direction));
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
