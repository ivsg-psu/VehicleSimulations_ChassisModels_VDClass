function [grownBox, growth] = fcn_VD_maneuverEnvelopesGrowObstacle(obstacleCorners, options)
%% fcn_VD_maneuverEnvelopesGrowObstacle
% Grows an obstacle by the vehicle's size, so the whole vehicle can be
% treated as ONE point (its CG): the vehicle's body touches the obstacle
% exactly when its CG enters the grown obstacle (design note
% Documentation_VDClass_ManeuverEnvelopes.md, section 7; D041 to D043).
% Checking one point against one rectangle is a single comparison, so all
% K maneuvers and all N times are checked at once.
%
% The obstacle is given in the vehicle frame (x forward along the
% vehicle's heading at the START of the maneuver, y left; use
% fcn_VD_maneuverEnvelopesTransform to move it there). Its bounding box in that
% frame is grown:
%   * toward the vehicle (smaller x) by the CG-to-front-bumper distance:
%     the front bumper touches the near face first;
%   * away from the vehicle (larger x) by the CG-to-rear-bumper distance:
%     the rear bumper clears the far face last;
%   * sideways by half the vehicle's width on each side.
% The vehicle's heading change during the maneuver is ignored (D042: small
% at highway speed); script_test_fcn_VD_maneuverEnvelopesGrowObstacle measures the
% error against an exact check of the vehicle's box.
%
% FORMAT:
%
%      [grownBox, growth] = fcn_VD_maneuverEnvelopesGrowObstacle(obstacleCorners, ...
%          (VehicleParameters=...), (Width=...), (CGToFrontBumper=...), ...
%          (CGToRearBumper=...), (FigNum=...))
%
% INPUTS:
%
%      obstacleCorners: M x 2 [x y] points of the obstacle's outline, in
%      the vehicle frame (m). A box rotated in that frame is replaced by
%      its bounding box (larger, so on the safe side).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      VehicleParameters: a standard vehicle structure with
%      DistancesWidth, DistancesWheelbase, DistancesCGFromRearAxle,
%      DistancesFrontOverhang, DistancesRearOverhang (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat). If given, it sets
%      the three sizes below. Default [] (use the sizes below).
%
%      Width: vehicle width, m. Default 1.745 (2013 Prius, D043).
%
%      CGToFrontBumper: m, a + front overhang. Default 1.994 (2013 Prius).
%
%      CGToRearBumper: m, b + rear overhang. Default 2.486 (2013 Prius).
%
%      FigNum: a figure number to plot the obstacle and the grown box. If
%      -1, skips input checks and plotting (fast mode). Default [].
%
% OUTPUTS:
%
%      grownBox: 1 x 4 [xMin xMax yMin yMax], the grown obstacle in the
%      vehicle frame (m).
%
%      growth: a structure with Width, CGToFrontBumper, CGToRearBumper
%      (the sizes used) and ObstacleBox (the bounding box before growing).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      cube = 0.127*[-1 -1; 1 -1; 1 1; -1 1] + [30 0];   % 10 in cube, 30 m ahead
%      grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(cube, FigNum=1);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesGrowObstacle
%     for a full test suite.
%
% This function was written on 2026_12_04 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverGrowObstacle
%   % * First write (W040 step 7; design note section 7.2)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesGrowObstacle
%   % * Renamed from fcn_VD_maneuverGrowObstacle so the name points to its folder (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesGrowObstacle
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - Growth that follows the heading change (the 7 m corner case, 7.4).

arguments
	obstacleCorners
	options.VehicleParameters = []
	options.Width = 1.745
	options.CGToFrontBumper = 1.994
	options.CGToRearBumper = 2.486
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
	if ~isnumeric(obstacleCorners) || size(obstacleCorners,2)~=2 || size(obstacleCorners,1) < 1 || any(isnan(obstacleCorners(:)))
		error('fcn_VD_maneuverEnvelopesGrowObstacle:badObstacle', 'obstacleCorners must be M x 2 [x y], no NaN.');
	end
	if ~isempty(options.VehicleParameters)
		neededFields = {'DistancesWidth','DistancesWheelbase','DistancesCGFromRearAxle','DistancesFrontOverhang','DistancesRearOverhang'};
		if ~isstruct(options.VehicleParameters) || ~all(isfield(options.VehicleParameters, neededFields))
			error('fcn_VD_maneuverEnvelopesGrowObstacle:badVehicle', 'VehicleParameters must have the fields %s.', strjoin(neededFields, ', '));
		end
	end
	sizes = [options.Width options.CGToFrontBumper options.CGToRearBumper];
	if ~isnumeric(sizes) || numel(sizes)~=3 || any(sizes < 0)
		error('fcn_VD_maneuverEnvelopesGrowObstacle:badSizes', 'Width, CGToFrontBumper and CGToRearBumper must each be one number, at least 0.');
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
if isempty(options.VehicleParameters)
	vehicleWidth = options.Width;
	cgToFrontBumper = options.CGToFrontBumper;
	cgToRearBumper = options.CGToRearBumper;
else
	vehicle = options.VehicleParameters;
	cgToRearAxle = vehicle.DistancesCGFromRearAxle;
	vehicleWidth = vehicle.DistancesWidth;
	cgToFrontBumper = (vehicle.DistancesWheelbase - cgToRearAxle) + vehicle.DistancesFrontOverhang;
	cgToRearBumper = cgToRearAxle + vehicle.DistancesRearOverhang;
end

obstacleBox = [min(obstacleCorners(:,1)) max(obstacleCorners(:,1)) min(obstacleCorners(:,2)) max(obstacleCorners(:,2))];
grownBox = obstacleBox + [-cgToFrontBumper, cgToRearBumper, -vehicleWidth/2, vehicleWidth/2];

growth = struct('Width', vehicleWidth, 'CGToFrontBumper', cgToFrontBumper, ...
	'CGToRearBumper', cgToRearBumper, 'ObstacleBox', obstacleBox);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	axis(axesHandle,'equal');
	grownOutline = fcn_INTERNAL_boxOutline(grownBox);
	fill(axesHandle, grownOutline(:,1), grownOutline(:,2), [1 0.85 0.85], 'EdgeColor', 'r', 'DisplayName', 'grown obstacle (for the CG)');
	fill(axesHandle, obstacleCorners(:,1), obstacleCorners(:,2), 'k', 'DisplayName', 'obstacle');
	% The vehicle's box at the moment of contact: from the front, and from each side
	contactCG = [grownBox(1) mean(grownBox(3:4)); mean(grownBox(1:2)) grownBox(3); mean(grownBox(1:2)) grownBox(4)];
	for ith_contact = 1:size(contactCG,1)
		vehicleBox = [contactCG(ith_contact,1)-cgToRearBumper contactCG(ith_contact,1)+cgToFrontBumper ...
			contactCG(ith_contact,2)-vehicleWidth/2 contactCG(ith_contact,2)+vehicleWidth/2];
		vehicleOutline = fcn_INTERNAL_boxOutline(vehicleBox);
		plot(axesHandle, vehicleOutline(:,1), vehicleOutline(:,2), 'b-', 'HandleVisibility', 'off');
		plot(axesHandle, contactCG(ith_contact,1), contactCG(ith_contact,2), 'b+', 'HandleVisibility', 'off');
	end
	plot(axesHandle, nan, nan, 'b-', 'DisplayName', 'vehicle at contact (+ = CG)');
	xlabel(axesHandle, 'x, vehicle frame (m)');
	ylabel(axesHandle, 'y, vehicle frame (m)');
	title(axesHandle, sprintf('Grown obstacle: %.2f m along, %.2f m across', grownBox(2)-grownBox(1), grownBox(4)-grownBox(3)));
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

%% fcn_INTERNAL_boxOutline
function outline = fcn_INTERNAL_boxOutline(box)
% Closed outline of a box [xMin xMax yMin yMax]
outline = [box(1) box(3); box(2) box(3); box(2) box(4); box(1) box(4); box(1) box(3)];
end % Ends fcn_INTERNAL_boxOutline
