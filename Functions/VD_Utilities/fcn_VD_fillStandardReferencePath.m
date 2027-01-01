function [referencePath, pathInfo, allPathNames] = fcn_VD_fillStandardReferencePath(pathName, options)
%% fcn_VD_fillStandardReferencePath
% The ONE place where VDClass's standard REFERENCE PATHS are defined (the
% sister of fcn_VD_fillStandardTestCase, README guideline D1). A reference
% path is the line a driver steering controller tries to follow: the
% vehicle is not forced onto it, it is steered toward it. Every closed-loop
% test and homework example should get its paths from here, so all
% controllers are tried on the same maneuvers.
%
% The standard paths (all start at [0 0], heading along +X):
%
%   'laneChange'         : 50 m straight, a lane change of exactly one
%                          lane (12 ft = 3.6576 m) to the LEFT, then 50 m
%                          straight. The path is the one a car actually
%                          drives when its steering wheel follows ONE
%                          period of a sine wave (0 to 360 degrees) and is
%                          straight before and after: the kinematic
%                          bicycle model is driven with that steering, and
%                          the sine's amplitude is adjusted until the
%                          sideways shift is exactly one lane. The change
%                          takes LaneChangeLength meters (default 60 m: a
%                          standard 3 s lane change at 20 m/s).
%
%   'intersectionCorner' : 50 m straight, a 90-degree RIGHT turn on a
%                          circle of radius CornerRadius (default 7 m:
%                          a 15 ft curb radius plus half a 12 ft lane),
%                          then 50 m straight.
%
%   'intersectionCornerEased' : the same 90-degree RIGHT turn, but the
%                          bend is EASED in and out, as real roads are:
%                          the curvature grows steadily from zero to
%                          1/CornerRadius over EasementLength meters (a
%                          clothoid, or Euler spiral), stays there on a
%                          shorter circular arc, then shrinks steadily
%                          back to zero. The tightest radius is still
%                          CornerRadius, so the peak sideways
%                          acceleration at a given speed is the same as on
%                          'intersectionCorner', but a driver can turn the
%                          wheel in gradually instead of all at once
%                          (D037: on the plain corner, every controller
%                          that tracks well needs more than 30 deg/s of
%                          steering rate where the bend starts).
%
%   'workZoneShift'      : a work zone whose cones shift the lane one lane
%                          (12 ft) to the RIGHT, onto the shoulder, and
%                          back: 100 m straight, a straight shifting
%                          taper, WorkLength meters on the shoulder (the
%                          work area), a taper back, then 200 m straight.
%                          The taper is straight, as cones lay it out, so
%                          the path has sharp corners: the driver must
%                          round them. Its length defaults to the MUTCD
%                          shifting taper (2009 MUTCD, Part 6, Table
%                          6C-3): L/2, where L = W*S for speeds of 45 mph
%                          and up and L = W*S^2/60 below (W the shift in
%                          ft, S the speed in mph). At 45 mph and 12 ft:
%                          82.3 m. pathInfo also gives the four taper
%                          corners and the cones: half a lane to the left
%                          of the path, one every ConeSpacing meters along
%                          it, from the start of the first taper to the
%                          end of the second (W061).
%
% Why the lane change is made this way: steering that follows a sine
% starts and ends at zero, so the path's curvature also starts and ends
% at zero, and the heading comes back to straight by itself. A path drawn
% directly (for example a cosine-shaped Y versus X) has a sudden jump in
% curvature where it leaves the straight, which a real car could only
% follow with an instant jump in steering.
%
% FORMAT:
%
%      [referencePath, pathInfo, allPathNames] = ...
%          fcn_VD_fillStandardReferencePath(pathName, ...
%          (CornerRadius=...), (EasementLength=...), ...
%          (LaneChangeLength=...), (WorkZoneSpeed=...), (TaperLength=...), ...
%          (WorkLength=...), (ConeSpacing=...), (PointSpacing=...), (FigNum=...))
%
% INPUTS:
%
%      pathName: one of the standard path names (text): 'laneChange',
%      'intersectionCorner', 'intersectionCornerEased', 'workZoneShift',
%      'windingRoad' or 'ladderRoad'.
%
%      (OPTIONAL INPUTS, as Name=Value)
%
%      CornerRadius: radius of the corner's arc, in m, measured to the
%      path (the lane center), not to the curb. Default 7. Used only by
%      the two corners (for the eased one, the tightest radius).
%
%      EasementLength: for 'intersectionCornerEased', the length of each
%      easing spiral (into and out of the bend), in m. Default 7 (at the
%      corner's 6 m/s, about 1.2 s to turn the wheel in). It must be at
%      most pi/2*CornerRadius (then the bend is all spiral, with no
%      circular arc left). Ignored by the other paths.
%
%      LaneChangeLength: the forward distance driven during the lane
%      change (one period of the steering sine), in m. Default 60 (3 s at
%      20 m/s). 50 is a bit more aggressive; 30 is very aggressive. Used
%      only by 'laneChange'.
%
%      WorkZoneSpeed: for 'workZoneShift', the posted speed, in m/s.
%      Default 45 mph (20.1168 m/s). It sets pathInfo.U and the MUTCD
%      taper length.
%
%      TaperLength: for 'workZoneShift', the length of each shifting
%      taper along the road, in m. Default NaN: the MUTCD length for
%      WorkZoneSpeed. Shorter tapers make sharper shifts.
%
%      WorkLength: for 'workZoneShift', the length driven on the
%      shoulder between the two tapers, in m. Default 150.
%
%      ConeSpacing: for 'workZoneShift', the distance between cones along
%      the path, in m. Default 20 ft (6.096 m).
%
%      RoadLength: for 'windingRoad', its length along the path, in m.
%      Default 800 (40 s at its 20 m/s).
%
%      RoadSeed: for 'windingRoad', the seed of its random choices (which
%      way each bend turns, how long each piece is). The same seed always
%      gives the same road; MATLAB's own random numbers are not touched.
%      Default 1.
%
%      PointSpacing: the largest distance between path points, in m.
%      Default 0.25 (on a 7 m arc the straight lines between points are
%      then within about 1 mm of the true circle).
%
%      FigNum: a figure number to plot the path. -1 skips input checks
%      (fast mode). Default: [] (no plot).
%
% OUTPUTS:
%
%      referencePath: an Nx2 matrix of [X Y] points, in m, in the order to
%      be driven. This is the referencePath input of the VDClass steering
%      controllers and closed-loop simulations.
%
%      pathInfo: a structure with fields
%          Name             : e.g. 'laneChange, 60 m'
%          PathName         : the pathName given
%          U                : the standard forward speed for this path,
%                             in m/s (lane change 20; corner 6, about
%                             0.5 g on the 7 m radius: brisk but real)
%          LaneWidth        : 3.6576 m (12 ft)
%          CornerRadius     : the radius used (NaN for the lane change)
%          EasementLength   : the easing spiral length used (NaN except
%                             for 'intersectionCornerEased')
%          LaneChangeLength : the length used (NaN for the corners)
%          SteeringAmplitudeDegrees : for the lane change, the amplitude of
%                             the steering sine (road-wheel angle, deg)
%                             that makes the one-lane shift for the 2013
%                             Prius's wheelbase on the kinematic model;
%                             NaN for the corner
%          PathLength       : the total length along the path, in m
%          TaperLength      : for 'workZoneShift', the taper length used
%                             (NaN for the other paths)
%          WorkLength       : for 'workZoneShift', the work-area length
%                             used (NaN for the other paths)
%          Corners          : for 'workZoneShift', 4x2 [X Y] of the taper
%                             corners, in driving order: first taper start
%                             and end, second taper start and end ([] for
%                             the other paths)
%          Cones            : for 'workZoneShift', Kx2 [X Y] of the cones
%                             ([] for the other paths)
%          ConeSpacing      : the cone spacing used (NaN for the other
%                             paths)
%          Zones            : for 'ladderRoad', its zones in order, a
%                             structure array with Name ("agree",
%                             "differ", "danger", "ice"), StationStart,
%                             StationEnd (m along the path), Friction (NaN
%                             for the dry road; 0.15 on the ice) and
%                             Description (empty for the other paths)
%          GradeProfile     : the road's grade along it, rows [station
%                             start, station end, grade in rad], negative
%                             downhill; a level road between the rows. For
%                             'ladderRoad', a 12 degree downgrade on the
%                             ice before its last curve (D167); empty (a
%                             level road) for the other paths
%
%      allPathNames: 1xP cell array of every standard path name, so a test
%      can loop over all of them.
%
% DEPENDENCIES:
%
%      fcn_VD_steeringFillTestCase, fcn_VD_kinematicBicycleRK4,
%      fcn_VD_getStudentVehicle,
%      Data/vehicleParameters_2013ToyotaPriusFour.mat (in the VDClass root)
%
% EXAMPLES:
%
%     See the script: script_test_fcn_VD_fillStandardReferencePath
%     for a full test suite.
%
% This function was written on 2026_12_03 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * First write (W019, D006, D007): the lane change (12 ft shift,
%   %   50 m straights) and the intersection corner (90-degree right
%   %   turn, 7 m radius, 50 m straights), as Sean set them on 2026-12-03.
%   % * The lane change is the kinematic bicycle's path under one period
%   %   of sine steering, its amplitude solved for exactly 12 ft (Sean,
%   %   2026-12-03 04:20); it replaces a cosine-shaped Y versus X, whose
%   %   curvature jumped at both ends. Default length 60 m (3 s at 20 m/s).
%   % * The amplitude is found by scaling (shift is nearly proportional
%   %   to amplitude; Sean, 04:24), repeated until exact.
%   % * Note: the solver holds each steering value over its time step, so
%   %   the whole change comes half a step (PointSpacing/2) later along
%   %   the path than the sine's middle; the shape is unchanged.
%   % * Corner speed 6 m/s, not the request's 10 m/s, which needs about
%   %   1.5 g on a 7 m radius (Sean, 2026-12-03 04:22, Q006 A).
%   % * Internal stateTrajectory renamed stateHistory (README C8, D018,
%   %   W027). No change to inputs or outputs.
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * New path 'intersectionCornerEased' (D037, W033): the corner with
%   %   clothoid easements (option EasementLength, default 7 m), so the
%   %   steering does not have to jump where the bend starts. New field
%   %   pathInfo.EasementLength. The other paths are unchanged.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * Calls functions by their new names (W043, D066)
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * New path 'workZoneShift' (W061): a lane shift onto the shoulder
%   %   and back, with MUTCD tapers by default, and its cones. New options
%   %   WorkZoneSpeed, TaperLength, WorkLength, ConeSpacing; new pathInfo
%   %   fields TaperLength, WorkLength, Corners, Cones, ConeSpacing (empty
%   %   or NaN for the other paths). The other paths are unchanged.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * New path 'windingRoad' (W095, D160), for the animated model
%   %   ladder: a road that never runs straight for long, whose bends
%   %   tighten along it (at its 20 m/s, peak sideways acceleration rising
%   %   from about 2 to about 7 m/s^2), turning left or right and of
%   %   lengths chosen at random from a fixed seed, every bend entered and
%   %   left on a spiral (clothoid). Its heading stays within 35 degrees of
%   %   +X, so copies of it moved sideways never cross. New options
%   %   RoadLength and RoadSeed. The other paths are unchanged.
%   % * New path 'ladderRoad' (D163), the animated model ladder's road, in
%   %   four zones: bends every model drives alike, tighter bends where
%   %   the tire models differ, a danger bend passable only by braking
%   %   first, and a dead man's curve on ice (friction 0.15). New pathInfo
%   %   field Zones (empty for the other paths). The other paths are
%   %   unchanged.
%   % * 'ladderRoad': the ice before its last curve is a 60 m downgrade of
%   %   12 degrees, so the 20 m curve is impossible by physics for any
%   %   driver, not only this one (D167). New pathInfo field
%   %   GradeProfile (empty for the other paths).
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_fillStandardReferencePath
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

arguments
	pathName {mustBeTextScalar}
	options.CornerRadius (1,1) double = 7
	options.EasementLength (1,1) double = 7
	options.LaneChangeLength (1,1) double = 60
	options.WorkZoneSpeed (1,1) double = 45*0.44704
	options.TaperLength (1,1) double = NaN
	options.WorkLength (1,1) double = 150
	options.ConeSpacing (1,1) double = 20*0.3048
	options.RoadLength (1,1) double = 800
	options.RoadSeed (1,1) double = 1
	options.PointSpacing (1,1) double = 0.25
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EDIT HERE: the standard reference paths (the one list, README D1)
allPathNames = {'laneChange','intersectionCorner','intersectionCornerEased','workZoneShift','windingRoad','ladderRoad'};
laneWidth = 12*0.3048;         % one lane, 12 ft, in m (= 3.6576 m)
straightLength = 50;           % straight approach and exit, in m
workZoneApproach = 100;        % straight before the work zone's first taper, in m
workZoneExit = 200;            % straight after its second taper, in m (a driver looking ahead never runs out of path)
laneChangeSpeed = 20;          % standard speed for the lane change, in m/s
cornerSpeed = 6;               % standard speed for the corner, in m/s (D009: about 0.5 g on 7 m)
windingRoadSpeed = 20;         % standard speed for the winding road, in m/s (D160)
windingAccelerations = [2 7];  % its peak sideways acceleration at the start and the end, m/s^2 (D160)
windingMaxHeading = 35*pi/180; % how far its heading may turn from +X, rad (copies moved sideways never cross)
vehicleFileName = 'vehicleParameters_2013ToyotaPriusFour.mat';
% End of EDIT HERE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pathName = char(pathName);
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
	if ~any(strcmp(pathName, allPathNames))
		error('fcn_VD_fillStandardReferencePath:unknownPath', ...
			'Unknown pathName ''%s''. Expected one of: %s', pathName, strjoin(allPathNames, ', '));
	end
	if ~(isfinite(options.CornerRadius) && options.CornerRadius > 0)
		error('fcn_VD_fillStandardReferencePath:badRadius', 'CornerRadius must be a finite number > 0.');
	end
	if strcmp(pathName, 'intersectionCornerEased') && ...
			~(isfinite(options.EasementLength) && options.EasementLength > 0 && options.EasementLength <= pi/2*options.CornerRadius + 1E-12)
		error('fcn_VD_fillStandardReferencePath:badEasement', ...
			'EasementLength must be > 0 and at most pi/2*CornerRadius (%.3f m).', pi/2*options.CornerRadius);
	end
	if ~(isfinite(options.LaneChangeLength) && options.LaneChangeLength > 0)
		error('fcn_VD_fillStandardReferencePath:badLength', 'LaneChangeLength must be a finite number > 0.');
	end
	if ~(isfinite(options.PointSpacing) && options.PointSpacing > 0)
		error('fcn_VD_fillStandardReferencePath:badSpacing', 'PointSpacing must be a finite number > 0.');
	end
	if ~(isfinite(options.WorkZoneSpeed) && options.WorkZoneSpeed > 0)
		error('fcn_VD_fillStandardReferencePath:badSpeed', 'WorkZoneSpeed must be a finite number > 0 (m/s).');
	end
	if ~(isnan(options.TaperLength) || (isfinite(options.TaperLength) && options.TaperLength > 0))
		error('fcn_VD_fillStandardReferencePath:badTaper', 'TaperLength must be NaN (the MUTCD length) or a finite number > 0.');
	end
	if ~(isfinite(options.WorkLength) && options.WorkLength > 0)
		error('fcn_VD_fillStandardReferencePath:badWorkLength', 'WorkLength must be a finite number > 0.');
	end
	if ~(isfinite(options.ConeSpacing) && options.ConeSpacing > 0)
		error('fcn_VD_fillStandardReferencePath:badConeSpacing', 'ConeSpacing must be a finite number > 0.');
	end
	if ~(isfinite(options.RoadLength) && options.RoadLength >= 100)
		error('fcn_VD_fillStandardReferencePath:badRoadLength', 'RoadLength must be a finite number, at least 100 (m).');
	end
	if ~(isfinite(options.RoadSeed) && options.RoadSeed >= 0 && options.RoadSeed == round(options.RoadSeed))
		error('fcn_VD_fillStandardReferencePath:badSeed', 'RoadSeed must be a whole number, 0 or more.');
	end
end

flag_do_plots = ~isempty(options.FigNum) && ~flag_max_speed;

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
pointSpacing = options.PointSpacing;
steeringAmplitudeDegrees = NaN;
easementLength = NaN;
taperLength = NaN;
workLength = NaN;
taperCorners = [];
cones = [];
coneSpacing = NaN;
roadZones = struct('Name', {}, 'StationStart', {}, 'StationEnd', {}, 'Friction', {}, 'Description', {});
gradeProfile = zeros(0, 3);   % rows [station start, station end, grade in rad]; empty: a level road

switch pathName
	case 'laneChange'
		changeLength = options.LaneChangeLength;

		% The wheelbase of the standard vehicle, the Prius, from the Data
		% folder of the VDClass root (two folders up from this file). The
		% path's SHAPE does not depend on it (the amplitude is solved for
		% one lane whatever the wheelbase); only the amplitude does.
		thisFolder = fileparts(mfilename('fullpath'));
		rootFolder = fileparts(fileparts(thisFolder));
		vehicleParameters = fcn_VD_getStudentVehicle(fullfile(rootFolder,'Data',vehicleFileName), -1);
		kinematicParameters = struct('U', laneChangeSpeed, 'L', vehicleParameters.DistancesWheelbase);

		% Time step: at constant speed U the car moves U*deltaT per step,
		% so this keeps every gap between path points <= pointSpacing.
		% The approach straight is a whole number of steps, so the sine
		% starts exactly on a step.
		numApproachSteps = ceil(straightLength/pointSpacing - 1E-9);
		deltaT = straightLength/numApproachSteps/laneChangeSpeed;
		sineStartTime = straightLength/laneChangeSpeed;
		sinePeriod = changeLength/laneChangeSpeed;
		numTotalSteps = numApproachSteps + ceil(changeLength/(laneChangeSpeed*deltaT) - 1E-9) + numApproachSteps;
		% (Half a step past the end, so the colon in the solver keeps the
		% last time even with round-off.)
		timeInterval = [0, (numTotalSteps + 0.5)*deltaT];
		simulationTimes = (0:numTotalSteps)'*deltaT;

		% Small-angle first guess at the amplitude: the shift is about
		% (peak curvature)*changeLength^2/(2*pi), and the curvature is
		% about steering/wheelbase.
		guessDegrees = (2*pi*laneWidth/changeLength^2) * kinematicParameters.L * 180/pi;

		% Adjust the amplitude until the shift at the end is one lane.
		% For small angles the shift is proportional to the amplitude
		% (Sean's superposition idea, 2026-12-03 04:24): twice the
		% steering gives twice the shift. So simulate once and scale the
		% amplitude by (wanted shift)/(shift we got). The model is not
		% exactly linear (sin, cos and tan of the angles), so the first
		% scaling is off by a few millimeters; repeating the scaling two
		% or three times locks onto the answer.
		steeringAmplitudeDegrees = guessDegrees;
		maxIterations = 20;
		for ith_iteration = 1:maxIterations
			[finalShift, stateHistory] = fcn_INTERNAL_laneChangeShift(steeringAmplitudeDegrees, sinePeriod, sineStartTime, ...
				simulationTimes, deltaT, timeInterval, kinematicParameters);
			if abs(finalShift - laneWidth) < 1E-12
				break;
			end
			steeringAmplitudeDegrees = steeringAmplitudeDegrees * laneWidth/finalShift;
		end
		if abs(finalShift - laneWidth) > 1E-9
			error('fcn_VD_fillStandardReferencePath:noConvergence', ...
				'The lane change shift did not reach one lane (got %.6f m).', finalShift);
		end
		referencePath = stateHistory(:,1:2);

		pathLabel = sprintf('%s, %g m', pathName, changeLength);
		standardSpeed = laneChangeSpeed;
		cornerRadius = NaN;
		laneChangeLength = changeLength;

	case 'intersectionCorner'
		cornerRadius = options.CornerRadius;

		% Approach along +X, from [0 0] to [straightLength 0]
		approachX = fcn_INTERNAL_evenPoints(0, straightLength, pointSpacing);
		approach = [approachX, zeros(numel(approachX),1)];

		% A right turn: the circle's center is to the right of the
		% approach (at -Y). Going clockwise from straight above the
		% center (angle pi/2) to straight beside it (angle 0) turns the
		% heading from +X to -Y.
		arcCenter = [straightLength, -cornerRadius];
		numArcGaps = max(1, ceil((pi/2*cornerRadius)/pointSpacing));
		arcAngles = linspace(pi/2, 0, numArcGaps+1)';
		arc = arcCenter + cornerRadius*[cos(arcAngles), sin(arcAngles)];

		% Exit along -Y
		exitDistance = fcn_INTERNAL_evenPoints(0, straightLength, pointSpacing);
		exitPath = [arcCenter(1) + cornerRadius + 0*exitDistance, arcCenter(2) - exitDistance];

		% Join the pieces without repeating the shared end points
		referencePath = [approach(1:end-1,:); arc(1:end-1,:); exitPath];

		pathLabel = sprintf('%s, R %g m', pathName, cornerRadius);
		standardSpeed = cornerSpeed;
		laneChangeLength = NaN;

	case 'intersectionCornerEased'
		cornerRadius = options.CornerRadius;
		easementLength = options.EasementLength;
		if easementLength > pi/2*cornerRadius + 1E-12
			error('fcn_VD_fillStandardReferencePath:badEasement', ...
				'EasementLength must be at most pi/2*CornerRadius (%.3f m).', pi/2*cornerRadius);
		end

		% The bend, described by its curvature k (1/radius) along the
		% distance s driven in it: up from 0 to kMax over the first
		% easement, kMax on the arc, back down to 0 over the last easement.
		% The heading turns by the area under k: kMax*(arcLength +
		% easementLength) must be the 90 degrees (pi/2) of the corner.
		kMax = 1/cornerRadius;
		arcLength = max(0, pi/2*cornerRadius - easementLength);
		bendLength = arcLength + 2*easementLength;

		% Fine steps for building the shape (100 per output gap), then
		% every 100th point is kept, so no gap is longer than pointSpacing
		numBendGaps = max(1, ceil(bendLength/pointSpacing - 1E-9));
		sFine = linspace(0, bendLength, 100*numBendGaps + 1)';
		curvature = kMax*min(1, min(sFine/easementLength, (bendLength - sFine)/easementLength));
		% Heading: the integral of the curvature (negative: a right turn).
		% The curvature is piecewise straight, so the trapezoid rule is exact.
		heading = -cumtrapz(sFine, curvature);
		heading(end) = -pi/2;     % exact by design; removes round-off
		% Position: the integral of the heading's direction
		bendX = straightLength + cumtrapz(sFine, cos(heading));
		bendY = cumtrapz(sFine, sin(heading));
		bend = [bendX(1:100:end), bendY(1:100:end)];

		% Approach along +X, from [0 0] to [straightLength 0]
		approachX = fcn_INTERNAL_evenPoints(0, straightLength, pointSpacing);
		approach = [approachX, zeros(numel(approachX),1)];

		% Exit along -Y from the end of the bend
		exitDistance = fcn_INTERNAL_evenPoints(0, straightLength, pointSpacing);
		exitPath = [bend(end,1) + 0*exitDistance, bend(end,2) - exitDistance];

		% Join the pieces without repeating the shared end points
		referencePath = [approach(1:end-1,:); bend(1:end-1,:); exitPath];

		pathLabel = sprintf('%s, R %g m, easements %g m', pathName, cornerRadius, easementLength);
		standardSpeed = cornerSpeed;
		laneChangeLength = NaN;

	case 'workZoneShift'
		standardSpeed = options.WorkZoneSpeed;
		workLength = options.WorkLength;
		coneSpacing = options.ConeSpacing;
		shift = laneWidth;                     % one lane, to the right (-Y)
		taperLength = options.TaperLength;
		if isnan(taperLength)
			% MUTCD (2009) Table 6C-3: merging taper L = W*S for S >= 45 mph,
			% W*S^2/60 below (W in ft, S in mph); a shifting taper is L/2.
			% The 1E-9 keeps 45 mph from rounding to just below 45.
			speedMph = standardSpeed/0.44704;
			shiftFeet = shift/0.3048;
			if speedMph >= 45 - 1E-9
				mergingTaperFeet = shiftFeet*speedMph;
			else
				mergingTaperFeet = shiftFeet*speedMph^2/60;
			end
			taperLength = mergingTaperFeet*0.3048/2;
		end

		% The corners, in driving order: start, the two ends of each taper, end
		cornerX = cumsum([0 workZoneApproach taperLength workLength taperLength workZoneExit]);
		cornerY = [0 0 -shift -shift 0 0];
		allCorners = [cornerX' cornerY'];
		taperCorners = allCorners(2:5,:);

		% Straight segments between the corners, no gap over pointSpacing,
		% each corner kept exactly (so the path's corners are sharp)
		referencePath = allCorners(1,:);
		for ith_segment = 1:size(allCorners,1)-1
			fractions = fcn_INTERNAL_evenPoints(0, 1, pointSpacing/norm(allCorners(ith_segment+1,:) - allCorners(ith_segment,:)));
			segmentPoints = allCorners(ith_segment,:) + fractions*(allCorners(ith_segment+1,:) - allCorners(ith_segment,:));
			referencePath = [referencePath; segmentPoints(2:end,:)]; %#ok<AGROW>
		end

		% The cones: half a lane to the left of the path, square to it, one
		% every coneSpacing along the path from the first taper's start to
		% the second taper's end. They outline the closed lane.
		stations = [0; cumsum(sqrt(sum(diff(referencePath).^2, 2)))];
		cornerStations = [0; cumsum(sqrt(sum(diff(allCorners).^2, 2)))];
		coneStations = (cornerStations(2):coneSpacing:cornerStations(5) + 1E-9)';
		cones = zeros(numel(coneStations), 2);
		for ith_cone = 1:numel(coneStations)
			% The direction of the path here, from 0.25 m either side
			ahead = interp1(stations, referencePath, min(coneStations(ith_cone) + 0.25, stations(end)));
			behind = interp1(stations, referencePath, max(coneStations(ith_cone) - 0.25, 0));
			tangent = (ahead - behind)/norm(ahead - behind);
			center = interp1(stations, referencePath, coneStations(ith_cone));
			cones(ith_cone,:) = center + laneWidth/2*[-tangent(2) tangent(1)];
		end

		pathLabel = sprintf('%s, %.1f m tapers at %.0f mph', pathName, taperLength, standardSpeed/0.44704);
		cornerRadius = NaN;
		laneChangeLength = NaN;

	case {'windingRoad', 'ladderRoad'}
		% The road, described by its curvature along the distance driven
		% (fcn_INTERNAL_windingCurvature, fcn_INTERNAL_ladderCurvature),
		% then integrated to a heading and a position, as for the eased
		% corner
		standardSpeed = windingRoadSpeed;
		if strcmp(pathName, 'windingRoad')
			[stationKnots, curvatureKnots] = fcn_INTERNAL_windingCurvature(options.RoadLength, options.RoadSeed, ...
				windingRoadSpeed, windingAccelerations, windingMaxHeading);
		else
			[stationKnots, curvatureKnots, roadZones, gradeProfile] = fcn_INTERNAL_ladderCurvature(options.RoadSeed, ...
				windingRoadSpeed, windingMaxHeading);
		end
		roadLength = stationKnots(end);
		% Fine steps (100 per output gap), then every 100th point is kept.
		% The curvature is piecewise straight between knots, so the
		% trapezoid rule on a fine grid that holds every knot is exact for
		% the heading.
		numRoadGaps = max(1, ceil(roadLength/pointSpacing - 1E-9));
		sFine = unique([linspace(0, roadLength, 100*numRoadGaps + 1)'; stationKnots(:)]);
		curvature = interp1(stationKnots, curvatureKnots, sFine);
		heading = cumtrapz(sFine, curvature);
		roadX = cumtrapz(sFine, cos(heading));
		roadY = cumtrapz(sFine, sin(heading));
		sKeep = linspace(0, roadLength, numRoadGaps + 1)';
		referencePath = [interp1(sFine, roadX, sKeep), interp1(sFine, roadY, sKeep)];

		if strcmp(pathName, 'windingRoad')
			pathLabel = sprintf('%s, %.0f m, seed %.0f', pathName, roadLength, options.RoadSeed);
		else
			pathLabel = sprintf('%s, %.0f m, seed %.0f, %d zones', pathName, roadLength, options.RoadSeed, numel(roadZones));
		end
		cornerRadius = 1/max(abs(curvatureKnots));   % the tightest bend
		laneChangeLength = NaN;

	otherwise
		error('fcn_VD_fillStandardReferencePath:unknownPath', 'Unknown pathName ''%s''.', pathName);
end

% Total length along the path (sum of the gaps between points)
pathLength = sum(sqrt(sum(diff(referencePath).^2, 2)));

pathInfo = struct( ...
	'Name', pathLabel, ...
	'PathName', pathName, ...
	'U', standardSpeed, ...
	'LaneWidth', laneWidth, ...
	'CornerRadius', cornerRadius, ...
	'EasementLength', easementLength, ...
	'LaneChangeLength', laneChangeLength, ...
	'SteeringAmplitudeDegrees', steeringAmplitudeDegrees, ...
	'PathLength', pathLength, ...
	'TaperLength', taperLength, ...
	'WorkLength', workLength, ...
	'Corners', taperCorners, ...
	'Cones', cones, ...
	'ConeSpacing', coneSpacing, ...
	'Zones', {roadZones}, ...
	'GradeProfile', gradeProfile);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	axesHandle = gca(figHandle);
	hold(axesHandle, 'on');
	grid(axesHandle, 'on');
	axis(axesHandle, 'equal');
	plot(axesHandle, referencePath(:,1), referencePath(:,2), '-', 'LineWidth', 1.5, ...
		'DisplayName', pathInfo.Name);
	plot(axesHandle, referencePath(1,1), referencePath(1,2), 'go', 'MarkerSize', 8, ...
		'HandleVisibility', 'off');
	plot(axesHandle, referencePath(end,1), referencePath(end,2), 'rx', 'MarkerSize', 8, ...
		'HandleVisibility', 'off');
	if ~isempty(cones)
		plot(axesHandle, cones(:,1), cones(:,2), 's', 'MarkerSize', 5, 'MarkerFaceColor', [1 0.5 0], ...
			'MarkerEdgeColor', 'k', 'DisplayName', 'cones');
	end
	xlabel(axesHandle, 'X [m]');
	ylabel(axesHandle, 'Y [m]');
	legend(axesHandle, 'Interpreter', 'none', 'Location', 'best');
	title(axesHandle, 'Reference path (o start, x end)');
end

if flag_do_debug
	fprintf(1,'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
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

function [finalShift, stateHistory] = fcn_INTERNAL_laneChangeShift(amplitudeDegrees, sinePeriod, sineStartTime, ...
	simulationTimes, deltaT, timeInterval, kinematicParameters)
% Drives the kinematic bicycle with one period of sine steering (zero
% before and after) and returns the sideways (Y) position at the end.
% fcn_VD_steeringFillTestCase case 1 is the single-period sine.
steeringInputsVsTime = fcn_VD_steeringFillTestCase(1, {amplitudeDegrees, sinePeriod, sineStartTime}, simulationTimes, -1);
stateHistory = fcn_VD_kinematicBicycleRK4([0 0 0], deltaT, timeInterval, ...
	steeringInputsVsTime, kinematicParameters, -1);
finalShift = stateHistory(end,2);
end % Ends fcn_INTERNAL_laneChangeShift

function [stationKnots, curvatureKnots] = fcn_INTERNAL_windingCurvature(roadLength, roadSeed, speed, ...
	accelerationRange, maxHeading)
% The winding road's curvature k (1/radius, positive turns left) at its
% knots: k changes in straight lines between knots, so every bend is
% entered and left on a spiral (a clothoid: k grows evenly with distance).
% Built bend by bend from a short lead-in to roadLength:
%   - the bend's peak curvature gives the peak sideways acceleration
%     speed^2 x k, rising along the road from accelerationRange(1) to
%     accelerationRange(2) (times a random 0.85 to 1);
%   - the bend turns the heading to a new heading chosen at random within
%     maxHeading of +X, on the other side of +X from where it is when it
%     is more than 10 degrees off (so the road weaves, and its sideways
%     copies never cross);
%   - the spirals in and out are 15 to 35 m long, the arc between them
%     what is left of the turn (none, if the spirals alone make it);
%   - between bends, a short straight of 0 to 12 m (none, 40% of the
%     time: the road swings straight from one bend into the next).
% A private random stream with the seed gives the choices, so the same
% seed always gives the same road and MATLAB's own random numbers are not
% touched.
randomStream = RandStream('mt19937ar', 'Seed', roadSeed);
leadInLength = 15;
stationKnots = [0; leadInLength];
curvatureKnots = [0; 0];
heading = 0;
while stationKnots(end) < roadLength
	progress = stationKnots(end)/roadLength;
	peakAcceleration = (accelerationRange(1) + progress*diff(accelerationRange))*(0.85 + 0.15*rand(randomStream));
	peakCurvature = peakAcceleration/speed^2;

	% The heading to turn to
	headingSize = (0.4 + 0.6*rand(randomStream))*maxHeading;
	if heading > 10*pi/180
		newHeading = -headingSize;
	elseif heading < -10*pi/180
		newHeading = headingSize;
	elseif rand(randomStream) < 0.5
		newHeading = -headingSize;
	else
		newHeading = headingSize;
	end
	turnAngle = newHeading - heading;
	bendCurvature = sign(turnAngle)*peakCurvature;

	% Spirals and arc: the heading turns by peak curvature x (arc + one
	% spiral length), since the two spirals together turn as much as one
	% spiral length of arc
	spiralLength = 15 + 20*rand(randomStream);
	arcLength = abs(turnAngle)/peakCurvature - spiralLength;
	if arcLength < 0
		% The spirals alone turn too far: shorten them, no arc
		spiralLength = abs(turnAngle)/peakCurvature;
		arcLength = 0;
	end
	bendStations = stationKnots(end) + cumsum([spiralLength; arcLength; spiralLength]);
	stationKnots = [stationKnots; bendStations]; %#ok<AGROW>
	curvatureKnots = [curvatureKnots; bendCurvature; bendCurvature; 0]; %#ok<AGROW>
	heading = newHeading;

	% A short straight before the next bend, sometimes none
	if rand(randomStream) > 0.4
		stationKnots(end+1,1) = stationKnots(end) + 12*rand(randomStream); %#ok<AGROW>
		curvatureKnots(end+1,1) = 0; %#ok<AGROW>
	end
end
% Ends on a straight run-out, so the last bend is finished
stationKnots(end+1,1) = stationKnots(end) + leadInLength;
curvatureKnots(end+1,1) = 0;
% Knots at the same station (an arc of length 0) are merged
[stationKnots, uniqueRows] = unique(stationKnots, 'last');
curvatureKnots = curvatureKnots(uniqueRows);
end % Ends fcn_INTERNAL_windingCurvature

function [stationKnots, curvatureKnots, roadZones, gradeProfile] = fcn_INTERNAL_ladderCurvature(roadSeed, speed, maxHeading)
% The animated model ladder's road (D163): one road in four zones, so the
% models first agree, then differ a little, then meet a bend they can take
% only by braking first, then a bend on ice they cannot take at all. At
% the cruise speed `speed`:
%   1. agree   : bends asking 1.5 to 2.5 m/s^2 sideways (all models alike)
%   2. differ  : bends asking 3 to 6 m/s^2 (tire models steer more)
%   3. danger  : a 40 m straight, then a bend of radius 36 m: 11 m/s^2 at
%                20 m/s, past dry grip (mu 0.75: 7.4 m/s^2); braked to
%                about 13 m/s it asks 4.7. Passable only by braking first.
%   4. ice     : a 60 m icy downgrade of 12 degrees (mu 0.15: 1.5 m/s^2
%                of grip), then a dead man's curve of radius 20 m and a
%                short run-out (D167). On the slope a fully braked car
%                still gains g(sin 12 - 0.15 cos 12) = 0.60 m/s^2, so even
%                from rest it reaches the curve at 8.5 m/s, asking 3.6
%                m/s^2: not passable for any driver or controller.
% Zones 1 and 2 are built bend by bend as the winding road's are (random
% left or right, random lengths, spirals in and out, from the seed); 3
% and 4 are fixed. The heading stays within maxHeading of +X. roadZones
% gives each zone's stations along the road and its friction (NaN: the
% dry road, the caller's default).
randomStream = RandStream('mt19937ar', 'Seed', roadSeed);
leadInLength = 15;
stationKnots = [0; leadInLength];
curvatureKnots = [0; 0];
heading = 0;
dryFriction = 0.75;
iceFriction = 0.15;

% Zones 1 and 2: bends until each zone's length is used
zoneTable = {'agree', 250, [1.5 2.5], 'gentle bends: every model drives them alike';
	'differ', 270, [3 6], 'tighter bends: the tire models need more steering'};
roadZones = struct('Name', {}, 'StationStart', {}, 'StationEnd', {}, 'Friction', {}, 'Description', {});
for ith_zone = 1:size(zoneTable, 1)
	zoneStart = stationKnots(end);
	while stationKnots(end) < zoneStart + zoneTable{ith_zone,2}
		demand = zoneTable{ith_zone,3}(1) + rand(randomStream)*diff(zoneTable{ith_zone,3});
		[stationKnots, curvatureKnots, heading] = fcn_INTERNAL_addBend(stationKnots, curvatureKnots, heading, ...
			demand/speed^2, fcn_INTERNAL_nextHeading(heading, maxHeading, randomStream), 15 + 20*rand(randomStream));
		if rand(randomStream) > 0.4
			stationKnots(end+1,1) = stationKnots(end) + 12*rand(randomStream); %#ok<AGROW>
			curvatureKnots(end+1,1) = 0; %#ok<AGROW>
		end
	end
	roadZones(end+1) = struct('Name', zoneTable{ith_zone,1}, 'StationStart', zoneStart, ...
		'StationEnd', stationKnots(end), 'Friction', NaN, 'Description', zoneTable{ith_zone,4}); %#ok<AGROW>
end

% Zone 3: a straight to brake on, then a bend past dry grip at full speed
zoneStart = stationKnots(end);
stationKnots(end+1,1) = stationKnots(end) + 40;
curvatureKnots(end+1,1) = 0;
dangerHeading = -sign(heading + eps)*0.85*maxHeading;
[stationKnots, curvatureKnots, heading] = fcn_INTERNAL_addBend(stationKnots, curvatureKnots, heading, 1/36, dangerHeading, 15);
roadZones(end+1) = struct('Name', 'danger', 'StationStart', zoneStart, 'StationEnd', stationKnots(end), ...
	'Friction', NaN, 'Description', sprintf(['a bend of radius 36 m: %.1f m/s^2 at %g m/s, past dry grip (%.1f); ' ...
	'passable only by braking first'], speed^2/36, speed, dryFriction*9.81));

% A short calm stretch, then zone 4: an icy downgrade too steep for
% friction to hold, ending in a dead man's curve (D167; Sean, Q189, Q190 C)
stationKnots(end+1,1) = stationKnots(end) + 50;
curvatureKnots(end+1,1) = 0;
zoneStart = stationKnots(end);
slopeLength = 60;
slopeGrade = -12*pi/180;   % negative: downhill
stationKnots(end+1,1) = stationKnots(end) + slopeLength;
curvatureKnots(end+1,1) = 0;
gradeProfile = [zoneStart, zoneStart + slopeLength, slopeGrade];
% The least speed at the curve, even fully braked from rest at the top
slopeGain = 9.81*(sin(-slopeGrade) - iceFriction*cos(slopeGrade));
leastSpeed = sqrt(2*slopeGain*slopeLength);
iceHeading = -sign(heading + eps)*0.85*maxHeading;
[stationKnots, curvatureKnots, heading] = fcn_INTERNAL_addBend(stationKnots, curvatureKnots, heading, 1/20, iceHeading, 10); %#ok<ASGLU>
roadZones(end+1) = struct('Name', 'ice', 'StationStart', zoneStart, 'StationEnd', stationKnots(end), ...
	'Friction', iceFriction, 'Description', sprintf(['ice (%.1f m/s^2 of grip) on a %.0f deg downgrade: even fully braked ' ...
	'a car speeds up, reaching the 20 m curve at %.1f m/s at least (%.1f m/s^2 asked); not passable'], ...
	iceFriction*9.81, -slopeGrade*180/pi, leastSpeed, leastSpeed^2/20));

% A straight run-out after the curve, only so a drive can finish the curve
% (its driver looks ahead); the curve is impossible because of the slope
% before it, not because the road ends (D167)
stationKnots(end+1,1) = stationKnots(end) + 30 + leadInLength;
curvatureKnots(end+1,1) = 0;
[stationKnots, uniqueRows] = unique(stationKnots, 'last');
curvatureKnots = curvatureKnots(uniqueRows);
end % Ends fcn_INTERNAL_ladderCurvature

function newHeading = fcn_INTERNAL_nextHeading(heading, maxHeading, randomStream)
% The heading the next bend turns to: on the other side of +X when more
% than 10 degrees off it, else either side at random; 40 to 100% of
% maxHeading
headingSize = (0.4 + 0.6*rand(randomStream))*maxHeading;
if heading > 10*pi/180
	newHeading = -headingSize;
elseif heading < -10*pi/180
	newHeading = headingSize;
elseif rand(randomStream) < 0.5
	newHeading = -headingSize;
else
	newHeading = headingSize;
end
end % Ends fcn_INTERNAL_nextHeading

function [stationKnots, curvatureKnots, heading] = fcn_INTERNAL_addBend(stationKnots, curvatureKnots, heading, ...
	peakCurvature, newHeading, spiralLength)
% One bend turning the heading to newHeading at peakCurvature: a spiral
% in, an arc, a spiral out. The heading turns by peak curvature x (arc +
% one spiral length); if the spirals alone turn too far, they are
% shortened and there is no arc.
turnAngle = newHeading - heading;
bendCurvature = sign(turnAngle)*peakCurvature;
arcLength = abs(turnAngle)/peakCurvature - spiralLength;
if arcLength < 0
	spiralLength = abs(turnAngle)/peakCurvature;
	arcLength = 0;
end
bendStations = stationKnots(end) + cumsum([spiralLength; arcLength; spiralLength]);
stationKnots = [stationKnots; bendStations];
curvatureKnots = [curvatureKnots; bendCurvature; bendCurvature; 0];
heading = newHeading;
end % Ends fcn_INTERNAL_addBend

function values = fcn_INTERNAL_evenPoints(startValue, endValue, maxSpacing)
% Evenly spaced values from startValue to endValue (both included, as a
% column), with no gap larger than maxSpacing.
numGaps = max(1, ceil((endValue - startValue)/maxSpacing - 1E-9));
values = linspace(startValue, endValue, numGaps+1)';
end % Ends fcn_INTERNAL_evenPoints
