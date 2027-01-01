function [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(vehicleDescriptor, vehicleStates, plotDetails, figNum, options)
%% fcn_VD_plotVehicleStickFigure
% Draws a vehicle, seen from above, as a simple "stick figure" at one
% moment in time. The drawing shows only what a model of the vehicle has:
%
%   pointMass   : a dot, with the body outline at a FIXED heading (a point
%                 mass has no heading of its own) and a line along its
%                 direction of travel
%   singleTrack : the body, a line from the rear axle to the front axle,
%                 and one front and one rear wheel on that line (a
%                 "bicycle"), each turned by its steering angle
%   doubleTrack : the same, with four wheels, one at each corner
%
% Optional states add more: each wheel's direction of travel (a line
% through the wheel; the gap between the wheel and its line is the slip),
% and the tire force on each wheel: two arrows from the wheel's center,
% one along the wheel (green when it drives, "go"; red when it brakes,
% "stop") and one across it (purple, the cornering force). The wheels
% are plain gray; they can instead be colored by their drive or brake
% torque (PlotDetails.WheelColors). A kinematic model's wheels roll without slipping, so its travel
% lines lie exactly along its wheels, and it has no tire forces to draw;
% a dynamic model shows its slip and its forces.
%
% The inputs come in three groups, so the list stays short however many
% details are added later (D143):
%   1. vehicleDescriptor : the vehicle's constants (its dimensions)
%   2. vehicleStates     : what changes with time (pose, angles, torques)
%   3. plotDetails       : how to draw it (type, colors, handles)
%
% To animate, call it once to draw, keep plotHandles, and pass them back
% in plotDetails.Handles on every later call: the same graphics objects
% are moved, nothing new is drawn.
%
% FORMAT:
%
%      [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(vehicleDescriptor, vehicleStates, ...
%          (PlotDetails=plotDetails), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      inputs, in any order. Any option not given takes its default.
%      The positional form is accepted too, and gives the same result:
%
%      [plotHandles, drawnPoints] = fcn_VD_plotVehicleStickFigure(vehicleDescriptor, vehicleStates, ...
%          (plotDetails), (figNum))
%
%      Use one form or the other: giving the same input both ways is an
%      error.
%
% INPUTS:
%
%      vehicleDescriptor: a structure of the vehicle's constants. VDClass's
%      standard vehicle parameter structure works as it is (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat). Fields used, all in
%      meters:
%          DistancesWheelbase      : front axle to rear axle
%          DistancesCGFromRearAxle : rear axle to the center of gravity (CG)
%          DistancesFrontOverhang  : front axle to the front bumper
%          DistancesRearOverhang   : rear axle to the rear bumper
%          DistancesWidth          : body width, without mirrors
%          DistancesFrontTrack     : between the front wheel centers
%                                    (doubleTrack only)
%          DistancesRearTrack      : between the rear wheel centers
%                                    (doubleTrack only)
%          TireRadius, TireWidth   : optional; if left out, 0.3 m and
%                                    0.2 m are drawn (estimates, about a
%                                    passenger car's)
%      Other fields (a vehicle's name, its masses, ...) are allowed and
%      ignored.
%
%      vehicleStates: a structure of the states at ONE moment. The field
%      names are those of fcn_VD_simulateModel's output, so one row of a
%      simulated run can be passed in. Wheels are listed in the order of
%      README guideline C5: [front rear] for single track, [FL RL RR FR]
%      for double track (front left, rear left, rear right, front right).
%      A double-track drawing also takes [front rear] values, one per
%      axle, and gives each axle's value to both of its wheels.
%          X, Y           : position of the CG, m (ENU)
%          Phi            : heading (yaw angle), rad, counterclockwise
%                           from the X axis
%          SteeringAngles : optional; road-wheel angles, rad, positive
%                           turns left. Default: all 0
%          SlipAngles     : optional; for each wheel, the angle from the
%                           wheel's heading to its direction of travel,
%                           rad (VDClass's convention: atan(vy/vx) minus
%                           the steering angle). Needed for
%                           SlipDisplay "travelLine" or "both". A
%                           kinematic model's are all 0 (no slip)
%          TireForces     : optional; one row per wheel, [Fx Fy] in N, in
%                           the wheel's own frame (Fx along the wheel,
%                           forward; Fy to its left). Needed for
%                           SlipDisplay "forceArrow" or "both". st2dof
%                           has lateral forces only: give Fx = 0
%          WheelTorques   : optional; drive (+) or brake (-) torque on
%                           each wheel, N-m. Colors the wheels when
%                           PlotDetails.WheelColors is "torque"
%      Other fields are allowed and ignored.
%
%      (OPTIONAL INPUTS, given as Name=Value pairs or by position)
%
%      PlotDetails: a structure of drawing choices. Every field is
%      optional; a field left out takes its default. A misspelled field
%      name is an error.
%          BodyType         : "pointMass", "singleTrack" (default) or
%                             "doubleTrack"
%          AngleDrawGain    : wheel angles (steering and slip) are drawn
%                             this many times larger than they are, so a
%                             few degrees can be seen. Default 1 (true
%                             angles). When it is not 1, the wheels' and
%                             lines' DisplayName says so, for a legend
%          SlipDisplay      : "none" (default), "travelLine" (a line
%                             through each wheel along its direction of
%                             travel: the gap between the wheel and the
%                             line is the slip), "forceArrow" (arrows
%                             from each wheel's center: the tire force),
%                             or "both"
%          ForceArrowStyle  : "components" (default): two arrows per
%                             wheel, the force along the wheel and the
%                             force across it, so the longitudinal and
%                             lateral forces can be told apart; or
%                             "total": one arrow, their sum. A component
%                             that is 0 draws no arrow
%          DriveForceColor  : [R G B] of the arrows along the wheels that
%                             point forward (drive forces: "go").
%                             Default green [0 0.80 0]
%          BrakeForceColor  : [R G B] of the arrows along the wheels that
%                             point backward (brake forces: "stop").
%                             Default red [0.90 0 0]. Chosen by Sean
%                             from four options (D153), with plain gray
%                             wheels, so an arrow never sits on a wheel
%                             of its own color
%          LateralForceColor : [R G B] of the arrows across the wheels
%                             (cornering forces), and of the "total"
%                             arrow. Default purple [0.55 0 0.55]
%          ForceScale       : meters of arrow per newton of force.
%                             Default 1/1000 (1000 N is 1 m), one scale
%                             for every arrow, so a double-track wheel's
%                             drive or brake force of a few hundred
%                             newtons still reaches past the tire's edge
%                             (D151)
%          TravelLineLength : length of each travel line, m. Default 2
%          WheelColors      : "plain" (default): every wheel dark gray; the
%                             arrows show drive and brake. "torque": each
%                             wheel colored by vehicleStates.WheelTorques,
%                             blending from red (full brake) through blue
%                             (none) to green (full drive)
%          MaxTorque        : for WheelColors "torque", the torque, N-m,
%                             drawn as full red or full
%                             green. Default: the largest torque given,
%                             so set it when animating, to keep the
%                             colors the same from frame to frame
%          BodyHeading      : the fixed heading of a point mass's body
%                             outline, rad. Default 0 (along X)
%          Color            : [R G B] of the body and axle lines. Default
%                             MATLAB's first line color
%          AxesHandle       : the axes to draw in. Default: see figNum
%          Handles          : plotHandles from an earlier call. If given,
%                             those objects are moved instead of drawing
%                             new ones
%
%      FigNum: where to draw. [] (default): a new figure, unless
%      PlotDetails gives AxesHandle or Handles. A number: that figure's
%      current axes (made if there are none; the figure is NOT cleared, so
%      several vehicles can be drawn in one figure). -1: fast mode, nothing
%      is drawn and inputs are not checked; only drawnPoints is computed.
%
% OUTPUTS:
%
%      plotHandles: a structure of the graphics objects, to pass back in
%      PlotDetails.Handles. Fields: Axes, Body, Frame, Wheels, Dot,
%      TravelLines, ForceArrows (three quivers for "components": drive,
%      brake, lateral; one for "total"). Parts not drawn are
%      empty (gobjects(0)).
%      Empty fields everywhere in fast mode.
%
%      drawnPoints: the same drawing as numbers, so a caller can draw it
%      its own way (for example on a map). Fields, all in m (X Y):
%          Body        : 5 x 2, the outline, closed
%          Frame       : the axle lines, rows of NaN between pieces
%          Wheels      : (4 x number of wheels) x 2, four corners per wheel
%          WheelColors : number of wheels x 3, [R G B] of each wheel
%          Dot         : 1 x 2, the point mass's position ([] otherwise)
%          TravelLines : the travel lines, rows of NaN between them
%          ForceArrows : one row [X Y U V] per arrow: base and length.
%                        "components": two rows per wheel, along the
%                        wheel then across it; "total": one per wheel
%          ForceArrowKinds : one word per row of ForceArrows: "drive"
%                        (along the wheel, forward), "brake" (along the
%                        wheel, backward), "lateral", or "total"
%          WheelOrder  : the wheels' names, in order
%      Parts not drawn are empty.
%
% DEPENDENCIES:
%
%      (none: plain MATLAB, so this function can be copied to another repo)
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
%      vehicleStates = struct('X', 0, 'Y', 0, 'Phi', 0.3, 'SteeringAngles', [0.05 0]);
%      fcn_VD_plotVehicleStickFigure(vehicleParameters, vehicleStates, ...
%          PlotDetails=struct('BodyType', "doubleTrack", 'AngleDrawGain', 5));
%
%      See the script: script_test_fcn_VD_plotVehicleStickFigure
%      for a full test suite.
%
% This function was written on 2026_12_14 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.0 (2026-11-29)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotVehicleStickFigure
%   % * First write (W072; the call agreed in D142, D143, D144): one
%   %   drawing for every model, in three input groups, both calling forms
%   % * After Sean's look (D148): tire forces as two arrows per wheel,
%   %   along and across it (ForceArrowStyle, default "components"); a
%   %   kinematic model's travel lines (zero slip) lie along its wheels
%   % * After Sean's second look (D150): the arrows along the wheels
%   %   (longitudinal) have their own light color, apart from the
%   %   lateral ones, so they show on top of the dark wheels
%   %   (LongitudinalForceColor, LateralForceColor); every arrow at
%   %   1 m = 1000 N, so the forces on one wheel of four show (D151)
%   % * After Sean's third look (D152): forward (drive) and backward
%   %   (brake) arrows have their own colors, green "go" and red "stop"
%   %   (DriveForceColor, BrakeForceColor, replacing
%   %   LongitudinalForceColor); drawnPoints.ForceArrowKinds says which
%   %   arrow is which
%   % * Sean's pick of four color options (D153): pure green and red
%   %   arrows, and plain gray wheels by default (WheelColors "plain");
%   %   the torque colors stay as WheelColors "torque"
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotVehicleStickFigure
%   % * Solid lines only, told apart by color and width (L037, W147)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_plotVehicleStickFigure
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu
% - Later, per D143: the descriptor may carry a vehicle's name and other
%   % details; the 2D vehicle-drawing repo will take this function over

% Declare the inputs. This block only names the inputs and sets the
% defaults: it has no class, size, or validator checks, so it adds little
% time to each call. The real input checks are in the gated section below.
% The positional inputs (plotDetails, figNum) and the Name=Value ones
% (PlotDetails, FigNum) are the same inputs in two forms (KIT-D031).
arguments
	vehicleDescriptor
	vehicleStates
	plotDetails = []          % positional form
	figNum = []               % positional form
	options.PlotDetails = []  % Name=Value form
	options.FigNum = []       % Name=Value form; -1 for fast mode
end

%% Merge the two calling forms
% (Before anything else, since FigNum decides fast mode.)
if ~isempty(plotDetails) && ~isempty(options.PlotDetails)
	error('fcn_VD_plotVehicleStickFigure:bothForms', 'Give the plot details either by position or as PlotDetails=..., not both.');
end
if ~isempty(figNum) && ~isempty(options.FigNum)
	error('fcn_VD_plotVehicleStickFigure:bothForms', 'Give the figure number either by position or as FigNum=..., not both.');
end
if isempty(plotDetails)
	plotDetails = options.PlotDetails;
end
if isempty(figNum)
	figNum = options.FigNum;
end

%% Debugging and Input checks

% Fast mode: FigNum = -1
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(figNum,-1)
	flag_do_debug = 0; % Flag to plot the results for debugging
	flag_check_inputs = 0; % Flag to perform input checking
	flag_max_speed = 1;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0; % Flag to plot the results for debugging
	flag_check_inputs = 1; % Flag to perform input checking
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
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

% The plot details, with every field not given set to its default
details = fcn_INTERNAL_fillPlotDetails(plotDetails, flag_check_inputs && 0==flag_max_speed);

if 0==flag_max_speed && flag_check_inputs
	fcn_INTERNAL_checkInputs(vehicleDescriptor, vehicleStates, details, figNum);
end

% Does user want to show the plots? Everything but fast mode draws
flag_do_plots = 0==flag_max_speed;

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
drawnPoints = fcn_INTERNAL_computePoints(vehicleDescriptor, vehicleStates, details);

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
emptyHandle = gobjects(0);
plotHandles = struct('Axes', emptyHandle, 'Body', emptyHandle, 'Frame', emptyHandle, 'Wheels', emptyHandle, ...
	'Dot', emptyHandle, 'TravelLines', emptyHandle, 'ForceArrows', emptyHandle);
if flag_do_plots
	if ~isempty(details.Handles)
		plotHandles = fcn_INTERNAL_mergeHandles(plotHandles, details.Handles);
		axesHandle = plotHandles.Axes;
	elseif ~isempty(details.AxesHandle)
		axesHandle = details.AxesHandle;
	else
		% A figure: the given one, without clearing it, or a new one
		if isempty(figNum)
			figHandle = figure;
		else
			figHandle = figure(figNum);
		end
		axesHandle = get(figHandle, 'CurrentAxes');
		if isempty(axesHandle)
			axesHandle = axes(figHandle);
			set(axesHandle, 'DataAspectRatio', [1 1 1]);   % equal scale, so the vehicle keeps its shape
			grid(axesHandle, 'on'); box(axesHandle, 'on');
			xlabel(axesHandle, 'X [m]'); ylabel(axesHandle, 'Y [m]');
		end
	end
	plotHandles = fcn_INTERNAL_draw(axesHandle, plotHandles, drawnPoints, details);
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

%% fcn_INTERNAL_fillPlotDetails
function details = fcn_INTERNAL_fillPlotDetails(plotDetails, flagCheck)
% The plot details with defaults for every field not given. One list of
% fields and defaults, here.
details = struct( ...
	'BodyType', "singleTrack", ...
	'AngleDrawGain', 1, ...
	'SlipDisplay', "none", ...
	'ForceArrowStyle', "components", ...
	'DriveForceColor', [0 0.80 0], ...
	'BrakeForceColor', [0.90 0 0], ...
	'WheelColors', "plain", ...
	'LateralForceColor', [0.55 0 0.55], ...
	'ForceScale', 1/1000, ...
	'TravelLineLength', 2, ...
	'MaxTorque', [], ...
	'BodyHeading', 0, ...
	'Color', [0 0.4470 0.7410], ...
	'AxesHandle', [], ...
	'Handles', []);
if isempty(plotDetails)
	return
end
if flagCheck && ~(isstruct(plotDetails) && isscalar(plotDetails))
	error('fcn_VD_plotVehicleStickFigure:plotDetails', 'PlotDetails must be a structure (or empty).');
end
givenNames = fieldnames(plotDetails);
knownNames = fieldnames(details);
unknownNames = setdiff(givenNames, knownNames);
if flagCheck && ~isempty(unknownNames)
	error('fcn_VD_plotVehicleStickFigure:plotDetailsField', 'PlotDetails has a field this function does not know: %s. Known fields: %s.', ...
		strjoin(unknownNames, ', '), strjoin(knownNames, ', '));
end
for ith_name = 1:numel(givenNames)
	if ismember(givenNames{ith_name}, knownNames)
		details.(givenNames{ith_name}) = plotDetails.(givenNames{ith_name});
	end
end
details.BodyType = string(details.BodyType);
details.SlipDisplay = string(details.SlipDisplay);
details.ForceArrowStyle = string(details.ForceArrowStyle);
details.WheelColors = string(details.WheelColors);
end % Ends fcn_INTERNAL_fillPlotDetails

%% fcn_INTERNAL_checkInputs
function fcn_INTERNAL_checkInputs(vehicleDescriptor, vehicleStates, details, figNum)
% Every check, with a message that says what is wrong and what is expected
isPositive = @(value) isnumeric(value) && isscalar(value) && isfinite(value) && value > 0;
isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isfinite(value);

% The body type first: it decides which other fields are needed
if ~ismember(details.BodyType, ["pointMass" "singleTrack" "doubleTrack"])
	error('fcn_VD_plotVehicleStickFigure:bodyType', 'PlotDetails.BodyType must be "pointMass", "singleTrack" or "doubleTrack".');
end
numberOfWheels = fcn_INTERNAL_numberOfWheels(details.BodyType);

% vehicleDescriptor
if ~(isstruct(vehicleDescriptor) && isscalar(vehicleDescriptor))
	error('fcn_VD_plotVehicleStickFigure:vehicleDescriptor', 'vehicleDescriptor must be a structure (for example the standard vehicle parameters).');
end
neededFields = {'DistancesWheelbase', 'DistancesCGFromRearAxle', 'DistancesFrontOverhang', 'DistancesRearOverhang', 'DistancesWidth'};
if details.BodyType == "doubleTrack"
	neededFields = [neededFields {'DistancesFrontTrack', 'DistancesRearTrack'}];
end
for ith_field = 1:numel(neededFields)
	if ~isfield(vehicleDescriptor, neededFields{ith_field}) || ~isPositive(vehicleDescriptor.(neededFields{ith_field}))
		error('fcn_VD_plotVehicleStickFigure:vehicleDescriptorField', 'vehicleDescriptor.%s must be a positive number, in m.', neededFields{ith_field});
	end
end
if vehicleDescriptor.DistancesCGFromRearAxle >= vehicleDescriptor.DistancesWheelbase
	error('fcn_VD_plotVehicleStickFigure:cgLocation', 'vehicleDescriptor.DistancesCGFromRearAxle must be less than the wheelbase.');
end
for optionalField = {'TireRadius', 'TireWidth'}
	if isfield(vehicleDescriptor, optionalField{1}) && ~isPositive(vehicleDescriptor.(optionalField{1}))
		error('fcn_VD_plotVehicleStickFigure:vehicleDescriptorField', 'vehicleDescriptor.%s, if given, must be a positive number, in m.', optionalField{1});
	end
end

% vehicleStates
if ~(isstruct(vehicleStates) && isscalar(vehicleStates))
	error('fcn_VD_plotVehicleStickFigure:vehicleStates', 'vehicleStates must be a structure with fields X, Y and Phi.');
end
for poseField = {'X', 'Y', 'Phi'}
	if ~isfield(vehicleStates, poseField{1}) || ~isFiniteScalar(vehicleStates.(poseField{1}))
		error('fcn_VD_plotVehicleStickFigure:pose', ['vehicleStates.%s must be one finite number (the states at ONE moment; ' ...
			'for a simulated run, pass one row).'], poseField{1});
	end
end
for wheelField = {'SteeringAngles', 'SlipAngles', 'WheelTorques'}
	if isfield(vehicleStates, wheelField{1}) && ~isempty(vehicleStates.(wheelField{1}))
		value = vehicleStates.(wheelField{1});
		if ~isnumeric(value) || ~all(isfinite(value(:))) || ~ismember(numel(value), unique([2 numberOfWheels]))
			error('fcn_VD_plotVehicleStickFigure:wheelValues', ['vehicleStates.%s must have one finite value per axle [front rear], ' ...
				'or, for doubleTrack, one per wheel [FL RL RR FR].'], wheelField{1});
		end
	end
end
if isfield(vehicleStates, 'TireForces') && ~isempty(vehicleStates.TireForces)
	value = vehicleStates.TireForces;
	if ~isnumeric(value) || ~all(isfinite(value(:))) || size(value,2) ~= 2 || ~ismember(size(value,1), unique([2 numberOfWheels]))
		error('fcn_VD_plotVehicleStickFigure:tireForces', ['vehicleStates.TireForces must have one row [Fx Fy] per axle [front; rear], ' ...
			'or, for doubleTrack, one per wheel [FL; RL; RR; FR].']);
	end
end

% plotDetails
if ~ismember(details.SlipDisplay, ["none" "travelLine" "forceArrow" "both"])
	error('fcn_VD_plotVehicleStickFigure:slipDisplay', 'PlotDetails.SlipDisplay must be "none", "travelLine", "forceArrow" or "both".');
end
if details.SlipDisplay ~= "none" && details.BodyType == "pointMass"
	error('fcn_VD_plotVehicleStickFigure:slipDisplay', 'A point mass has no wheels, so PlotDetails.SlipDisplay must be "none".');
end
if ismember(details.SlipDisplay, ["travelLine" "both"]) && (~isfield(vehicleStates, 'SlipAngles') || isempty(vehicleStates.SlipAngles))
	error('fcn_VD_plotVehicleStickFigure:slipDisplay', 'SlipDisplay "%s" needs vehicleStates.SlipAngles (a kinematic model has none).', details.SlipDisplay);
end
if ismember(details.SlipDisplay, ["forceArrow" "both"]) && (~isfield(vehicleStates, 'TireForces') || isempty(vehicleStates.TireForces))
	error('fcn_VD_plotVehicleStickFigure:slipDisplay', 'SlipDisplay "%s" needs vehicleStates.TireForces (a kinematic model has none).', details.SlipDisplay);
end
if ~ismember(details.WheelColors, ["plain" "torque"])
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.WheelColors must be "plain" or "torque".');
end
if ~ismember(details.ForceArrowStyle, ["components" "total"])
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.ForceArrowStyle must be "components" or "total".');
end
for positiveDetail = {'AngleDrawGain', 'ForceScale', 'TravelLineLength'}
	if ~isPositive(details.(positiveDetail{1}))
		error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.%s must be a positive number.', positiveDetail{1});
	end
end
if ~isempty(details.MaxTorque) && ~isPositive(details.MaxTorque)
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.MaxTorque must be a positive number, in N-m, or empty.');
end
if ~isFiniteScalar(details.BodyHeading)
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.BodyHeading must be one number, in rad.');
end
for colorDetail = {'Color', 'DriveForceColor', 'BrakeForceColor', 'LateralForceColor'}
	value = details.(colorDetail{1});
	if ~isnumeric(value) || numel(value) ~= 3 || any(value(:) < 0 | value(:) > 1)
		error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.%s must be [R G B], each from 0 to 1.', colorDetail{1});
	end
end
if ~isempty(details.AxesHandle) && ~(isscalar(details.AxesHandle) && isgraphics(details.AxesHandle, 'axes'))
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.AxesHandle must be an axes that is open.');
end
if ~isempty(details.Handles) && ~(isstruct(details.Handles) && isfield(details.Handles, 'Axes') && isscalar(details.Handles.Axes) && isgraphics(details.Handles.Axes))
	error('fcn_VD_plotVehicleStickFigure:plotDetailsValue', 'PlotDetails.Handles must be the plotHandles of an earlier call, with its axes still open.');
end

% figNum
if ~isempty(figNum) && ~(isnumeric(figNum) && isscalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
	error('fcn_VD_plotVehicleStickFigure:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
end
end % Ends fcn_INTERNAL_checkInputs

%% fcn_INTERNAL_numberOfWheels
function numberOfWheels = fcn_INTERNAL_numberOfWheels(bodyType)
% Wheels drawn by each body type
switch bodyType
	case "pointMass"
		numberOfWheels = 0;
	case "singleTrack"
		numberOfWheels = 2;
	otherwise
		numberOfWheels = 4;
end
end % Ends fcn_INTERNAL_numberOfWheels

%% fcn_INTERNAL_computePoints
function drawnPoints = fcn_INTERNAL_computePoints(vehicleDescriptor, vehicleStates, details)
% Every part of the drawing as X Y points: first in the vehicle's own
% frame (x forward, y left, origin at the CG), then turned by the heading
% and moved to the CG's position
drawnPoints = struct('Body', [], 'Frame', [], 'Wheels', [], 'WheelColors', [], 'Dot', [], ...
	'TravelLines', [], 'ForceArrows', [], 'ForceArrowKinds', strings(0,1), 'WheelOrder', {{}});

% Dimensions: a and b are the CG's distances to the front and rear axles
cgToRearAxle = vehicleDescriptor.DistancesCGFromRearAxle;
cgToFrontAxle = vehicleDescriptor.DistancesWheelbase - cgToRearAxle;
bodyFront = cgToFrontAxle + vehicleDescriptor.DistancesFrontOverhang;
bodyRear = cgToRearAxle + vehicleDescriptor.DistancesRearOverhang;
bodyHalfWidth = vehicleDescriptor.DistancesWidth/2;
tireRadius = fcn_INTERNAL_fieldOr(vehicleDescriptor, 'TireRadius', 0.3);
tireWidth = fcn_INTERNAL_fieldOr(vehicleDescriptor, 'TireWidth', 0.2);

position = [vehicleStates.X vehicleStates.Y];
heading = vehicleStates.Phi;
toWorld = @(localPoints, angle) localPoints*[cos(angle) sin(angle); -sin(angle) cos(angle)] + position;   % rows of [x y]

% The body outline, closed
bodyCorners = [bodyFront bodyHalfWidth; -bodyRear bodyHalfWidth; -bodyRear -bodyHalfWidth; bodyFront -bodyHalfWidth; bodyFront bodyHalfWidth];

if details.BodyType == "pointMass"
	% No heading of its own: the outline keeps BodyHeading; the line shows
	% the direction of travel, which is the heading the run gives
	drawnPoints.Body = toWorld(bodyCorners, details.BodyHeading);
	drawnPoints.Dot = position;
	drawnPoints.TravelLines = [position; position + details.TravelLineLength*[cos(heading) sin(heading)]];
	return
end
drawnPoints.Body = toWorld(bodyCorners, heading);

% Wheel centers in the vehicle's frame, in the order of README C5
if details.BodyType == "singleTrack"
	wheelCenters = [cgToFrontAxle 0; -cgToRearAxle 0];
	drawnPoints.WheelOrder = {'front', 'rear'};
	frameLocal = [cgToFrontAxle 0; -cgToRearAxle 0];
else
	frontHalfTrack = vehicleDescriptor.DistancesFrontTrack/2;
	rearHalfTrack = vehicleDescriptor.DistancesRearTrack/2;
	wheelCenters = [cgToFrontAxle frontHalfTrack; -cgToRearAxle rearHalfTrack; -cgToRearAxle -rearHalfTrack; cgToFrontAxle -frontHalfTrack];
	drawnPoints.WheelOrder = {'FL', 'RL', 'RR', 'FR'};
	frameLocal = [cgToFrontAxle 0; -cgToRearAxle 0; NaN NaN; cgToFrontAxle frontHalfTrack; cgToFrontAxle -frontHalfTrack; ...
		NaN NaN; -cgToRearAxle rearHalfTrack; -cgToRearAxle -rearHalfTrack];
end
numberOfWheels = size(wheelCenters, 1);
drawnPoints.Frame = toWorld(frameLocal, heading);

% Each wheel's values, one per wheel (a value per axle goes to both wheels)
steeringAngles = fcn_INTERNAL_perWheel(fcn_INTERNAL_fieldOr(vehicleStates, 'SteeringAngles', [0 0]), numberOfWheels);
drawnWheelAngles = details.AngleDrawGain*steeringAngles;

% The wheels: a rectangle each, its length the tire's diameter
tireCorners = [tireRadius tireWidth/2; -tireRadius tireWidth/2; -tireRadius -tireWidth/2; tireRadius -tireWidth/2];
drawnPoints.Wheels = zeros(4*numberOfWheels, 2);
for ith_wheel = 1:numberOfWheels
	turned = tireCorners*[cos(drawnWheelAngles(ith_wheel)) sin(drawnWheelAngles(ith_wheel)); ...
		-sin(drawnWheelAngles(ith_wheel)) cos(drawnWheelAngles(ith_wheel))] + wheelCenters(ith_wheel,:);
	drawnPoints.Wheels(4*ith_wheel-3:4*ith_wheel,:) = toWorld(turned, heading);
end

% The wheels' colors: dark gray, or (WheelColors "torque") red (brake) -
% blue (none) - green (drive) by torque
torques = fcn_INTERNAL_fieldOr(vehicleStates, 'WheelTorques', []);
if isempty(torques) || details.WheelColors ~= "torque"
	drawnPoints.WheelColors = repmat([0.2 0.2 0.2], numberOfWheels, 1);
else
	torques = fcn_INTERNAL_perWheel(torques, numberOfWheels);
	maxTorque = details.MaxTorque;
	if isempty(maxTorque)
		maxTorque = max([abs(torques(:)); eps]);
	end
	drawnPoints.WheelColors = fcn_INTERNAL_torqueColors(torques/maxTorque);
end

wheelCentersWorld = toWorld(wheelCenters, heading);

% Travel lines: through each wheel, along its direction of travel, which
% is the wheel's angle plus its slip angle (drawn with the same gain)
if ismember(details.SlipDisplay, ["travelLine" "both"])
	slipAngles = fcn_INTERNAL_perWheel(vehicleStates.SlipAngles, numberOfWheels);
	travelAngles = heading + details.AngleDrawGain*(steeringAngles + slipAngles);
	halfLine = details.TravelLineLength/2*[cos(travelAngles(:)) sin(travelAngles(:))];
	lines = NaN(3*numberOfWheels, 2);
	lines(1:3:end,:) = wheelCentersWorld - halfLine;
	lines(2:3:end,:) = wheelCentersWorld + halfLine;
	drawnPoints.TravelLines = lines(1:end-1,:);
end

% Force arrows: the tire force, from the wheel's own frame (as drawn) to
% the world, in meters of arrow
if ismember(details.SlipDisplay, ["forceArrow" "both"])
	tireForces = vehicleStates.TireForces;
	if size(tireForces,1) ~= numberOfWheels
		tireForces = tireForces([1 2 2 1],:);   % [front; rear] to [FL; RL; RR; FR]
	end
	wheelHeadings = heading + drawnWheelAngles(:);
	alongWheel = details.ForceScale*tireForces(:,1).*[cos(wheelHeadings) sin(wheelHeadings)];     % the longitudinal force
	acrossWheel = details.ForceScale*tireForces(:,2).*[-sin(wheelHeadings) cos(wheelHeadings)];   % the lateral force, to the wheel's left
	if details.ForceArrowStyle == "total"
		drawnPoints.ForceArrows = [wheelCentersWorld alongWheel + acrossWheel];
		drawnPoints.ForceArrowKinds = repmat("total", numberOfWheels, 1);
	else
		% Two rows per wheel, along then across; along is "drive" when the
		% force points forward, "brake" when it points backward
		arrows = zeros(2*numberOfWheels, 4);
		arrows(1:2:end,:) = [wheelCentersWorld alongWheel];
		arrows(2:2:end,:) = [wheelCentersWorld acrossWheel];
		drawnPoints.ForceArrows = arrows;
		kinds = repmat("lateral", 2*numberOfWheels, 1);
		alongKinds = repmat("drive", numberOfWheels, 1);
		alongKinds(tireForces(:,1) < 0) = "brake";
		kinds(1:2:end) = alongKinds;
		drawnPoints.ForceArrowKinds = kinds;
	end
end
end % Ends fcn_INTERNAL_computePoints

%% fcn_INTERNAL_perWheel
function perWheel = fcn_INTERNAL_perWheel(values, numberOfWheels)
% One value per wheel, as a row. A double-track drawing given [front rear]
% gives each axle's value to both of its wheels: [FL RL RR FR]
values = values(:)';
if numel(values) == numberOfWheels
	perWheel = values;
else
	perWheel = values([1 2 2 1]);
end
end % Ends fcn_INTERNAL_perWheel

%% fcn_INTERNAL_torqueColors
function colors = fcn_INTERNAL_torqueColors(torqueFractions)
% Blends from red (-1, full brake) through blue (0) to green (+1, full drive)
brakeColor = [0.85 0.10 0.10];
idleColor = [0.15 0.35 0.85];
driveColor = [0.10 0.65 0.20];
fractions = min(max(torqueFractions(:), -1), 1);
colors = zeros(numel(fractions), 3);
for ith_wheel = 1:numel(fractions)
	if fractions(ith_wheel) >= 0
		colors(ith_wheel,:) = idleColor + fractions(ith_wheel)*(driveColor - idleColor);
	else
		colors(ith_wheel,:) = idleColor - fractions(ith_wheel)*(brakeColor - idleColor);
	end
end
end % Ends fcn_INTERNAL_torqueColors

%% fcn_INTERNAL_fieldOr
function value = fcn_INTERNAL_fieldOr(structure, fieldName, defaultValue)
% A structure's field, or the default if the field is missing or empty
if isfield(structure, fieldName) && ~isempty(structure.(fieldName))
	value = structure.(fieldName);
else
	value = defaultValue;
end
end % Ends fcn_INTERNAL_fieldOr

%% fcn_INTERNAL_mergeHandles
function plotHandles = fcn_INTERNAL_mergeHandles(plotHandles, givenHandles)
% Takes the given handles that are still open; the rest stay empty, to be
% drawn new
handleNames = fieldnames(plotHandles);
for ith_name = 1:numel(handleNames)
	if isfield(givenHandles, handleNames{ith_name}) && ~isempty(givenHandles.(handleNames{ith_name})) ...
			&& all(isgraphics(givenHandles.(handleNames{ith_name})))
		plotHandles.(handleNames{ith_name}) = givenHandles.(handleNames{ith_name});
	end
end
end % Ends fcn_INTERNAL_mergeHandles

%% fcn_INTERNAL_draw
function plotHandles = fcn_INTERNAL_draw(axesHandle, plotHandles, drawnPoints, details)
% Moves the objects that exist, and draws the ones that do not yet
plotHandles.Axes = axesHandle;
lineColor = details.Color(:)';
if details.AngleDrawGain == 1
	angleNote = '';
else
	angleNote = sprintf(' (angles drawn %gx)', details.AngleDrawGain);
end
holdWasOn = ishold(axesHandle);
hold(axesHandle, 'on');

% The body outline
plotHandles.Body = fcn_INTERNAL_patchOrMove(axesHandle, plotHandles.Body, drawnPoints.Body, [1 2 3 4], ...
	'FaceColor', lineColor, 'FaceAlpha', 0.15, 'EdgeColor', lineColor, 'LineWidth', 1.5, 'DisplayName', 'body');

% The axle lines (a point mass has none)
if ~isempty(drawnPoints.Frame)
	plotHandles.Frame = fcn_INTERNAL_lineOrMove(axesHandle, plotHandles.Frame, drawnPoints.Frame, ...
		'-', 'Color', lineColor, 'LineWidth', 2.5, 'DisplayName', 'axles');
end

% The wheels: one patch, a face per wheel, each its own color
if ~isempty(drawnPoints.Wheels)
	numberOfWheels = size(drawnPoints.WheelColors, 1);
	faces = reshape(1:4*numberOfWheels, 4, numberOfWheels)';
	plotHandles.Wheels = fcn_INTERNAL_patchOrMove(axesHandle, plotHandles.Wheels, drawnPoints.Wheels, faces, ...
		'FaceVertexCData', drawnPoints.WheelColors, 'FaceColor', 'flat', 'EdgeColor', [0.1 0.1 0.1], ...
		'LineWidth', 1, 'DisplayName', ['wheels' angleNote]);
	set(plotHandles.Wheels, 'FaceVertexCData', drawnPoints.WheelColors);
end

% The point mass's dot
if ~isempty(drawnPoints.Dot)
	plotHandles.Dot = fcn_INTERNAL_lineOrMove(axesHandle, plotHandles.Dot, drawnPoints.Dot, ...
		'o', 'MarkerSize', 8, 'MarkerFaceColor', lineColor, 'MarkerEdgeColor', 'k', 'DisplayName', 'point mass');
end

% Travel lines (for a point mass: its direction of travel)
if ~isempty(drawnPoints.TravelLines)
	plotHandles.TravelLines = fcn_INTERNAL_lineOrMove(axesHandle, plotHandles.TravelLines, drawnPoints.TravelLines, ...
		'-', 'Color', 0.5*lineColor, 'LineWidth', 1.2, 'DisplayName', ['direction of travel' angleNote]);
end

% Force arrows (quiver, with no automatic scaling: 1 m of arrow is
% 1/ForceScale newtons). "components": three quivers, each its own color:
% drive, brake, lateral. Each keeps one arrow per wheel from frame to
% frame; an arrow that is not of its kind just now has zero length, so a
% wheel can switch from drive to brake while animating. "total": one quiver
if ~isempty(drawnPoints.ForceArrows)
	arrows = drawnPoints.ForceArrows;
	kinds = drawnPoints.ForceArrowKinds;
	scaleNote = sprintf('(1 m = %g N)', 1/details.ForceScale);
	if details.ForceArrowStyle == "components"
		alongArrows = arrows(1:2:end,:);
		alongKinds = kinds(1:2:end);
		driveArrows = alongArrows; driveArrows(alongKinds ~= "drive", 3:4) = 0;
		brakeArrows = alongArrows; brakeArrows(alongKinds ~= "brake", 3:4) = 0;
		arrowSets = {driveArrows, brakeArrows, arrows(2:2:end,:)};
		arrowColors = {details.DriveForceColor(:)', details.BrakeForceColor(:)', details.LateralForceColor(:)'};
		arrowNames = {['drive forces ' scaleNote], ['brake forces ' scaleNote], ['lateral tire forces ' scaleNote]};
	else
		arrowSets = {arrows};
		arrowColors = {details.LateralForceColor(:)'};
		arrowNames = {['tire forces ' scaleNote]};
	end
	if isempty(plotHandles.ForceArrows)
		newArrows = gobjects(1, numel(arrowSets));
		for ith_set = 1:numel(arrowSets)
			theseArrows = arrowSets{ith_set};
			newArrows(ith_set) = quiver(axesHandle, theseArrows(:,1), theseArrows(:,2), theseArrows(:,3), theseArrows(:,4), 0, ...
				'Color', arrowColors{ith_set}, 'LineWidth', 2, 'MaxHeadSize', 0.6, 'DisplayName', arrowNames{ith_set});
		end
		plotHandles.ForceArrows = newArrows;
	else
		for ith_set = 1:numel(arrowSets)
			theseArrows = arrowSets{ith_set};
			set(plotHandles.ForceArrows(ith_set), 'XData', theseArrows(:,1), 'YData', theseArrows(:,2), ...
				'UData', theseArrows(:,3), 'VData', theseArrows(:,4));
		end
	end
end

if ~holdWasOn
	hold(axesHandle, 'off');
end
end % Ends fcn_INTERNAL_draw

%% fcn_INTERNAL_patchOrMove
function patchHandle = fcn_INTERNAL_patchOrMove(axesHandle, patchHandle, points, faces, varargin)
% A patch from points and faces, or the existing one moved there
if isempty(patchHandle)
	patchHandle = patch(axesHandle, 'Vertices', points, 'Faces', faces, varargin{:});
else
	set(patchHandle, 'Vertices', points, 'Faces', faces);
end
end % Ends fcn_INTERNAL_patchOrMove

%% fcn_INTERNAL_lineOrMove
function lineHandle = fcn_INTERNAL_lineOrMove(axesHandle, lineHandle, points, lineSpec, varargin)
% A line through points, or the existing one moved there
if isempty(lineHandle)
	lineHandle = plot(axesHandle, points(:,1), points(:,2), lineSpec, varargin{:});
else
	set(lineHandle, 'XData', points(:,1), 'YData', points(:,2));
end
end % Ends fcn_INTERNAL_lineOrMove
