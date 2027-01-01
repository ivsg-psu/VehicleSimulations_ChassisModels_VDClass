function turnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, times, vehicleParameters, options)
%% fcn_VD_maneuverEnvelopesTurnTable
% Makes a table of corrections for a maneuver envelope: how far each point
% of each path moves when the car is ALREADY turning as the maneuver
% starts. The envelope itself is made once, for a car going straight;
% fcn_VD_maneuverEnvelopesCorrectForCurve then adds the correction for the
% curvature of the road, with no new simulation (design note
% Documentation_VDClass_PathTrees.md, sections 2.5 and 2.6).
%
% Every path point has its own correction, because the wheels need time to
% turn: from a left bend they take longer to reach a target on the right
% than one on the left (Sean, D296).
%
% The model is st5dof, whose brush tires lose grip near the limit. There a
% little more curvature needs a lot more steering, so the stored turns are
% spaced evenly in the STEERING that holds the turn. That puts them close
% together near the grip limit, where the paths change fastest.
%
% The paths are laid out along the ROAD: the car starts at the origin,
% moving along +X. In a steady turn the car's nose does not point exactly
% the way it moves (at 55 mph and 0.7 g it points about 0.1 rad into the
% turn), so on a curve the paths start with a heading that is not zero.
%
% The table takes a few seconds to make: make it once and keep it (for
% example with fcn_VD_demoStoredResults).
%
% FORMAT:
%
%      turnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, times, ...
%          vehicleParameters, (NumberOfTurns=...), ...
%          (NumberOfPrimitives=...), (GripShare=...), (FigNum=...))
%
% INPUTS:
%
%      capability: from fcn_VD_maneuverEnvelopesCapability, for ONE speed.
%      Its Speed, FrictionCoefficient, MaxUsableSteeringAngle and
%      MaxSteeringRate are used.
%
%      times: N x 1 column of times, equal steps, in seconds.
%
%      vehicleParameters: the standard parameter structure (for example
%      Data/vehicleParameters_2013ToyotaPriusFour.mat).
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      NumberOfTurns: how many turns to store, besides going straight.
%      Default 5 (Q382 A).
%
%      NumberOfPrimitives: K, how many steering commands. Default 21.
%
%      GripShare: the tightest stored turn, as a share of friction x g.
%      Default 0.93 (0.70 g at friction 0.75).
%
%      FigNum: a figure number to plot the corrections of the tightest
%      stored turn. If -1, skips input checks and plotting (fast mode).
%      Default [].
%
% OUTPUTS:
%
%      turnTable: a structure with
%          BaseEnvelope        the envelope of a car going straight, in the
%                              form fcn_VD_maneuverEnvelopesSimulate gives
%                              (Model "st5dof")
%          Corrections         N x 3 x K x (NumberOfTurns+1): for each time,
%                              path and stored turn, [ahead left heading]
%                              (m, m, rad), along and to the left of the
%                              base path at that point. Page 1 is all zero.
%                              The first row holds only the heading: the
%                              nose's angle from the road
%          StoredCurvatures    1 x (NumberOfTurns+1), 1/m, from 0. Left
%                              turns only: right turns are mirror images
%          StoredSteering      the steering that holds each stored turn, rad
%          CurveCurvatures, CurveSteering
%                              the same relation at 41 or more points, to
%                              find the steering for any curvature
%          FrictionCoefficient, SteeringTargets (1 x K, rad)
%
% DEPENDENCIES:
%
%      fcn_VD_brushModelParameters
%      fcn_VD_maneuverEnvelopesPrimitives
%      fcn_VD_maneuverEnvelopesSteadyTurn
%      fcn_VD_maneuverEnvelopesTransform
%      fcn_VD_st5dofRK4
%
% EXAMPLES:
%
%      load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
%      capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, 55*0.44704);
%      turnTable = fcn_VD_maneuverEnvelopesTurnTable(capability, (0:0.01:2)', vehicleParameters);
%      envelopeOnBend = fcn_VD_maneuverEnvelopesCorrectForCurve(turnTable, 1/150);
%
%     See the script: script_test_fcn_VD_maneuverEnvelopesTurnTable
%     for a full test suite.
%
% This function was written on 2026_12_23 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesTurnTable
%   % * First write (W159, D296, D297)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_maneuverEnvelopesTurnTable
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu
% - Several speeds and frictions in one table (a table is for one of each).

arguments
	capability
	times
	vehicleParameters
	options.NumberOfTurns = 5
	options.NumberOfPrimitives = 21
	options.GripShare = 0.93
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
	neededFields = {'Speed','Wheelbase','FrictionCoefficient','MaxUsableSteeringAngle','MaxSteeringRate'};
	if ~isstruct(capability) || ~all(isfield(capability, neededFields)) || numel(capability.Speed)~=1
		error('fcn_VD_maneuverEnvelopesTurnTable:badCapability', 'capability must come from fcn_VD_maneuverEnvelopesCapability, for one speed.');
	end
	if ~isnumeric(times) || ~iscolumn(times) || numel(times) < 2 || any(diff(times) <= 0) || (max(diff(times)) - min(diff(times))) > 1E-9
		error('fcn_VD_maneuverEnvelopesTurnTable:badTimes', 'times must be an N x 1 column, N >= 2, rising in equal steps.');
	end
	if ~isstruct(vehicleParameters)
		error('fcn_VD_maneuverEnvelopesTurnTable:badVehicle', 'vehicleParameters must be a structure.');
	end
	if ~isscalar(options.NumberOfTurns) || options.NumberOfTurns < 1 || options.NumberOfTurns~=round(options.NumberOfTurns)
		error('fcn_VD_maneuverEnvelopesTurnTable:badNumberOfTurns', 'NumberOfTurns must be a whole number, at least 1.');
	end
	if ~isscalar(options.GripShare) || ~(options.GripShare > 0) || ~(options.GripShare < 1)
		error('fcn_VD_maneuverEnvelopesTurnTable:badGripShare', 'GripShare must be between 0 and 1.');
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
speed = capability.Speed;
frictionCoefficient = capability.FrictionCoefficient;
if isfield(vehicleParameters,'Ca') && isfield(vehicleParameters,'m')
	vehicle = vehicleParameters;
else
	vehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="st5dof", FigNum=-1);
end
Ntimes = numel(times);

% How much steering holds each turn, from straight to the tightest
largestCurvature = options.GripShare*frictionCoefficient*9.81/speed^2;
curveCurvatures = linspace(0, largestCurvature, 101)';
curve = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, speed, curveCurvatures, FrictionCoefficient=frictionCoefficient, FigNum=-1);
if any(diff(curve.Steering) <= 0)
	error('fcn_VD_maneuverEnvelopesTurnTable:steeringNotRising', ...
		'At %.1f m/s a tighter turn does not always need more steering (the car oversteers), so the stored turns cannot be spaced by steering.', speed);
end

% The stored turns: equal steps in steering
storedSteering = linspace(0, curve.Steering(end), options.NumberOfTurns + 1);
storedCurvatures = interp1(curve.Steering, curveCurvatures, storedSteering);
storedCurvatures([1 end]) = [0 largestCurvature];
stored = fcn_VD_maneuverEnvelopesSteadyTurn(vehicle, speed, storedCurvatures', FrictionCoefficient=frictionCoefficient, FigNum=-1);

% All paths, for each stored turn
[~, steeringTargets] = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=options.NumberOfPrimitives, FigNum=-1);
Nmaneuvers = numel(steeringTargets);
allPoses = nan(Ntimes, 3, Nmaneuvers, options.NumberOfTurns + 1);
for ith_turn = 1:(options.NumberOfTurns + 1)
	steeringHistories = fcn_VD_maneuverEnvelopesPrimitives(capability, times, NumberOfPrimitives=options.NumberOfPrimitives, ...
		PresentSteering=stored.Steering(ith_turn), FigNum=-1);
	% The torque that held the speed on the bend is kept during the maneuver
	torques = repmat([stored.FrontTorque(ith_turn) 0], Ntimes, 1);
	% The direction the car moves, seen from its nose
	noseToRoad = atan2(stored.InitialStates(ith_turn,2), stored.InitialStates(ith_turn,1));
	for ith_maneuver = 1:Nmaneuvers
		states = fcn_VD_st5dofRK4(stored.InitialStates(ith_turn,:), times(2)-times(1), [times(1) times(end)], ...
			[times steeringHistories(:,ith_maneuver) torques], vehicle, FrictionCoefficient=frictionCoefficient, FigNum=-1);
		if size(states,1)~=Ntimes
			error('fcn_VD_maneuverEnvelopesTurnTable:endedEarly', 'A maneuver ended early: the car stopped or spun out.');
		end
		% Turn the path so that the car starts out moving along +X, the
		% road's direction, instead of pointing along +X
		allPoses(:,:,ith_maneuver,ith_turn) = fcn_VD_maneuverEnvelopesTransform(states(:,6:8), [0 0 -noseToRoad], FigNum=-1);
	end
end

% The corrections: each point's shift from the base path, turned into the
% base path's own directions (ahead along it, and to its left)
basePoses = allPoses(:,:,:,1);
shifts = allPoses - basePoses;
cosBase = cos(basePoses(:,3,:));
sinBase = sin(basePoses(:,3,:));
corrections = shifts;
corrections(:,1,:,:) =  cosBase.*shifts(:,1,:,:) + sinBase.*shifts(:,2,:,:);
corrections(:,2,:,:) = -sinBase.*shifts(:,1,:,:) + cosBase.*shifts(:,2,:,:);

endPoses = reshape(basePoses(end,:,:), 3, Nmaneuvers)';
outlinePath = [basePoses(:,1:2,1); endPoses(2:end-1,1:2); flipud(basePoses(:,1:2,Nmaneuvers))];
baseEnvelope = struct( ...
	'Times', times, ...
	'Poses', basePoses, ...
	'EndPoses', endPoses, ...
	'OutlinePath', outlinePath, ...
	'SweptArea', polyarea(outlinePath(:,1), outlinePath(:,2)), ...
	'Speed', speed, ...
	'Wheelbase', capability.Wheelbase, ...
	'Model', "st5dof", ...
	'LateralStates', []);

turnTable = struct( ...
	'BaseEnvelope', baseEnvelope, ...
	'Corrections', corrections, ...
	'StoredCurvatures', storedCurvatures, ...
	'StoredSteering', stored.Steering', ...
	'CurveCurvatures', curveCurvatures, ...
	'CurveSteering', curve.Steering, ...
	'FrictionCoefficient', frictionCoefficient, ...
	'SteeringTargets', steeringTargets);

%% Plot the results (for debugging)?
if flag_do_plots
	figHandle = figure(options.FigNum);
	clf(figHandle);
	axesHandle = axes(figHandle);
	hold(axesHandle,'on');
	grid(axesHandle,'on');
	plot(axesHandle, speed*(times - times(1)), reshape(corrections(:,2,:,end), Ntimes, Nmaneuvers), 'LineWidth', 1);
	xlabel(axesHandle, 'Distance along the path (m)');
	ylabel(axesHandle, 'Correction to the left (m)');
	title(axesHandle, sprintf('Corrections of %d paths, already turning at %.2f g (%.1f m/s)', Nmaneuvers, speed^2*largestCurvature/9.81, speed));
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
