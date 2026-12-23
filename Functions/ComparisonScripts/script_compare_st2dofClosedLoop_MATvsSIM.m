%% script_compare_st2dofClosedLoop_MATvsSIM
% This script compares the closed-loop st2dof simulation in MATLAB,
% fcn_VD_st2dofClosedLoopRK4, with its Simulink twin,
% fcn_VD_st2dofClosedLoopSimulink (model mdl_VD_st2dofClosedLoop), on the
% maneuvers planned for the path-following homework (W050): a corner at
% 10 m/s, and a lane change at 20 and 30 m/s, each with a short (0.5 s)
% and a long (2 s) look-ahead time. Both versions use the same controller
% function and the same solver (RK4 / ode4), so they must agree within
% fcn_VD_getTestTolerances('MATLABvsSimulink') on every state and on the
% steering. The script stops with an error if they do not.

% REVISION HISTORY:
%
% As: script_compare_st2dofClosedLoop_MATvsSIM
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofClosedLoop_MATvsSIM
%   % * First write (W028), using script_compare_dt2dof_MATvsSIM as the
%   %   pattern
%
% 2026_12_08 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofClosedLoop_MATvsSIM
%   % * Calls the path-following controllers by their new names, fcn_VD_controllerDriverPath... (W064, D102)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofClosedLoop_MATvsSIM
%   % * The plot reads X and Y by name, not by column number (W006)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_st2dofClosedLoop_MATvsSIM
%   % * Solid lines only (L037)

% TO-DO:
% - 2026_12_02 by Sean Brennan, sbrennan@psu.edu
%   % Move the corner and lane-change paths into
%   % fcn_VD_fillStandardTestCase (made with the Path library) once that
%   % helper has paths (W050), and read them from there.

%% Prepare the workspace
close all; % close all the plots

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

% The vehicle and time step: the standard ones (README guideline D1)
standardCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = standardCase.VehicleParameters;
deltaT = standardCase.DeltaT;
wheelbase = vehicleParameters.DistancesWheelbase;
tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');

% The two paths, as [X Y] points every 0.5 m
% Corner: 50 m straight, a 90-degree LEFT turn of radius 30 m, 50 m straight
cornerRadius = 30;
straightIn = [(0:0.5:50)' zeros(101,1)];
arcAngles = linspace(0, pi/2, 95)';
arc = [50 + cornerRadius*sin(arcAngles), cornerRadius - cornerRadius*cos(arcAngles)];
straightOut = [(50+cornerRadius)*ones(100,1), cornerRadius + (0.5:0.5:50)'];
cornerPath = [straightIn; arc(2:end,:); straightOut];

% Lane change: 50 m straight, a smooth 3.5 m move LEFT over 60 m, 100 m straight
laneWidth = 3.5;
laneChangeX = (0:0.5:210)';
laneChangeY = zeros(size(laneChangeX));
inChange = laneChangeX>50 & laneChangeX<110;
laneChangeY(inChange) = laneWidth/2*(1 - cos(pi*(laneChangeX(inChange)-50)/60));
laneChangeY(laneChangeX>=110) = laneWidth;
laneChangePath = [laneChangeX laneChangeY];

% The maneuvers: {name, path, speed U in m/s, path length in m}
maneuvers = { ...
	'corner at 10 m/s',      cornerPath,     10, 147; ...
	'lane change at 20 m/s', laneChangePath, 20, 210; ...
	'lane change at 30 m/s', laneChangePath, 30, 210};
lookAheadTimes = [0.5 2]; % seconds

%% DEMO case: every maneuver, both look-ahead times
figNum = 10001;
titleString = sprintf('DEMO case: closed loop, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figHandle = figure(figNum); clf;
tiledlayout(figHandle, size(maneuvers,1), 2);

for ith_maneuver = 1:size(maneuvers,1)
	referencePath = maneuvers{ith_maneuver,2};
	U = maneuvers{ith_maneuver,3};
	% Stop 20 m before the path ends, so the look-ahead point stays on it
	timeInterval = [0 (maneuvers{ith_maneuver,4} - 20 - 2*U)/U];

	trajectoryAxes = nexttile;
	hold(trajectoryAxes,'on'); grid(trajectoryAxes,'on'); axis(trajectoryAxes,'equal');
	plot(trajectoryAxes, referencePath(:,1), referencePath(:,2), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 8, 'DisplayName','Reference path');
	differenceAxes = nexttile;
	hold(differenceAxes,'on'); grid(differenceAxes,'on');

	for lookAheadTime = lookAheadTimes
		% Look-ahead distance from the look-ahead time; the gain is the
		% pure-pursuit gain 2*L/d^2 for that distance (a reasonable
		% default; the homework explores others)
		lookAheadDistance = U*lookAheadTime;
		controllerParameters = struct( ...
			'LookAheadDistance', lookAheadDistance, ...
			'SteeringGain', 2*wheelbase/lookAheadDistance^2, ...
			'MaxSteeringAngle', 25*pi/180);

		[statesMAT, tMAT, steerMAT] = fcn_VD_st2dofClosedLoopRK4([0 0 0 0 0], deltaT, timeInterval, ...
			@fcn_VD_controllerDriverPathLookAhead, referencePath, controllerParameters, vehicleParameters, U, FigNum=-1);
		[statesSIM, tSIM, steerSIM] = fcn_VD_st2dofClosedLoopSimulink([0 0 0 0 0], deltaT, timeInterval, ...
			'fcn_VD_controllerDriverPathLookAhead', referencePath, controllerParameters, vehicleParameters, U, FigNum=-1);

		% Same times, same number of samples
		assert(isequal(size(statesMAT), size(statesSIM)));
		assert(max(abs(tMAT - tSIM)) < tolerance);

		% Every state and the steering agree
		stateDifferences = abs(statesMAT - statesSIM);
		maxDifference = max([stateDifferences(:); abs(steerMAT - steerSIM)]);
		fprintf(1,'   %-22s look-ahead %.1f s (%4.1f m): max difference MATLAB vs Simulink %.3e\n', ...
			maneuvers{ith_maneuver,1}, lookAheadTime, lookAheadDistance, maxDifference);
		assert(maxDifference < tolerance, ...
			'%s, look-ahead %.1f s: MATLAB and Simulink differ by %.3e (tolerance %.1e)', ...
			maneuvers{ith_maneuver,1}, lookAheadTime, maxDifference, tolerance);

		% The vehicle must actually turn (comparing two straight lines proves little)
		assert(max(abs(steerMAT)) > 0);

		vehicleMATLAB = fcn_VD_statesToStruct(statesMAT, 'st2dof', FigNum=-1);     % the states by name
		vehicleSimulink = fcn_VD_statesToStruct(statesSIM, 'st2dof', FigNum=-1);
		plot(trajectoryAxes, vehicleMATLAB.X, vehicleMATLAB.Y, '-', 'LineWidth', 4, ...
			'DisplayName', sprintf('MATLAB, %.1f s look-ahead', lookAheadTime));
		plot(trajectoryAxes, vehicleSimulink.X, vehicleSimulink.Y, 'k-', 'LineWidth', 1, ...
			'DisplayName', sprintf('Simulink, %.1f s look-ahead', lookAheadTime));
		plot(differenceAxes, tMAT, max(stateDifferences,[],2), '-', ...
			'DisplayName', sprintf('%.1f s look-ahead', lookAheadTime));
	end
	title(trajectoryAxes, maneuvers{ith_maneuver,1}, 'Interpreter','none');
	xlabel(trajectoryAxes, 'X [m]'); ylabel(trajectoryAxes, 'Y [m]');
	legend(trajectoryAxes, 'Location','best');
	title(differenceAxes, 'Largest state difference, MATLAB - Simulink', 'Interpreter','none');
	xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Difference [SI units]');
	legend(differenceAxes, 'Location','best');
end

sgtitle(figHandle, titleString, 'Interpreter','none');

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

fprintf(1,'All closed-loop cases agree within %.1e.\n', tolerance);
