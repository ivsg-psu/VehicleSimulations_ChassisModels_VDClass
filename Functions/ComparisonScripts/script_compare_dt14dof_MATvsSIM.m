%% script_compare_dt14dof_MATvsSIM
% This script compares the four-wheel car on its suspension, dt14dof, in MATLAB
% (fcn_VD_dt14dofRK4) and in Simulink (fcn_VD_dt14dofSimulink, which runs
% mdl_VD_dt14dofModel). Both take the same call. Both use classic Runge-Kutta
% (RK4 / ode4) with the same steps, so every state, load and force must agree
% within fcn_VD_getTestTolerances('MATLABvsSimulink') at every time. The script
% stops with an error if they do not.
%
% The cases together use every part of the model: springs, dampers, rubber
% stops, anti-roll bars, lifted wheels, a road with bumps and with patches of
% low friction, a road that does not go along X, locked wheels, arms, roll centers, and an early
% stop. What the two versions share, and so is not checked here, is listed in the
% header of fcn_VD_dt14dofSimulink.

% REVISION HISTORY:
%
% As: script_compare_dt14dof_MATvsSIM
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt14dof_MATvsSIM
%   % * First write (W156)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_compare_dt14dof_MATvsSIM
%   % * Two drives with swing arms: braking, and accelerating in a turn (W157)
%   % * Two drives with roll centers above the road (W197)

% TO-DO:
%
% (none)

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

tolerance = fcn_VD_getTestTolerances('MATLABvsSimulink');

%% DEMO case: dt14dof in twelve drives, MATLAB vs Simulink
figNum = 10001;
titleString = sprintf('DEMO case: dt14dof, MATLAB vs Simulink');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The cars: a 2013 Prius; the same with its center of mass at 0.95 m; and with
% anti-roll bars and rubber stops only 2 cm away
vehicleParameters = fcn_VD_getStudentVehicle(fullfile(pwd,'Data','vehicleParameters_2013ToyotaPriusFour.mat'), -1);
tallVehicle = fcn_VD_brushModelParameters(vehicleParameters, Model="dt7dof", FigNum=-1);
tallVehicle.h_cg = 0.95;
stiffCar = fcn_VD_dt14dofParameters(vehicleParameters, AntiRollStiffnesses=[15000 8000], TravelLimits=[-0.02 0.02]);
% Swing arms: an independent front suspension and a solid rear axle
armCar = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=[1.5 0.45; 1.2 0.5], AxleKinds=["independent" "solid"]);
% A roll axis that rises to the rear, alone and with those arms
axisCar = fcn_VD_dt14dofParameters(vehicleParameters, RollCenterHeights=[0.05 0.2]);
bothCar = fcn_VD_dt14dofParameters(vehicleParameters, ArmPivots=[1.5 0.45; 1.2 0.5], RollCenterHeights=[0.1 0.15]);

% The roads: a bump of 5 cm under the left wheels; the same on a road that goes
% north; and the bump again with half the friction from station 10 m on
bumpRoad = struct('Type', 'stGrid', 'ReferencePath', [0 0; 200 0], 'Stations', [0 12 12.5 13 200], 'Transverse', [-9 -0.1 0.1 9], ...
	'Heights', [0; 0; 1; 1]*[0 0 0.05 0 0]);
northRoad = bumpRoad; northRoad.ReferencePath = [0 0; 0 200];
slipperyRoad = bumpRoad; slipperyRoad.Friction = struct('Type', 'stRegions', 'Regions', [10 200 -Inf Inf 0.4], 'DefaultValue', 0.8);

% The steering: [t steering torque], and [t steering, torque of FL RL RR FR]
turn = [0 0 0; 0.3 0 0; 0.5 0.03 0; 9 0.03 0];
hardTurn = [0 0 0; 0.2 0.1 0; 9 0.1 0];
brakes = [0 0 -2000 -1500 -1500 -2000; 9 0 -2000 -1500 -1500 -2000];
softBrakes = [0 0 -300 -200 -200 -300; 9 0 -300 -200 -200 -300];
firmBrakes = [0 0 0 0 0 0; 0.2 0 -700 -350 -350 -700; 9 0 -700 -350 -350 -700];
allDrive = [0 0 0 0 0 0; 0.3 0.03 250 250 250 250; 9 0.03 250 250 250 250];

% name, all inputs of both functions
drives = { ...
	'a turn on level ground',   {[0 0 0 20 0 0], 0.01, [0 2], turn, vehicleParameters, 'SpeedToHold', 20}; ...
	'a bump in a turn',         {[0 0 0 15 0 0], 0.01, [0 2], turn, vehicleParameters, 'SpeedToHold', 15, 'RoadSurface', bumpRoad}; ...
	'bars and rubber stops',    {[0 0 0 15 0 0], 0.01, [0 2], turn, stiffCar, 'RoadSurface', bumpRoad}; ...
	'a tall car lifts wheels',  {[0 0 0 20 0 0], 0.005, [0 1.5], hardTurn, tallVehicle, 'SpeedToHold', 20, 'FrictionCoefficient', 0.9}; ...
	'a road that goes north',   {[0 0 pi/2 15 0 0], 0.01, [0 1.5], turn, vehicleParameters, 'RoadSurface', northRoad}; ...
	'friction from the road',   {[0 0 0 15 0 0], 0.01, [0 2], turn, vehicleParameters, 'RoadSurface', slipperyRoad}; ...
	'brakes that lock wheels',  {[0 0 0 20 0 0], 0.01, [0 1], brakes, vehicleParameters}; ...
	'braked to a stop',         {[0 0 0 3 0 0], 0.01, [0 3], softBrakes, vehicleParameters, 'InternalStep', 5E-5}; ...
	'arms, braking',           {[0 0 0 20 0 0], 0.01, [0 1.5], firmBrakes, armCar}; ...
	'arms, driving in a turn', {[0 0 0 10 0 0], 0.01, [0 1.5], allDrive, armCar}; ...
	'roll axis, bump in a turn', {[0 0 0 15 0 0], 0.01, [0 2], turn, axisCar, 'SpeedToHold', 15, 'RoadSurface', bumpRoad}; ...
	'roll axis, arms, braking', {[0 0 0 20 0 0], 0.01, [0 1.5], [turn(:,1:2) 200*[0 0 0 0; 0 0 0 0; -2 -1 -1 -2; -2 -1 -1 -2]], bothCar}};
comparedSignals = ["RoadHeights" "BodyHeights" "SpringElongations" "SuspensionForces" "AntiRollForces" "ArmForces" "TireForces" ...
	"TireForcesLongitudinal" "TireForcesLateral" "Acceleration"];

for ith_drive = size(drives,1):-1:1                                         % the first one last: it is plotted
	[statesMATLAB, timeMATLAB, inputsMATLAB, resultsMATLAB] = fcn_VD_dt14dofRK4(drives{ith_drive,2}{:});
	[statesSimulink, timeSimulink, inputsSimulink, resultsSimulink] = fcn_VD_dt14dofSimulink(drives{ith_drive,2}{:});
	assert(isequal(size(statesMATLAB), size(statesSimulink)), '%s: %d and %d times', drives{ith_drive,1}, numel(timeMATLAB), numel(timeSimulink));
	differenceVsTime = max(abs(statesMATLAB - statesSimulink), [], 2);
	largestDifference = max([differenceVsTime; abs(timeMATLAB - timeSimulink); max(abs(inputsMATLAB - inputsSimulink), [], 2)]);
	forceDifference = 0;
	for signalName = comparedSignals
		forceDifference = max(forceDifference, max(abs(resultsMATLAB.(signalName) - resultsSimulink.(signalName)), [], 'all'));
	end
	fprintf(1,'   %-24s: largest difference of states and inputs %.1e, of loads, forces and heights %.1e\n', drives{ith_drive,1}, largestDifference, forceDifference);
	assert(largestDifference < tolerance && forceDifference < tolerance, '%s: MATLAB and Simulink differ', drives{ith_drive,1});
	assert(isequal(resultsMATLAB.IsAirborne, resultsSimulink.IsAirborne) && resultsMATLAB.EndReason == resultsSimulink.EndReason);

	% Each drive has to do what it is here for, or agreeing proves little
	switch ith_drive
		case 1, assert(max(abs(statesMATLAB(:,13))) > 0.03);                                                  % it leans
		case 2, assert(max(resultsMATLAB.RoadHeights, [], 'all') > 0.03 && any(resultsMATLAB.IsAirborne, 'all'));
		case 3, assert(max(resultsMATLAB.SpringElongations, [], 'all') > 0.02 && min(resultsMATLAB.SpringElongations, [], 'all') < -0.02 && max(abs(resultsMATLAB.AntiRollForces), [], 'all') > 100);
		case 4, assert(nnz(resultsMATLAB.IsAirborne) > 50);
		case 5, assert(max(resultsMATLAB.RoadHeights, [], 'all') > 0.03 && max(statesMATLAB(:,2)) > 15);
		case 6
			withoutPatch = fcn_VD_dt14dofRK4(drives{2,2}{1:5}, 'RoadSurface', bumpRoad, 'FrictionCoefficient', 0.8);
			assert(max(abs(statesMATLAB - withoutPatch), [], 'all') > 0.01);                                  % the patch matters
		case 7, assert(any(statesMATLAB(:,7:10) == 0, 'all'));
		case 8, assert(resultsMATLAB.EndReason == "stopped" && timeMATLAB(end) < 3);
		case 9, assert(all(resultsMATLAB.ArmForces(end,[1 4]) > 300) && all(resultsMATLAB.ArmForces(end,[2 3]) < -300));    % up in front, down at the rear
		case 10, assert(all(resultsMATLAB.ArmForces(end,[2 3]) > 100) && max(abs(statesMATLAB(:,13))) > 0.01);
		case {11, 12}
			flatCar = drives{ith_drive,2}{5}; flatCar.Arms.RollCenterHeights = zeros(4,1);
			withoutAxis = fcn_VD_dt14dofRK4(drives{ith_drive,2}{1:4}, flatCar, drives{ith_drive,2}{6:end});
			assert(max(abs(statesMATLAB - withoutAxis), [], 'all') > 0.01);                                  % the roll axis matters
	end
end

% Plot the first drive: roll in both, and the largest difference of any state
figHandle = figure(figNum); clf(figHandle);
tiles = tiledlayout(figHandle, 1, 2);
rollAxes = nexttile(tiles);
hold(rollAxes, 'on'); grid(rollAxes, 'on');
plot(rollAxes, timeMATLAB, 180/pi*statesMATLAB(:,13), 'k-', 'LineWidth', 5, 'DisplayName', 'MATLAB (RK4)');
plot(rollAxes, timeSimulink, 180/pi*statesSimulink(:,13), '-', 'Color', [0.85 0.10 0.10], 'LineWidth', 1.5, 'DisplayName', 'Simulink (ode4)');
xlabel(rollAxes, 'Time [s]'); ylabel(rollAxes, 'Roll, right side down [deg]');
legend(rollAxes, 'Location', 'best');
differenceAxes = nexttile(tiles);
semilogy(differenceAxes, timeMATLAB, max(differenceVsTime, 1E-17), 'k-');
hold(differenceAxes, 'on'); grid(differenceAxes, 'on');
plot(differenceAxes, timeMATLAB([1 end]), tolerance*[1 1], 'r-');
xlabel(differenceAxes, 'Time [s]'); ylabel(differenceAxes, 'Largest difference of any state [SI units]');
title(tiles, titleString, 'Interpreter', 'none');

% Make sure plot opened up
assert(~isempty(findall(groot, 'Type', 'figure', 'Number', figNum)));

fprintf(1,'dt14dof agrees within %.1e in MATLAB and Simulink.\n', tolerance);
