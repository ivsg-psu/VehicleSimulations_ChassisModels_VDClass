% script_demo_VD_tires.m
% The tire models side by side: the same slip angles and the same load go
% into the LINEAR tire (st2dof) and the BRUSH tire (st5dof, dt7dof), on
% one figure that fills in as the demo goes. It ends on the money plot:
% where the linear tire stops being right.
%
% Everything is for the Prius's FRONT AXLE (both front tires together),
% at its static load: the single-track models treat an axle as one tire.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_tires
%   % * First write (W033): menu item "Tires", one narrative figure (L010)

% TO-DO:
%
% 2026_12_06 by Sean Brennan, sbrennan@psu.edu
% - Add the tire models of W032 when they exist

%% Settings (EDIT HERE)
slipAnglesDegrees = (-20:0.1:20)';     % the sweep of slip angles (wide enough for dry road to level off)
frictionCoefficients = [1.0 0.5];      % dry, then wet, for the brush tire
combinedSlipAngleDegrees = 4;          % slip angle held while braking (step 4)
wheelSlips = (0:-0.005:-0.3)';         % braking wheel slip, 0 to 30 percent
% Seconds to wait between steps, so each can be read (0: no waiting).
% Set it before running this script to change it.
if ~exist('demoPauseSeconds', 'var')
	demoPauseSeconds = 2;
end

%% The vehicle: the Prius every demo uses
testCase = fcn_VD_fillStandardTestCase('zero', FigNum=-1);
vehicleParameters = testCase.VehicleParameters;
vehicleBrush = fcn_VD_brushModelParameters(vehicleParameters, FigNum=-1);   % st5dof: per axle
axleLoads = vehicleBrush.m*9.81*[vehicleBrush.b; vehicleBrush.a]/vehicleBrush.L;   % [front; rear], N
frontAxleLoad = axleLoads(1);
frontCorneringStiffness = vehicleBrush.Ca(1);   % N/rad, both front tires

%% The one figure: force against slip angle (left), the friction circle (right)
figTires = figure(1); clf(figTires);
set(figTires, 'Name', 'Tires', 'NumberTitle', 'off');
tilesTires = tiledlayout(figTires, 4, 5, 'TileSpacing', 'compact');
storyAxes = nexttile(tilesTires, [1 5]);
axis(storyAxes, 'off');
storyText = text(storyAxes, 0, 1, '', 'VerticalAlignment', 'top', 'FontSize', 10, 'Interpreter', 'none');
forceAxes = nexttile(tilesTires, [3 3]);
hold(forceAxes, 'on'); grid(forceAxes, 'on');
xlabel(forceAxes, 'Slip angle [deg]'); ylabel(forceAxes, 'Lateral force, front axle [kN]');
title(forceAxes, 'Lateral force against slip angle', 'Interpreter', 'none');
circleAxes = nexttile(tilesTires, [3 2]);
hold(circleAxes, 'on'); grid(circleAxes, 'on'); axis(circleAxes, 'equal');
xlabel(circleAxes, 'Longitudinal force [kN]'); ylabel(circleAxes, 'Lateral force [kN]');
title(circleAxes, sprintf('Braking at %g deg slip angle', combinedSlipAngleDegrees), 'Interpreter', 'none');

storyLines = {sprintf(['The Prius''s front axle: load %.1f kN, cornering stiffness %.0f kN/rad (%.2f kN per degree). ' ...
	'The same slips go into each tire model.'], frontAxleLoad/1000, frontCorneringStiffness/1000, ...
	frontCorneringStiffness/1000*pi/180)};
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 1. The linear tire (st2dof): force grows with slip angle, without end
numberOfAngles = numel(slipAnglesDegrees);
linearForces = zeros(numberOfAngles, 1);
for ith_angle = 1:numberOfAngles
	slipRadians = slipAnglesDegrees(ith_angle)*pi/180;
	axleForces = fcn_VD_st2dofTireForcesLinear([slipRadians slipRadians], vehicleParameters, -1);
	linearForces(ith_angle) = axleForces(1);
end
plot(forceAxes, slipAnglesDegrees, linearForces/1000, 'k--', 'LineWidth', 1.5, ...
	'DisplayName', 'Linear: fcn_VD_st2dofTireForcesLinear');
legend(forceAxes, 'Location', 'northeast', 'Interpreter', 'none');
ylim(forceAxes, 1.6*frontAxleLoad/1000*[-1 1]);
linearForceAtMax = abs(linearForces(end));
storyLines{end+1} = sprintf(['1. Linear (st2dof): force = -(cornering stiffness) x (slip angle). At %g deg it gives %.1f kN, ' ...
	'%.1f times the axle''s load: no road can push that hard.'], slipAnglesDegrees(end), ...
	linearForceAtMax/1000, linearForceAtMax/frontAxleLoad);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 2. The brush tire (st5dof, dt7dof): the same slope, then it saturates
numberOfFrictions = numel(frictionCoefficients);
brushForces = zeros(numberOfAngles, numberOfFrictions);
saturationAnglesDegrees = zeros(1, numberOfFrictions);
for ith_friction = 1:numberOfFrictions
	mu = frictionCoefficients(ith_friction);
	for ith_angle = 1:numberOfAngles
		slipRadians = slipAnglesDegrees(ith_angle)*pi/180;
		tireForces = fcn_VD_st5dofTireForcesBrush([slipRadians; slipRadians], [0; 0], axleLoads, ...
			[mu; mu], vehicleBrush);
		brushForces(ith_angle, ith_friction) = tireForces(1, 2);
	end
	% The whole contact patch slides once tan(slip angle) = 3 mu Fz / Ca
	saturationAnglesDegrees(ith_friction) = atan(3*mu*frontAxleLoad/frontCorneringStiffness)*180/pi;
	plot(forceAxes, slipAnglesDegrees, brushForces(:, ith_friction)/1000, 'LineWidth', 2, ...
		'DisplayName', sprintf('Brush, friction %.1f: fcn_VD_st5dofTireForcesBrush', mu));
	legend(forceAxes, 'Location', 'northeast', 'Interpreter', 'none');
	drawnow;
end
peakBrushForces = max(abs(brushForces), [], 1);
storyLines{end+1} = sprintf(['2. Brush (st5dof, dt7dof): the same slope at small angles, then it levels off at ' ...
	'friction x load: %.1f kN (friction %.1f) from %.1f deg, %.1f kN (friction %.1f) from %.1f deg.'], ...
	peakBrushForces(1)/1000, frictionCoefficients(1), saturationAnglesDegrees(1), ...
	peakBrushForces(2)/1000, frictionCoefficients(2), saturationAnglesDegrees(2));
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 3. Braking while turning: the friction circle
combinedSlipRadians = combinedSlipAngleDegrees*pi/180;
numberOfSlips = numel(wheelSlips);
combinedForces = zeros(numberOfSlips, 2);   % [longitudinal lateral], front axle, friction 1
for ith_slip = 1:numberOfSlips
	tireForces = fcn_VD_st5dofTireForcesBrush([combinedSlipRadians; combinedSlipRadians], ...
		wheelSlips(ith_slip)*[1; 1], axleLoads, frictionCoefficients(1)*[1; 1], vehicleBrush);
	combinedForces(ith_slip, :) = tireForces(1, :);
end
circleAngles = linspace(0, 2*pi, 181)';
frictionLimit = frictionCoefficients(1)*frontAxleLoad;
plot(circleAxes, frictionLimit/1000*cos(circleAngles), frictionLimit/1000*sin(circleAngles), 'k:', ...
	'LineWidth', 1, 'DisplayName', sprintf('Friction circle: %.1f x load', frictionCoefficients(1)));
plot(circleAxes, combinedForces(:,1)/1000, combinedForces(:,2)/1000, 'LineWidth', 2, ...
	'DisplayName', sprintf('Wheel slip 0 to %.0f%%', 100*abs(wheelSlips(end))));
plot(circleAxes, combinedForces(1,1)/1000, combinedForces(1,2)/1000, 'o', 'MarkerSize', 7, ...
	'Color', [0.85 0.33 0.10], 'MarkerFaceColor', [0.85 0.33 0.10], 'DisplayName', 'No braking');
legend(circleAxes, 'Location', 'southoutside', 'Interpreter', 'none');
lateralKeptPercent = 100*combinedForces(end,2)/combinedForces(1,2);
storyLines{end+1} = sprintf(['3. Braking at %g deg slip angle (right): as the wheels slip 0 to %.0f%%, braking force grows ' ...
	'to %.1f kN and the lateral force, %.1f kN unbraked, ends at %.1f kN (%.0f%% kept). The total stays inside the circle.'], ...
	combinedSlipAngleDegrees, 100*abs(wheelSlips(end)), abs(combinedForces(end,1))/1000, ...
	abs(combinedForces(1,2))/1000, abs(combinedForces(end,2))/1000, lateralKeptPercent);
fcn_INTERNAL_tellStory(storyText, storyLines, demoPauseSeconds);

%% 4. The money plot: where the linear tire stops being right
% The first slip angle (positive side) where the brush force, on dry road,
% is 10 percent below the linear force
positiveAngles = slipAnglesDegrees > 0;
forceRatio = abs(brushForces(positiveAngles, 1))./abs(linearForces(positiveAngles));
positiveAngleList = slipAnglesDegrees(positiveAngles);
tenPercentAngleDegrees = positiveAngleList(find(forceRatio < 0.9, 1));
xline(forceAxes, tenPercentAngleDegrees*[-1 1], ':', 'LineWidth', 1.5, 'HandleVisibility', 'off');
shadeHandle = fill(forceAxes, tenPercentAngleDegrees*[-1 1 1 -1], 1.6*frontAxleLoad/1000*[-1 -1 1 1], ...
	[0.85 0.95 0.85], 'EdgeColor', 'none', 'DisplayName', sprintf('Linear within 10%%: |slip angle| < %.1f deg', ...
	tenPercentAngleDegrees));
uistack(shadeHandle, 'bottom');   % behind the curves
legend(forceAxes, 'Location', 'northeast', 'Interpreter', 'none');
storyLines{end+1} = sprintf(['4. The linear tire is within 10%% of the brush tire (dry) only below %.1f deg (shaded): ' ...
	'fine for gentle driving, wrong near the limit. Near the limit, or on a slippery road, use st5dof or dt7dof.'], ...
	tenPercentAngleDegrees);
fcn_INTERNAL_tellStory(storyText, storyLines, 0);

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

%% fcn_INTERNAL_tellStory
function fcn_INTERNAL_tellStory(storyText, storyLines, pauseSeconds)
% Shows the story so far on the figure and prints its newest line, then
% waits so it can be read
set(storyText, 'String', storyLines);
fprintf(1, '%s\n', storyLines{end});
drawnow;
if pauseSeconds > 0
	pause(pauseSeconds);
end
end % Ends fcn_INTERNAL_tellStory
