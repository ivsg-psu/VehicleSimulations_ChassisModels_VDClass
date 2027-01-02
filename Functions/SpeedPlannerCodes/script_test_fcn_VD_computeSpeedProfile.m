%% script_test_fcn_VD_computeSpeedProfile
% Tests: fcn_VD_computeSpeedProfile
%
% REVISION HISTORY:
% 2026_06_07 by Aneesh Batchu, abb6486@psu.edu
% - In script_test_fcn_VD_computeSpeedProfile
%   % * Wrote the code originally
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_computeSpeedProfile
%   % * The FAST-mode timing section keeps the fast-mode output
%   %   (UxdFast) that its assertions check; before, it was thrown away,
%   %   so the section only passed after an earlier one. VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_computeSpeedProfile
%   % * Section titles and header as in the IVSG template; same code (W189)
%   % * New TEST case 20004 (figures 20004 to 20006): Gao's Figures 5-4 to
%   %   5-6, from script_VD_reproduceGaoChapter5Figs by A. Batchu (W204)

% TO-DO:
%
% (none)

%% Set up the workspace
close all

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all;
fprintf(1, 'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: Sample road with one low-friction patch in the curve
figNum = 10001;
titleString = sprintf('DEMO case: Speed profile on a sample road with one low friction patch');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;

% Build the sample road: 200 m straight + 90-deg left turn at R = 200 m
% + 200 m straight. One low-friction patch inside the curve.

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];


roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (figNum + 1000));

% Planner settings: posted speed 32 m/s, friction margin lambda = 0.9,
% initial and terminal speeds at the posted speed (cruising entry/exit).

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

% Call the function with plotting on
[Ux_desired, speedProfileData] = ...
    fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (figNum));

sgtitle(titleString, 'Interpreter', 'none');

% Variable types
assert(isnumeric(Ux_desired));
assert(isstruct(speedProfileData));

% Variable sizes
assert(isequal(size(Ux_desired), size(road.s)));
assert(isequal(size(speedProfileData.U_corner), size(road.s)));
assert(isequal(size(speedProfileData.U_forward), size(road.s)));
assert(isequal(size(speedProfileData.U_backward), size(road.s)));

% Variable values: U_xd must not exceed posted speed anywhere
assert(all(Ux_desired <= plannerSettings.U_posted + 1e-9));

% On the low-friction patch the speed must be slower than the posted speed
in_patch = (road.s >= 350) & (road.s <= 450);
assert(max(Ux_desired(in_patch)) < plannerSettings.U_posted);

% Make sure plot opened up
assert(isequal(get(gcf, 'Number'), figNum));

%% DEMO case: straight road only - speed should hold at posted speed

figNum = 10002;
titleString = sprintf('DEMO case: straight road only - speed should hold at posted speed');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 500;
roadSpec(1).radius = [];
roadSpec(1).angle  = [];
roadSpec(1).grade  = [];

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = [];
frictionSpec(1).s_end      = [];
frictionSpec(1).mu         = [];

% Build a road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, 1, (figNum+1000));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

% Call the function
Ux_desired = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (figNum));

% On a straight road with cruising entry/exit, the speed should be
% exactly U_posted everywhere.
assert(all(abs(Ux_desired - plannerSettings.U_posted) < 1e-9));

%% DEMO case: Speed profile on a sample road with one very low friction (0.05) patch

figNum = 10003;
titleString = sprintf('DEMO case: Speed profile on a sample road with one very low friction (0.05) patch');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;


clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.05;

ds = 1;
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (figNum+1000));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

% Call the function with plotting on
[Ux_desired, speedProfileData] = ...
    fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (figNum));

sgtitle(titleString, 'Interpreter', 'none');

% Variable types
assert(isnumeric(Ux_desired));
assert(isstruct(speedProfileData));

% Variable sizes
assert(isequal(size(Ux_desired), size(road.s)));
assert(isequal(size(speedProfileData.U_corner),   size(road.s)));
assert(isequal(size(speedProfileData.U_forward),  size(road.s)));
assert(isequal(size(speedProfileData.U_backward), size(road.s)));

% Variable values: U_xd must not exceed posted speed anywhere
assert(all(Ux_desired <= plannerSettings.U_posted + 1e-9));

% On the low-friction patch the speed must be slower than the posted speed
in_patch = (road.s >= 350) & (road.s <= 450);
assert(max(Ux_desired(in_patch)) < plannerSettings.U_posted);

% Make sure plot opened up
assert(isequal(get(gcf, 'Number'), figNum));


%% DEMO case: Speed profile on a sample road with two low friction patches and 0.6 default friction
 
figNum = 10004;
titleString = sprintf('DEMO case: Speed profile on a sample road with two low friction patches and 0.6 default friction');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.6;
frictionSpec(1).s_start    = 150;
frictionSpec(1).s_end      = 250;
frictionSpec(1).mu         = 0.4;

frictionSpec(2).mu_default = 0.6;
frictionSpec(2).s_start    = 450;
frictionSpec(2).s_end      = 550;
frictionSpec(2).mu         = 0.1;

ds = 1;
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (figNum+1000));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

% Call the function 
[Ux_desired, speedProfileData] = ...
    fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (figNum));

sgtitle(titleString, 'Interpreter', 'none');

% Variable types
assert(isnumeric(Ux_desired));
assert(isstruct(speedProfileData));

% Variable sizes
assert(isequal(size(Ux_desired), size(road.s)));
assert(isequal(size(speedProfileData.U_corner),   size(road.s)));
assert(isequal(size(speedProfileData.U_forward),  size(road.s)));
assert(isequal(size(speedProfileData.U_backward), size(road.s)));

% Variable values: U_xd must not exceed posted speed anywhere
assert(all(Ux_desired <= plannerSettings.U_posted + 1e-9));

% On the low-friction patch 1 the speed must be slower than the posted speed
in_patch1 = (road.s >= 150) & (road.s <= 250);
assert(max(Ux_desired(in_patch1)) <= plannerSettings.U_posted);

% On the low-friction patch 2 the speed must be slower than the posted speed
in_patch2 = (road.s >= 450) & (road.s <= 550);
assert(max(Ux_desired(in_patch2)) <= plannerSettings.U_posted);

% Make sure plot opened up
assert(isequal(get(gcf, 'Number'), figNum));


%% Check assertions for basic path operations and function testing
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                              _   _
%      /\                     | | (_)
%     /  \   ___ ___  ___ _ __| |_ _  ___  _ __  ___
%    / /\ \ / __/ __|/ _ \ '__| __| |/ _ \| '_ \/ __|
%   / ____ \\__ \__ \  __/ |  | |_| | (_) | | | \__ \
%  /_/    \_\___/___/\___|_|   \__|_|\___/|_| |_|___/
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Assertions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all;
fprintf(1, 'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: Effect of friction margin lambda

figNum = 20001;
titleString = sprintf('TEST case: Speed profile sweeping lambda (friction margin)');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, -1);

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.g = 9.81;

lambdas = [1.0, 0.9, 0.8, 0.7];
colors  = lines(numel(lambdas)); % Easiest way to assign different colors

hold on; 
grid on;

for ith_lambda = 1:numel(lambdas)
    plannerSettings.lambda = lambdas(ith_lambda);
    Uxd_i = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, -1);
    plot(road.s, Uxd_i, 'LineWidth', 1.5, ...
         'Color', colors(ith_lambda,:), ...
         'DisplayName', sprintf('\\lambda = %.1f', lambdas(ith_lambda)));
end
yline(plannerSettings.U_posted, ':', 'U_{posted}', 'Color', [0.4 0.4 0.4], 'DisplayName','U_{posted}');

xlabel('Arc length s (m)');
ylabel('U_{x,d}(s) (m/s)');
% title('Speed profile dependence on lambda');
legend('Location', 'best');

sgtitle(titleString, 'Interpreter', 'none');


%% TEST case: Effect of posted speed

figNum = 20002;
titleString = sprintf('TEST case: Speed profile sweeping U_posted');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);
figure(figNum); clf;

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, -1);

clear plannerSettings
plannerSettings.g = 9.81;
plannerSettings.lambda = 0.9;

posted_speeds = [25, 32, 40];
colors = lines(numel(posted_speeds));

hold on; 
grid on;
for jth_speed = 1:numel(posted_speeds)
    plannerSettings.U_posted = posted_speeds(jth_speed);
    plannerSettings.U_initial = posted_speeds(jth_speed);
    plannerSettings.U_terminal = posted_speeds(jth_speed);

    Uxd_j = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, []);
    plot(road.s, Uxd_j, 'LineWidth', 1.5, ...
        'Color', colors(jth_speed,:), ...
        'DisplayName', sprintf('U_{posted} = %.0f m/s', posted_speeds(jth_speed)));
end

temp = axis;
axis_range_x = temp(2)-temp(1);
axis_range_y = temp(4)-temp(3);
percent_larger = 0.1;
axis([temp(1)-percent_larger*axis_range_x, temp(2)+percent_larger*axis_range_x,  temp(3)-percent_larger*axis_range_y, temp(4)+percent_larger*axis_range_y]);

xlabel('Arc length s (m)');
ylabel('U_{x,d}(s) (m/s)');
% title('Speed profile dependence on posted speed limit');
legend('Location', 'best');

sgtitle(titleString, 'Interpreter', 'none');

%% TEST case: Convergence of RK4 under grid refinement

figNum = 20003;
titleString = sprintf('DEMO case: Convergence of RK4 under grid refinement');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);

clear roadSpec
roadSpec(1).type   = 'arc';
roadSpec(1).radius = 100;           % tighter curve so cornering limit binds
roadSpec(1).length = [];
roadSpec(1).angle  = +pi/2;
roadSpec(1).grade  = [];

clear frictionSpec
frictionSpec(1).mu_default = 0.4;   % low friction so cornering limit binds
frictionSpec(1).s_start = [];
frictionSpec(1).s_end   = [];
frictionSpec(1).mu      = [];
% No patches; the friction is uniform at 0.7.

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 5.0;   % start slow so forward pass works hard
plannerSettings.U_terminal = 100.0; % effectively unbounded
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

ds_grid = [4, 2, 1, 0.5, 0.25];
end_values = zeros(size(ds_grid));

for ith_grid = 1:length(ds_grid)
    [roadArc, muArc] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds_grid(ith_grid), -1);
    Uxd_arc = fcn_VD_computeSpeedProfile(roadArc, muArc, plannerSettings, -1);
    end_values(ith_grid) = Uxd_arc(end);
end

fprintf(1, '\nConvergence values:\n');
for ith_grid = 1:length(ds_grid)
    fprintf(1, '  ds = %5.2f m  -->  U_x(s_end) = %.6f m/s\n', ds_grid(ith_grid), end_values(ith_grid));
end

figure(figNum); clf;
% plot(ds_grid, end_values, 'o-', 'LineWidth', 1.5, 'MarkerSize', 8);
semilogx(ds_grid, end_values, 'o-', 'LineWidth', 1.5, 'MarkerSize', 8);
grid on;
xlabel('Step size ds (m)');
ylabel('U_{x,d}(s_{end}) (m/s)');
title('Convergence of RK4 end-of-arc speed under grid refinement');
ylim([min(end_values) - 1e-5, max(end_values) + 1e-5]);
% sgtitle(titleString, 'Interpreter', 'none');

% Variable values: results at ds = 1, 0.5, 0.25 should agree to within
% 1e-3 m/s (RK4 has O(ds^4) error).
assert(abs(end_values(3) - end_values(5)) < 1e-3);

%% TEST case: Gao's dissertation, Figures 5-4 to 5-6: an oval with four low-friction patches
% From script_VD_reproduceGaoChapter5Figs, written on 2026_07_09 by Aneesh
% Batchu, abb6486@psu.edu: "Reproduction of Gao dissertation Figures 5-4,
% 5-5, and 5-6". Same road, friction, grade, and planner settings. The road
% is read off Gao's figures, so the comparison with them is by eye; the
% assertions check what the figures show.

figNum = 20004;
titleString = sprintf('TEST case: Gao Figure 5-4, the oval road');
fprintf(1, 'Figure %.0f: %s\n', figNum, titleString);

% The oval: two straights of 300 m and two turns of 190 m radius, with a
% 150 m spiral into and out of each turn. It starts in the middle of the
% bottom straight, and ends there.
turnRadius = 190;
spiralLength = 150;
arcAngle = pi - spiralLength/turnRadius; % each spiral turns half as much as an arc of its length

clear roadSpec
roadSpec = struct( ...
	'type',    {'straight', 'spiral', 'arc', 'spiral', 'straight', 'spiral', 'arc', 'spiral', 'straight'}, ...
	'length',  {150, spiralLength, [], spiralLength, 300, spiralLength, [], spiralLength, 150}, ...
	'radius',  {[], [], turnRadius, [], [], [], turnRadius, [], []}, ...
	'angle',   {[], [], arcAngle, [], [], [], arcAngle, [], []}, ...
	'k_start', {[], 0, [], 1/turnRadius, [], 0, [], 1/turnRadius, []}, ...
	'k_end',   {[], 1/turnRadius, [], 0, [], 1/turnRadius, [], 0, []}, ...
	'grade',   []);

% Friction 0.85, and four patches with less
clear frictionSpec
frictionSpec = struct( ...
	'mu_default', 0.85, ...
	's_start',    {420, 790, 1180, 1480}, ...
	's_end',      {790, 1180, 1480, 1790}, ...
	'mu',         {0.30, 0.40, 0.15, 0.35});

ds = 1;
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, -1);

% Uphill into the first turn, and downhill after it
road.theta = zeros(size(road.s));
road.theta(road.s >= 100 & road.s <= 350) = +0.06;
road.theta(road.s >= 850 & road.s <= 1050) = -0.06;

clear plannerSettings
plannerSettings.U_posted   = 50.0;
plannerSettings.U_initial  = 50.0;
plannerSettings.U_terminal = 50.0;
plannerSettings.lambda     = 0.95;
plannerSettings.g          = 9.81;

[Ux_desired, speedProfileData] = ...
	fcn_VD_computeSpeedProfile(road, mu, plannerSettings, -1);

% The two limits that the plan must respect, worked out here again, not
% taken from the function: the friction that may be used (as an
% acceleration), and the speed at which turning and holding the car on the
% grade use all of it
gravity = plannerSettings.g;
frictionLimit = plannerSettings.lambda*mu*gravity.*cos(road.theta);
turningLimit = sqrt(frictionLimit.^2 - (gravity*sin(road.theta)).^2);
cornerSpeed = sqrt(turningLimit./max(abs(road.kappa), 1e-12));

% The friction the plan uses, from the slope of the planned speed. Each
% value is for the middle of a step
middleOf = @(values) (values(1:end-1) + values(2:end))/2;
forwardAcceleration = diff(Ux_desired.^2)/2./diff(road.s);
frictionUsed = hypot(forwardAcceleration + gravity*sin(middleOf(road.theta)), ...
	middleOf(road.kappa.*Ux_desired.^2));

% Gao Figure 5-4: the road from above, colored by the kind of piece
pieceColors = struct('straight', [0.20 0.80 0.20], 'spiral', [0.00 0.20 0.90], 'arc', [0.95 0.15 0.85]);
figure(figNum); clf;
hold on;
grid on;
axis equal;
for ith_piece = 1:numel(roadSpec)
	inPiece = road.s >= road.segments(ith_piece,1) & road.s <= road.segments(ith_piece,2);
	plot(road.x(inPiece) + 150, road.y(inPiece) - 200, '-', 'LineWidth', 3, 'Color', pieceColors.(roadSpec(ith_piece).type));
end
plot(150, -200, 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'r');
xlim([-300 600]);
xlabel('East [m]');
ylabel('North [m]');
legend({'Straight', 'Spiral', 'Arc'}, 'Location', 'best');
sgtitle(titleString, 'Interpreter', 'none');

% Gao Figure 5-5: curvature, friction, and grade along the road
figure(figNum + 1); clf;
plottedValues = {road.kappa, mu, 100*tan(road.theta)};
plottedNames = {'Curvature [1/m]', 'Friction coefficient', 'Grade [%]'};
for ith_plot = 1:3
	subplot(3,1,ith_plot);
	plot(road.s, plottedValues{ith_plot}, '-', 'LineWidth', 2);
	grid on;
	xlim([0 road.s(end)]);
	ylabel(plottedNames{ith_plot});
end
xlabel('Station [m]');
sgtitle('TEST case: Gao Figure 5-5, curvature, friction, and grade', 'Interpreter', 'none');

% Gao Figure 5-6: the speed plan, and the friction it uses
figure(figNum + 2); clf;
subplot(2,1,1);
hold on;
grid on;
plot(road.s, speedProfileData.U_corner, '-', 'LineWidth', 6, 'Color', [0.85 0.70 0.10], 'DisplayName', 'Limit of the curves');
plot(road.s, speedProfileData.U_forward, '-', 'LineWidth', 4, 'Color', [0.20 0.80 0.20], 'DisplayName', 'Forward pass');
plot(road.s, speedProfileData.U_backward, '-', 'LineWidth', 3, 'Color', [0.95 0.15 0.85], 'DisplayName', 'Backward pass');
plot(road.s, Ux_desired, '-', 'LineWidth', 1.5, 'Color', [0 0 1], 'DisplayName', 'Plan');
xlim([0 road.s(end)]);
ylim([0 55]);
ylabel('Speed [m/s]');
legend('Location', 'south', 'NumColumns', 2);
subplot(2,1,2);
hold on;
grid on;
plot(road.s, frictionLimit, '-', 'LineWidth', 3, 'Color', [0.6 0.6 0.6], 'DisplayName', 'Limit');
plot(middleOf(road.s), frictionUsed, '-', 'LineWidth', 1.5, 'Color', [0.9 0.1 0.1], 'DisplayName', 'Used by the plan');
xlim([0 road.s(end)]);
ylim([0 9]);
xlabel('Station [m]');
ylabel('Friction [m/s^2]');
legend('Location', 'best');
sgtitle('TEST case: Gao Figure 5-6, speed plan and friction', 'Interpreter', 'none');

% Variable types and sizes
assert(isnumeric(Ux_desired));
assert(isstruct(speedProfileData));
assert(isequal(size(Ux_desired), size(road.s)));

% The road closes on itself: one full turn, back at the start
assert(abs(road.psi(end) - 2*pi) < 1e-3);
assert(hypot(road.x(end) - road.x(1), road.y(end) - road.y(1)) < 0.1);

% The plan starts and ends at 50 m/s, and is never above the posted speed
% or the speed that the curves allow
assert(abs(Ux_desired(1) - 50) < 1e-9);
assert(abs(Ux_desired(end) - 50) < 1e-9);
assert(all(Ux_desired <= plannerSettings.U_posted + 1e-9));
assert(all(Ux_desired <= cornerSpeed + 1e-9));

% The plan never uses more friction than it may. The 0.1% covers the steps
% of 1 m, in which the slope is a mean value
assert(all(frictionUsed <= 1.001*middleOf(frictionLimit)));

% The friction drops at the start of the first patch and of the third. The
% plan brakes all through the 50 m before each. At the other two the
% friction rises, so there is nothing to brake for
frictionDrops = road.s(find(diff(mu) < 0) + 1);
assert(numel(frictionDrops) == 2);
for ith_drop = 1:2
	before = road.s >= frictionDrops(ith_drop) - 50 & road.s <= frictionDrops(ith_drop);
	assert(all(diff(Ux_desired(before)) < 0));
end

% The slowest place is the second turn, on the patch with friction 0.15,
% at the speed worked out by hand: sqrt(lambda * mu * g * radius)
slowestByHand = sqrt(0.95*0.15*9.81*turnRadius);
assert(abs(min(Ux_desired) - slowestByHand) < 1e-3);

% Make sure plots opened up
for ith_figure = figNum:(figNum + 2)
	assert(isscalar(findall(groot, 'Type', 'figure', 'Number', ith_figure)));
end

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

close all;
fprintf(1, 'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE

figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (-1));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

[UxdFast, ~] = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, ([]));
assert(isnumeric(UxdFast));
assert(isequal(size(UxdFast), size(road.s)));

figHandles = get(groot, 'Children');
assert(~any(figHandles == figNum));


%% Basic fast mode - NO FIGURE, FAST MODE

figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (-1));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

[UxdFast2, ~] = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (-1));
assert(isnumeric(UxdFast2));
assert(isequal(size(UxdFast2), size(road.s)));

figHandles = get(groot, 'Children');
assert(~any(figHandles == figNum));


%% Compare speeds of normal mode vs fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

clear roadSpec
roadSpec(1).type   = 'straight';
roadSpec(1).length = 200;
roadSpec(1).grade  = [];

roadSpec(2).type   = 'arc';
roadSpec(2).radius = 200;
roadSpec(2).angle  = +pi/2;

roadSpec(3).type   = 'straight';
roadSpec(3).length = 200;

clear frictionSpec
frictionSpec(1).mu_default = 0.9;
frictionSpec(1).s_start    = 350;
frictionSpec(1).s_end      = 450;
frictionSpec(1).mu         = 0.4;

ds = 1;

% Build the sample road
[road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (-1));

clear plannerSettings
plannerSettings.U_posted   = 32.0;
plannerSettings.U_initial  = 32.0;
plannerSettings.U_terminal = 32.0;
plannerSettings.lambda     = 0.9;
plannerSettings.g          = 9.81;

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations

    % Call the function
     [~, ~] = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, ([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;

for ith_test = 1:Niterations

    % Call the function
    [UxdFast, ~] = fcn_VD_computeSpeedProfile(road, mu, plannerSettings, (-1));

end
fast_method = toc;

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')

% Assertions
assert(isnumeric(UxdFast));
assert(isequal(size(UxdFast), size(road.s)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% BUG

%% Fail conditions
if 1 == 0
    %% Fails because mu length doesn't match road.s

    figNum = 90001;
    fprintf(1,'Figure: %.0f:Bug case\n',figNum);
    figure(figNum); close(figNum);

    clear roadSpec
    roadSpec(1).type   = 'straight';
    roadSpec(1).length = 200;
    roadSpec(1).grade  = [];

    roadSpec(2).type   = 'arc';
    roadSpec(2).radius = 200;
    roadSpec(2).angle  = +pi/2;

    roadSpec(3).type   = 'straight';
    roadSpec(3).length = 200;

    clear frictionSpec
    frictionSpec(1).mu_default = 0.9;
    frictionSpec(1).s_start    = 350;
    frictionSpec(1).s_end      = 450;
    frictionSpec(1).mu         = 0.4;

    ds = 1;

    % Build the sample road
    [road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (-1));

    clear plannerSettings
    plannerSettings.U_posted = 32.0;
    plannerSettings.U_initial = 32.0;
    plannerSettings.U_terminal = 32.0;
    plannerSettings.lambda = 0.9;
    plannerSettings.g = 9.81;

    [~, ~] = fcn_VD_computeSpeedProfile(road, mu(1:end-5), plannerSettings, (figNum));

    % Make sure plot did NOT open up
    figHandles = get(groot, 'Children');
    assert(~any(figHandles==figNum));

    %% Fails because plannerSettings is missing required fields

    figNum = 90002;
    fprintf(1,'Figure: %.0f:Bug case\n',figNum);
    figure(figNum); close(figNum);

    clear roadSpec
    roadSpec(1).type   = 'straight';
    roadSpec(1).length = 200;
    roadSpec(1).grade  = [];

    roadSpec(2).type   = 'arc';
    roadSpec(2).radius = 200;
    roadSpec(2).angle  = +pi/2;

    roadSpec(3).type   = 'straight';
    roadSpec(3).length = 200;

    clear frictionSpec
    frictionSpec(1).mu_default = 0.9;
    frictionSpec(1).s_start    = 350;
    frictionSpec(1).s_end      = 450;
    frictionSpec(1).mu         = 0.4;

    ds = 1;

    % Build the sample road
    [road, mu] = fcn_VD_buildSampleRoad(roadSpec, frictionSpec, ds, (-1));

    badSettings = struct('U_posted', 32);
    [~, ~] = fcn_VD_computeSpeedProfile(road, mu, badSettings, []);

    % Make sure plot did NOT open up
    figHandles = get(groot, 'Children');
    assert(~any(figHandles==figNum));
end


%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (no local helper functions in this script)