% script_test_fcn_VD_tireDugoff.m
% tests fcn_VD_tireDugoff.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireDugoff
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDugoff
%   % * First write (W079). Each section makes its own inputs, so it
%   %   passes when run alone. The Prius's front tire: Ca 41,680 N/rad,
%   %   Cx 93,700 N per unit slip, 4086 N of load (README, "Tires and
%   %   wheels"), dry road mu 0.75.
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDugoff
%   % * TEST case 20006: options FrictionSliding and PneumaticTrail
%   %   (D201 (c), D203)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDugoff
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDugoff
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireDugoff
%   % * Calls the shared wheel and brush-tire functions in place of the
%   %   st5dof and dt7dof twins (W017)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (add items here)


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
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: pure cornering of the Prius's front tire on a dry road
figNum = 10001;
titleString = sprintf('DEMO case: pure cornering, Prius front tire, dry road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

slipAngles = (-0.3:0.005:0.3)';   % rad
% slip ratio 0 (rolling freely); Ca in N/rad; Cx in N per unit slip;
% friction 0.75 (dry); normal force in N
[X, Y] = fcn_VD_tireDugoff(slipAngles, 0, 41680, 93700, 0.75, 4086, FigNum=figNum);

% Check variable types and sizes
assert(isequal(size(X), size(slipAngles)) && isequal(size(Y), size(slipAngles)));

% Check variable values: no longitudinal force when rolling freely; the
% lateral force has the sign of the slip angle and stays below mu Fz
assert(all(X == 0));
assert(all(sign(Y(slipAngles > 0)) == 1) && all(sign(Y(slipAngles < 0)) == -1));
assert(max(abs(Y)) <= 0.75*4086);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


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
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the slopes at zero slip are the linear tire's
figNum = 20001;
titleString = sprintf('TEST case: slope Ca across, Cx along, at zero slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

tinySlip = 1E-6;
[~, Ytiny] = fcn_VD_tireDugoff(tinySlip, 0, 41680, 93700, 0.75, 4086);
[Xtiny, ~] = fcn_VD_tireDugoff(0, tinySlip, 41680, 93700, 0.75, 4086);
assert(abs(Ytiny/tinySlip - 41680)/41680 < 1E-4);
assert(abs(Xtiny/tinySlip - 93700)/93700 < 1E-4);
% Below half the friction limit the force is exactly linear (lambda >= 1)
smallAngle = 0.01;
[~, Ysmall] = fcn_VD_tireDugoff(smallAngle, 0, 41680, 93700, 0.75, 4086);
assert(abs(Ysmall - 41680*tan(smallAngle)) < 1E-9);

%% TEST case: never outside the friction circle, with combined slip
figNum = 20002;
titleString = sprintf('TEST case: combined slip stays inside mu Fz');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[angleGrid, ratioGrid] = meshgrid(linspace(-1.2, 1.2, 41), linspace(-0.9, 0.9, 41));
[Xgrid, Ygrid] = fcn_VD_tireDugoff(angleGrid(:), ratioGrid(:), 41680, 93700, 0.75, 4086);
assert(max(hypot(Xgrid, Ygrid)) <= 0.75*4086*(1 + 1E-12));
% Braking while turning takes away cornering force
[~, Yalone] = fcn_VD_tireDugoff(0.05, 0, 41680, 93700, 0.75, 4086);
[~, Ybraking] = fcn_VD_tireDugoff(0.05, -0.1, 41680, 93700, 0.75, 4086);
assert(abs(Ybraking) < abs(Yalone));

%% TEST case: it levels off at the friction limit
figNum = 20003;
titleString = sprintf('TEST case: approaches mu Fz at large slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[~, Ylarge] = fcn_VD_tireDugoff([0.6; 1.0; 1.4], 0, 41680, 93700, 0.75, 4086);
fractionOfLimit = Ylarge/(0.75*4086);
fprintf(1,'   at 0.6, 1.0, 1.4 rad: %.3f, %.3f, %.3f of mu Fz\n', fractionOfLimit);
assert(all(diff(fractionOfLimit) > 0));          % still rising, slowly
assert(fractionOfLimit(1) > 0.95 && fractionOfLimit(end) < 1);
% On a wet road (half the friction) the limit halves
[~, YlargeWet] = fcn_VD_tireDugoff(1.4, 0, 41680, 93700, 0.375, 4086);
assert(YlargeWet < 0.375*4086 && YlargeWet > 0.98*0.375*4086);

%% TEST case: matched to the brush tire at small slip and near the peak
figNum = 20004;
titleString = sprintf('TEST case: Dugoff against the brush tire (fcn_VD_tireBrushForces)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The brush tire of st5dof, front axle (both wheels lumped: twice the
% stiffness and twice the load of one wheel, README "Tires and wheels")
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
brushVehicle = fcn_VD_brushModelParameters(vehicleParameters);
axleCa = brushVehicle.Ca(1);
axleCx = brushVehicle.Cx(1);
axleLoad = 9.81*brushVehicle.m*brushVehicle.b/brushVehicle.L;
mu = 0.75;
% The brush force is the linear force times (1 - Psi + Psi^2/3), with
% Psi = Ca tan(alpha)/(3 mu Fz), so it leaves the line at once (2.2% below
% it at 0.005 rad here), while Dugoff stays exactly on the line up to half
% the friction limit: they share the SLOPE at zero slip (checked at
% 0.0005 rad, Psi about 0.2%) and the LIMIT mu Fz, not the shape between
testAngles = [0.0002 0.0005 0.6];
brushLateral = zeros(size(testAngles));
for ith_angle = 1:numel(testAngles)
	brushForce = fcn_VD_tireBrushForces([testAngles(ith_angle); 0], [0; 0], [axleLoad; axleLoad], [mu; mu], brushVehicle);
	brushLateral(ith_angle) = -brushForce(1,2);   % ISO sign: Fy = -Y
end
[~, dugoffLateral] = fcn_VD_tireDugoff(testAngles', 0, axleCa, axleCx, mu, axleLoad);
relativeGap = abs(dugoffLateral' - brushLateral)./brushLateral;
fprintf(1,'   Dugoff against brush at %.4f, %.4f, %.1f rad: %.2f%%, %.2f%%, %.2f%% apart\n', testAngles, 100*relativeGap);
assert(all(relativeGap(1:2) < 0.005));   % the same slope at zero slip
assert(relativeGap(3) < 0.04);           % both near mu Fz at large slip (3.4 percent at 8 per rad, D209)
assert(abs(brushLateral(3) - mu*axleLoad) < 1E-6*axleLoad);   % the brush tire has fully slid

%% TEST case: odd in the slip angle; one slip ratio for every angle
figNum = 20005;
titleString = sprintf('TEST case: symmetry, and a single slip ratio');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

anglesHere = (-0.4:0.05:0.4)';
[~, Ypositive] = fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.75, 4086);
[~, Ynegative] = fcn_VD_tireDugoff(-anglesHere, 0, 41680, 93700, 0.75, 4086);
assert(max(abs(Ypositive + Ynegative)) < 1E-9);
[Xscalar, Yscalar] = fcn_VD_tireDugoff(anglesHere, -0.05, 41680, 93700, 0.75, 4086);
[Xvector, Yvector] = fcn_VD_tireDugoff(anglesHere, -0.05*ones(size(anglesHere)), 41680, 93700, 0.75, 4086);
assert(isequal(Xscalar, Xvector) && isequal(Yscalar, Yvector));
assert(all(Xscalar < 0));   % braking: X negative

%% TEST case: friction falling with slip, and a moment from a fixed trail (D201 (c), D203)
figNum = 20006;
titleString = sprintf('TEST case: options FrictionSliding and PneumaticTrail');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

anglesHere = (0:0.001:1.2)';
% Off by default: two outputs as before, an empty moment
[Xplain, Yplain, Mplain] = fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.75, 4086);
assert(isempty(Mplain));
% Friction 0.8625 at zero slip, falling to 0.75 at tan(alpha) = 1
[~, Yfalling] = fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.8625, 4086, FrictionSliding=0.75);
assert(abs(Yfalling(2)/0.001 - 41680) < 0.01*41680);            % the same slope at zero
assert(Yfalling(end) < 0.75*4086 && Yfalling(end) > 0.98*0.75*4086);  % at the sliding value beyond S = 1
[peakFalling, peakIndex] = max(Yfalling);
assert(peakIndex < numel(anglesHere) && peakFalling > Yfalling(end)); % now it has a peak
fprintf(1,'   falling friction: peak %.3f of Fz at %.3f rad, %.3f of Fz at 1.2 rad\n', ...
	peakFalling/4086, anglesHere(peakIndex), Yfalling(end)/4086);
% With FrictionSliding equal to the friction, nothing changes
[~, Ysame] = fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.75, 4086, FrictionSliding=0.75);
assert(max(abs(Ysame - Yplain)) < 1E-9);
% The moment: a fixed trail times Y everywhere (it never returns to zero, D203)
[~, Ymoment, Mmoment] = fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.75, 4086, PneumaticTrail=0.03);
assert(max(abs(Mmoment - 0.03*Ymoment)) < 1E-12);
assert(all(Mmoment(anglesHere > 0) > 0));
assert(isequal(Xplain, fcn_VD_tireDugoff(anglesHere, 0, 41680, 93700, 0.75, 4086)));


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
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

[Xslow, Yslow] = fcn_VD_tireDugoff((0:0.01:0.3)', -0.02, 41680, 93700, 0.75, 4086, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

[Xfast, Yfast] = fcn_VD_tireDugoff((0:0.01:0.3)', -0.02, 41680, 93700, 0.75, 4086, FigNum=-1);
assert(isequal(Xfast, Xslow) && isequal(Yfast, Yslow));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireDugoff((0:0.01:0.3)', -0.02, 41680, 93700, 0.75, 4086, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireDugoff((0:0.01:0.3)', -0.02, 41680, 93700, 0.75, 4086, FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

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
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

% close all;

%% BUG

%% Fail conditions
if 1==0
	%% A slip angle of 90 degrees or more
	fcn_VD_tireDugoff(pi/2, 0, 41680, 93700, 0.75, 4086);

	%% A locked wheel's slip ratio of -1 (divides by zero)
	fcn_VD_tireDugoff(0.1, -1, 41680, 93700, 0.75, 4086);

	%% A slip-ratio vector of the wrong length
	fcn_VD_tireDugoff([0.1; 0.2], [0; 0; 0], 41680, 93700, 0.75, 4086);

	%% A negative friction coefficient
	fcn_VD_tireDugoff(0.1, 0, 41680, 93700, -0.75, 4086);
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
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% (none)
