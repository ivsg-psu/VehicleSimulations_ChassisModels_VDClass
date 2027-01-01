% script_test_fcn_VD_tireBrush.m
% tests fcn_VD_tireBrush.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireBrush
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrush
%   % * First write (card #2, D205 (c))
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrush
%   % * Section titles and header as in the IVSG template; same code (W189)

% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrush
%   % * TEST 20001: the vehicle models' moment is compared with no wheel slip
%   % * Added TEST 20003 (a sum over the bristles) and TEST 20004 (friction
%   %   that falls with sliding speed, Svendenius 2003, eq. 4.14)
%   % * TEST 20004: the static friction kept between calls (W143)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireBrush
%   % * Calls the shared brush-tire functions (W171)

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
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: three tires: cornering, cornering while braking, sliding
figNum = 10001;
titleString = sprintf('DEMO case: brush tire, three tires');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs: [slip angle (rad), slip ratio] for each tire; the cornering
% stiffness [N/rad]; the longitudinal stiffness [N]; the friction; the
% normal force on each tire [N]; the contact patch length [m]; the figure
tireForces = fcn_VD_tireBrush([0.05 0; 0.05 -0.1; 0.3 0], 41680, 93579, 0.75, [4086; 4086; 4086], ...
	PatchLengths=0.18, FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(tireForces) && isequal(size(tireForces), [3 3]));

% Check variable values: braking takes cornering force away; the third
% tire slides fully, at mu Fz, with no aligning moment
assert(abs(tireForces(2,2)) < abs(tireForces(1,2)) && tireForces(2,1) < 0);
assert(abs(tireForces(3,2) + 0.75*4086) < 1E-6 && tireForces(3,3) == 0);
assert(tireForces(1,2) < 0 && tireForces(1,3) > 0);   % ISO signs

% Make sure plot opened up
assert(~isempty(findall(groot,'Type','figure','Number',figNum)));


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

%% TEST case: the very numbers of the vehicle models' brush code
figNum = 20001;
titleString = sprintf('TEST case: against fcn_VD_tireBrushForces and fcn_VD_tireBrushAligningMoments');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slips = [0.02 0.01; -0.04 -0.05; 0.1 0.2; -0.2 0];
loads = [4000; 3500; 3000; 2500];
mu = [0.75; 0.6; 0.75; 0.9];
Ca = [41000; 40000; 38000; 36000];
Cx = [90000; 85000; 80000; 75000];
tireForces = fcn_VD_tireBrush(slips, Ca, Cx, mu, loads, PatchLengths=0.18);
for ith_pair = [1 3]
	rows = [ith_pair; ith_pair + 1];
	direct = fcn_VD_tireBrushForces(slips(rows,1), slips(rows,2), loads(rows), mu(rows), struct('Ca', Ca(rows), 'Cx', Cx(rows)));
	assert(max(abs(tireForces(rows,1:2) - direct), [], 'all') < 1E-9);
end
% The moment: the vehicle models' code knows the slip angle alone, so the
% two agree when there is no wheel slip
noWheelSlip = fcn_VD_tireBrush([slips(:,1) zeros(4,1)], Ca, Cx, mu, loads, PatchLengths=0.18);
directMoment = fcn_VD_tireBrushAligningMoments(slips(:,1), loads, mu, ...
	struct('Ca', Ca, 'contact_patch_length', 0.18*ones(4,1), 'friction_ratio', 1));
assert(max(abs(noWheelSlip(:,3) - directMoment)) < 1E-9);

%% TEST case: any number of tires; a tire in the air; no patch length, no moment
figNum = 20002;
titleString = sprintf('TEST case: 1, 3 and 5 tires; Fz = 0; Mz off');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

oneTire = fcn_VD_tireBrush([0.05 0], 41680, 93579, 0.75, 4086, PatchLengths=0.18);
fiveTires = fcn_VD_tireBrush(repmat([0.05 0], 5, 1), 41680, 93579, 0.75, 4086*ones(5,1), PatchLengths=0.18);
assert(max(abs(fiveTires - oneTire), [], 'all') < 1E-9);
inAir = fcn_VD_tireBrush([0.05 0; 0.05 0; 0.05 0], 41680, 93579, 0.75, [4086; 0; -10], PatchLengths=0.18);
assert(all(inAir(2:3,:) == 0, 'all') && all(isfinite(inAir(:))));
noMoment = fcn_VD_tireBrush([0.05 0], 41680, 93579, 0.75, 4086);
assert(noMoment(3) == 0 && noMoment(2) == oneTire(2));
% Zero slip gives zero force
assert(all(fcn_VD_tireBrush([0 0], 41680, 93579, 0.75, 4086, PatchLengths=0.18) == 0));

%% TEST case: against a sum over the bristles, with both slips
figNum = 20003;
titleString = sprintf('TEST case: Fx, Fy and Mz against a sum over the bristles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The brush model itself, added up bristle by bristle (Svendenius 2003,
% Section 3.2): each bristle, x ahead of the patch center, deflects by the
% slip times its distance from the front edge, until its force reaches the
% friction times the pressure there (a parabola); behind that it slides
load4 = 4086; Ca = 8*load4; Cx = 22.9*load4; mu = 0.75; halfLength = 0.09;
numberOfBristles = 100000;
x = halfLength - 2*halfLength*((1:numberOfBristles)' - 0.5)/numberOfBristles;
frictionPerLength = mu*load4*3/(4*halfLength)*(1 - (x/halfLength).^2);
for slipAngle = [0.02 0.07 0.2 -0.3]
	for slipRatio = [-0.5 -0.1 -0.02 0 0.05 0.3]
		tireForces = fcn_VD_tireBrush([slipAngle slipRatio], Ca, Cx, mu, load4, PatchLengths=2*halfLength);
		sigmaX = slipRatio/(1 + slipRatio);
		sigmaY = tan(slipAngle)/(1 + slipRatio);
		bristleX =  Cx/(2*halfLength^2)*sigmaX*(halfLength - x);
		bristleY = -Ca/(2*halfLength^2)*sigmaY*(halfLength - x);
		sliding = cumsum(hypot(bristleX, bristleY) > frictionPerLength) > 0;   % once sliding, it slides to the rear
		bristleX(sliding) =  frictionPerLength(sliding)*sigmaX/hypot(sigmaX, sigmaY);
		bristleY(sliding) = -frictionPerLength(sliding)*sigmaY/hypot(sigmaX, sigmaY);
		summed = [sum(bristleX) sum(bristleY) sum(x.*bristleY)]*2*halfLength/numberOfBristles;
		assert(max(abs(tireForces - summed)./(load4*[1 1 2*halfLength])) < 1E-5, ...
			'Brush and bristle sum differ at slip angle %.2f, slip ratio %.2f', slipAngle, slipRatio);
	end
end

%% TEST case: friction that falls with the sliding speed (PeakOverSliding)
figNum = 20004;
titleString = sprintf('TEST case: the braking peak is PeakOverSliding x mu Fz, then the force falls to mu Fz');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

brakingSlips = (0:-0.0005:-0.99)';
oneEach = ones(size(brakingSlips));
for peakOverSliding = [1.05 1.15 1.3]
	for frictionHere = [0.4 0.75 1]
		tireForces = fcn_VD_tireBrush([0*oneEach brakingSlips], Ca, Cx, frictionHere, load4*oneEach, PeakOverSliding=peakOverSliding);
		braking = -tireForces(:,1)/(frictionHere*load4);
		assert(abs(max(braking) - peakOverSliding) < 1E-3);
		assert(braking(end) > 1 && braking(end) < 1 + 0.15*(peakOverSliding - 1) + 0.005);   % nearly all of the fall is done
		% No sudden drop past the peak (Q321): a constant static friction
		% lost most of its peak within a few percent of slip
		[~, peakIndex] = max(braking);
		fivePercentLater = braking(peakIndex + round(0.05/0.0005));
		assert(fivePercentLater > 1 + 0.6*(peakOverSliding - 1));
	end
end
% The solved static friction is kept between calls (W143): a repeated call,
% and calls for other tires in between, must not change a tire's forces
clear fcn_VD_tireBrushStaticRatio   % forget the kept answers (this function only)
firstForces = fcn_VD_tireBrush([0.1 -0.1], Ca, Cx, mu, load4, PeakOverSliding=1.15);
otherLoad = fcn_VD_tireBrush([0.1 -0.1], Ca, Cx, mu, 0.5*load4, PeakOverSliding=1.15);
otherPeak = fcn_VD_tireBrush([0.1 -0.1], Ca, Cx, mu, load4, PeakOverSliding=1.3);
assert(isequal(firstForces, fcn_VD_tireBrush([0.1 -0.1], Ca, Cx, mu, load4, PeakOverSliding=1.15)));
assert(~isequal(firstForces, otherLoad) && ~isequal(firstForces, otherPeak));
clear fcn_VD_tireBrushStaticRatio
assert(isequal(otherPeak, fcn_VD_tireBrush([0.1 -0.1], Ca, Cx, mu, load4, PeakOverSliding=1.3)));

% PeakOverSliding of 1 is one constant friction
assert(isequal(fcn_VD_tireBrush([0.05 -0.1], Ca, Cx, mu, load4, PeakOverSliding=1), fcn_VD_tireBrush([0.05 -0.1], Ca, Cx, mu, load4)));


%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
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

forcesSlow = fcn_VD_tireBrush([0.05 0; 0.05 -0.1], 41680, 93579, 0.75, [4086; 4086], PatchLengths=0.18, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

forcesFast = fcn_VD_tireBrush([0.05 0; 0.05 -0.1], 41680, 93579, 0.75, [4086; 4086], PatchLengths=0.18, FigNum=-1);
assert(isequal(forcesFast, forcesSlow));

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
	fcn_VD_tireBrush([0.05 0; 0.05 -0.1], 41680, 93579, 0.75, [4086; 4086], PatchLengths=0.18, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireBrush([0.05 0; 0.05 -0.1], 41680, 93579, 0.75, [4086; 4086], PatchLengths=0.18, FigNum=-1);
end
fastTime = toc;
fprintf(1,'   Slow mode %.5f s per call, fast mode %.5f s per call\n', slowTime/Niterations, fastTime/Niterations);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
	%% A locked wheel's slip ratio of -1
	fcn_VD_tireBrush([0.05 -1], 41680, 93579, 0.75, 4086);

	%% Loads for the wrong number of tires
	fcn_VD_tireBrush([0.05 0; 0.05 0], 41680, 93579, 0.75, 4086);

	%% A cornering stiffness of zero
	fcn_VD_tireBrush([0.05 0], 0, 93579, 0.75, 4086);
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
