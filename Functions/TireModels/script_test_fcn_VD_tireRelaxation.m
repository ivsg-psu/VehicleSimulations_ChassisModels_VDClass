% script_test_fcn_VD_tireRelaxation.m
% tests fcn_VD_tireRelaxation.m
%
% Run from the repo root (TEST case 20005 loads Data/...).

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireRelaxation
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireRelaxation
%   % * First write (card #2, D202)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireRelaxation
%   % * "Lag" only for a pure delay: actuators and tires have
%   %   dynamics (L038, W148); words only
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireRelaxation
%   % * Section titles and header as in the IVSG template; same code (W189)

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

%% DEMO case: a step in the lateral force at 20 m/s, relaxation length 0.5 m
figNum = 10001;
titleString = sprintf('DEMO case: step, 20 m/s, sigma 0.5 m');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timeValues = (0:0.0005:0.2)';
steadyForces = 3000*(timeValues >= 0.05);
% Inputs: the times [s]; the tire model's steady force at each time [N];
% the relaxation length [m]; the rolling speed [m/s]; the figure
laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(laggedForces) && isequal(size(laggedForces), size(steadyForces)));

% Check variable values: 63% of the way after one relaxation length of
% rolling (0.5 m at 20 m/s = 0.025 s after the step)
[~, oneLengthIndex] = min(abs(timeValues - (0.05 + 0.025)));
fprintf(1,'   after 0.5 m of rolling: %.3f of the step\n', laggedForces(oneLengthIndex)/3000);
assert(abs(laggedForces(oneLengthIndex)/3000 - (1 - exp(-1))) < 0.02);
assert(all(laggedForces(timeValues < 0.05) == 0));
% 0.15 s after the step is 6 relaxation lengths: 3000 exp(-6) = 7.4 N short
assert(abs((3000 - laggedForces(end)) - 3000*exp(-6)) < 0.5);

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

%% TEST case: exact against the analytic answer, from an initial force, any step size
figNum = 20001;
titleString = sprintf('TEST case: decay from an initial force matches exp(-s/sigma)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Steady force 0, starting at 1000 N: F = 1000 exp(-V t/sigma), exactly
for timeStep = [0.0001 0.01 0.1]
	timeValues = (0:timeStep:0.5)';
	laggedForces = fcn_VD_tireRelaxation(timeValues, zeros(size(timeValues)), 0.4, 15, InitialForce=1000);
	assert(max(abs(laggedForces - 1000*exp(-15*timeValues/0.4))) < 1E-9);
end

%% TEST case: a ramp: in steady state the force trails by sigma/V seconds
figNum = 20002;
titleString = sprintf('TEST case: a ramp in the steady force');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timeValues = (0:0.001:1)';
rate = 5000;                         % N/s
steadyForces = rate*timeValues;
laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 10);
% After a few time constants (0.05 s), the force trails by rate x sigma/V = 250 N
assert(abs((steadyForces(end) - laggedForces(end)) - rate*0.5/10) < 1E-6);

%% TEST case: a wheel that does not roll keeps its force; the sign of V does not matter
figNum = 20003;
titleString = sprintf('TEST case: zero speed, negative speed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timeValues = (0:0.01:1)';
steadyForces = 2000*ones(size(timeValues));
laggedStopped = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 0, InitialForce=500);
assert(all(laggedStopped == 500));
laggedForward = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 8, InitialForce=500);
laggedBackward = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, -8, InitialForce=500);
assert(isequal(laggedForward, laggedBackward));

%% TEST case: a relaxation length and speed that change with time; several channels
figNum = 20004;
titleString = sprintf('TEST case: varying sigma and V, two columns');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timeValues = (0:0.001:0.5)';
relaxationLength = 0.3 + 0.4*timeValues;          % a load that grows
rollingSpeed = 10 + 20*timeValues;
steadyForces = [1000*(timeValues >= 0.1), -500*(timeValues >= 0.2)];
laggedForces = fcn_VD_tireRelaxation(timeValues, steadyForces, relaxationLength, rollingSpeed);
assert(isequal(size(laggedForces), [numel(timeValues) 2]));
% The columns are independent: the same as one at a time
assert(max(abs(laggedForces(:,2) - fcn_VD_tireRelaxation(timeValues, steadyForces(:,2), relaxationLength, rollingSpeed))) < 1E-12);
% Against a fine numerical solution of dF/dt = (V/sigma)(F_ss - F)
fineTimes = (0:1E-6:0.5)';
fineSteady = 1000*(fineTimes >= 0.1);
fineRate = (10 + 20*fineTimes)./(0.3 + 0.4*fineTimes);
fineForce = zeros(size(fineTimes));
for ith_time = 1:numel(fineTimes) - 1
	fineForce(ith_time + 1) = fineForce(ith_time) + 1E-6*fineRate(ith_time)*(fineSteady(ith_time) - fineForce(ith_time));
end
assert(abs(laggedForces(end,1) - fineForce(end)) < 1);
[~, index015] = min(abs(timeValues - 0.15));
[~, fineIndex015] = min(abs(fineTimes - 0.15));
fprintf(1,'   at 0.15 s: %.1f N here, %.1f N from the fine solution\n', laggedForces(index015,1), fineForce(fineIndex015));
assert(abs(laggedForces(index015,1) - fineForce(fineIndex015)) < 0.02*1000);

%% TEST case: on a tire model's output: a slip-angle step through the simple Magic Formula
figNum = 20005;
titleString = sprintf('TEST case: relaxation on fcn_VD_tireFromAnchors output');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
anchor = fcn_VD_tireAnchors(vehicleParameters, 4086, "front");
timeValues = (0:0.001:0.3)';
slipAngles = 0.05*(timeValues >= 0.05);
curves = fcn_VD_tireFromAnchors(anchor, "mfSimple", slipAngles, 0);
laggedForces = fcn_VD_tireRelaxation(timeValues, [curves.Fy curves.Mz], 0.5, 20);
% Lateral force and moment relax together, and end at the steady values
assert(abs(laggedForces(end,1) - curves.Fy(end)) < 1E-3*abs(curves.Fy(end)));
assert(abs(laggedForces(end,2) - curves.Mz(end)) < 1E-3*abs(curves.Mz(end)));
assert(all(abs(laggedForces(:,1)) <= abs(curves.Fy(end)) + 1E-9));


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

timeValues = (0:0.001:0.2)';
steadyForces = 3000*(timeValues >= 0.05);

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty FigNum\n',figNum);
figure(figNum); close(figNum);

laggedSlow = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

laggedFast = fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=-1);
assert(isequal(laggedFast, laggedSlow));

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
	fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireRelaxation(timeValues, steadyForces, 0.5, 20, FigNum=-1);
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
	%% Times not increasing
	fcn_VD_tireRelaxation([0; 0.1; 0.1], [0; 1; 2], 0.5, 20);

	%% A relaxation length of zero
	fcn_VD_tireRelaxation((0:0.1:1)', zeros(11,1), 0, 20);

	%% Forces with the wrong number of rows
	fcn_VD_tireRelaxation((0:0.1:1)', zeros(5,1), 0.5, 20);

	%% An initial force with the wrong number of columns
	fcn_VD_tireRelaxation((0:0.1:1)', zeros(11,2), 0.5, 20, InitialForce=[1 2 3]);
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
