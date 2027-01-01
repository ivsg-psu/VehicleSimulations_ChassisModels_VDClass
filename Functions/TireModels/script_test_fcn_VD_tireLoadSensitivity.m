% script_test_fcn_VD_tireLoadSensitivity.m
% tests fcn_VD_tireLoadSensitivity.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireLoadSensitivity
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLoadSensitivity
%   % * First write (card #2, D198, D204)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLoadSensitivity
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLoadSensitivity
%   % * Expected values moved with the cornering coefficients of D209
%   %   (8 front, 11 rear; Q252 A: the whole vehicle)
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireLoadSensitivity
%   % * The DEMO case shows the smooth corner (the new default, D217);
%   %   the sharp-corner cases ask for Form="piecewise"; new TEST case
%   %   20004 for the smooth corner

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

%% DEMO case: the Prius front tire's coefficient at three loads
figNum = 10001;
titleString = sprintf('DEMO case: 8 per rad, flat to about 4087 N, 0.8 of it at 5690 N');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs: the low-load coefficient [1/rad]; the normal force on each tire
% [N]; where the drop starts [N]; the rated load [N]; the fraction left at
% the rated load; the figure
corneringCoefficients = fcn_VD_tireLoadSensitivity(8, [2000; 4087; 5690], 4087, 5690, 0.8, FigNum=figNum);

% Check variable types and sizes
assert(isnumeric(corneringCoefficients) && isequal(size(corneringCoefficients), [3 1]));

% Check variable values: on the line far from the corner; at the corner,
% 0.2 x 0.05 x ln(2) = 0.69% below it (the rounding, D217)
assert(abs(corneringCoefficients(1) - 8) < 1E-8);
assert(abs(corneringCoefficients(2) - 8*(1 - 0.2*0.05*log(2))) < 1E-10);
assert(abs(corneringCoefficients(3) - 6.4) < 1E-8);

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

%% TEST case: straight line between the start and the rated load, extended beyond
figNum = 20001;
titleString = sprintf('TEST case: the line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

c = fcn_VD_tireLoadSensitivity(10, [0; 3000; 4500; 6000; 7500], 3000, 6000, 0.8, Form="piecewise");
assert(max(abs(c - [10; 10; 9; 8; 7])) < 1E-12);
% The stiffness C_alpha = c Fz still rises with load here (degressive)
assert(all(diff(c(2:4).*[3000; 4500; 6000]) > 0));

%% TEST case: one row per tire, with parameters per tire; no drop when the start is past the rated load
figNum = 20002;
titleString = sprintf('TEST case: per-tire parameters');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

c = fcn_VD_tireLoadSensitivity([10.2; 14.2; 10.2], [6033; 6033; 6033], [4086; 2682; 7000], 6033, 0.8, Form="piecewise");
assert(abs(c(1) - 8.16) < 1E-12 && abs(c(2) - 0.8*14.2) < 1E-12 && c(3) == 10.2);

%% TEST case: the same rule as fcn_VD_tireAnchors
figNum = 20003;
titleString = sprintf('TEST case: fcn_VD_tireAnchors gives the same coefficients');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
loads = [1000; 4086; 5000; 5690; 7000];
anchors = fcn_VD_tireAnchors(vehicleParameters, loads, "front");
c = fcn_VD_tireLoadSensitivity(vehicleParameters.TireFrontCorneringCoefficient, loads, anchors(1).StaticLoad, anchors(1).RatedLoad, 0.8);
assert(max(abs(c - [anchors.CorneringCoefficient]')) < 1E-12);

%% TEST case: the smooth corner (D217) is smooth, close to the line, and the same far from the corner
figNum = 20004;
titleString = sprintf('TEST case: the smooth corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

loads = linspace(0, 8000, 8001)';
smoothValues = fcn_VD_tireLoadSensitivity(10, loads, 3000, 6000, 0.8);
sharpValues = fcn_VD_tireLoadSensitivity(10, loads, 3000, 6000, 0.8, Form="piecewise");
% Never above the sharp rule, and at most 0.2 x 0.05 x ln(2) of c0 below it (at the corner)
assert(all(smoothValues <= sharpValues + 1E-12));
assert(max(sharpValues - smoothValues) <= 10*0.2*0.05*log(2) + 1E-12);
% The same as the sharp rule at zero load and at the rated load
assert(abs(smoothValues(1) - 10) < 1E-8 && abs(smoothValues(loads == 6000) - 8) < 1E-8);
% Smooth: the slope changes by less than 1% of the line's slope between neighbors 1 N apart
slopes = diff(smoothValues);
assert(max(abs(diff(slopes))) < 0.01*(10*0.2/3000));
% A larger blend width rounds more
wideValues = fcn_VD_tireLoadSensitivity(10, 3000, 3000, 6000, 0.8, BlendWidthFraction=0.2);
assert(abs(wideValues - 10*(1 - 0.2*0.2*log(2))) < 1E-10);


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

cSlow = fcn_VD_tireLoadSensitivity(10.2, [2000; 4086; 6033], 4086, 6033, 0.8, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

cFast = fcn_VD_tireLoadSensitivity(10.2, [2000; 4086; 6033], 4086, 6033, 0.8, FigNum=-1);
assert(isequal(cFast, cSlow));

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
	fcn_VD_tireLoadSensitivity(10.2, [2000; 4086; 6033], 4086, 6033, 0.8, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_tireLoadSensitivity(10.2, [2000; 4086; 6033], 4086, 6033, 0.8, FigNum=-1);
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
	%% A negative load
	fcn_VD_tireLoadSensitivity(10.2, -1, 4086, 6033, 0.8);

	%% A coefficient per tire, but the wrong number
	fcn_VD_tireLoadSensitivity([10.2; 14.2], [1000; 2000; 3000], 4086, 6033, 0.8);

	%% A rated load of zero
	fcn_VD_tireLoadSensitivity(10.2, 1000, 4086, 0, 0.8);

	%% An unknown form
	fcn_VD_tireLoadSensitivity(10.2, 1000, 4086, 6033, 0.8, Form="cubic");

	%% A blend width of zero
	fcn_VD_tireLoadSensitivity(10.2, 1000, 4086, 6033, 0.8, BlendWidthFraction=0);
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
