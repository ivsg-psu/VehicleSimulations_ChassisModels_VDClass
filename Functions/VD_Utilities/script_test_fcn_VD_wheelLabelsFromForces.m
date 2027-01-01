% script_test_fcn_VD_wheelLabelsFromForces.m
% tests fcn_VD_wheelLabelsFromForces.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_wheelLabelsFromForces
%
% 2026_12_19 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelLabelsFromForces
%   % * First write (W018, D219)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelLabelsFromForces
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

%% DEMO case: four wheels in the order [FL; FR; RL; RR], named from their forces
figNum = 10001;
titleString = sprintf('DEMO case: name the wheels of a model from braking and steering each one');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Inputs: the net [F_lateral F_longitudinal moment] on the body when only
% that wheel is braked (one row per wheel of the model), then when only
% that wheel is steered a little to the left
brakeForces = [0 -1267 964; 0 -1267 -964; 0 -1384 1053; 0 -1384 -1053];
steerForces = [315 0.3 337; 315 0.3 338; 281 1.6 -459; 281 1.6 -457];
[wheelLabels, signatures, isConsistent] = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces);

% Check variable types and sizes
assert(isstring(wheelLabels) && isequal(size(wheelLabels), [4 1]));
assert(isstring(signatures) && isequal(size(signatures), [4 1]));
assert(islogical(isConsistent) && isscalar(isConsistent));

% Check variable values: Sean's table (D219)
assert(isequal(wheelLabels, ["FL"; "FR"; "RL"; "RR"]));
assert(signatures(1) == "B(0,-,+) S(+,0,+)" && signatures(4) == "B(0,-,-) S(+,0,-)");
assert(isConsistent);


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

%% TEST case: the C5 order, and a wrong-wheel bug
figNum = 20001;
titleString = sprintf('TEST case: README C5 order; two wheels swapped');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The same forces in README C5's order FL RL RR FR
c5 = [1 3 4 2];
wheelLabels = fcn_VD_wheelLabelsFromForces(brakeForces(c5,:), steerForces(c5,:));
assert(isequal(wheelLabels, ["FL"; "RL"; "RR"; "FR"]));
% A model that puts the rear-left torque on the rear-right wheel: two
% slots get swapped names, and the labels show where
swapped = [1 2 4 3];
wheelLabels = fcn_VD_wheelLabelsFromForces(brakeForces(swapped,:), steerForces(swapped,:));
assert(isequal(wheelLabels, ["FL"; "FR"; "RR"; "RL"]));

%% TEST case: braking only gives the side; signs that fit no wheel give "?"
figNum = 20002;
titleString = sprintf('TEST case: no steering; impossible signs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[wheelLabels, signatures, isConsistent] = fcn_VD_wheelLabelsFromForces(brakeForces, nan(4,3));
assert(isequal(wheelLabels, ["left"; "right"; "left"; "right"]) && isConsistent);
assert(signatures(2) == "B(0,-,-)");
% A brake that pushes the car forward fits no wheel
[wheelLabels, ~, isConsistent] = fcn_VD_wheelLabelsFromForces([0 1 1; brakeForces(2:4,:)], steerForces);
assert(wheelLabels(1) == "?" && ~isConsistent);
% Two slots with the same name are not consistent
[~, ~, isConsistent] = fcn_VD_wheelLabelsFromForces(brakeForces([1 1 3 4],:), steerForces([1 1 3 4],:));
assert(~isConsistent);

%% TEST case: what counts as zero
figNum = 20003;
titleString = sprintf('TEST case: ZeroFraction');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% A lateral force 8% of the braking force is not "0" at 5%, but is at 10%
oneWheel = [75 -904 510];
assert(fcn_VD_wheelLabelsFromForces(oneWheel, nan(1,3)) == "?");
assert(fcn_VD_wheelLabelsFromForces(oneWheel, nan(1,3), ZeroFraction=0.1) == "left");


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

labelsSlow = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=[]);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

labelsFast = fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=-1);
assert(isequal(labelsFast, labelsSlow));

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
	fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=[]);
end
slowTime = toc;
tic;
for ith_test = 1:Niterations
	fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, FigNum=-1);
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
	%% Forces with two columns
	fcn_VD_wheelLabelsFromForces(brakeForces(:,1:2), steerForces);

	%% Steering forces of another size
	fcn_VD_wheelLabelsFromForces(brakeForces, steerForces(1:3,:));

	%% A zero fraction of 1
	fcn_VD_wheelLabelsFromForces(brakeForces, steerForces, ZeroFraction=1);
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
