% script_test_fcn_VD_roadFrictionCoefficient.m
% tests fcn_VD_roadFrictionCoefficient.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_roadFrictionCoefficient
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadFrictionCoefficient
%   % * First write (W036, D052)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_roadFrictionCoefficient
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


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

%% DEMO case: friction on a wet road, with the chart of all surfaces
figNum = 10001;
titleString = sprintf('DEMO case: wet road');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

[frictionCoefficient, frictionRange, surfaceTable] = fcn_VD_roadFrictionCoefficient('wet', FigNum=figNum);

% Check variable types
assert(isnumeric(frictionCoefficient));
assert(istable(surfaceTable));

% Check variable sizes
assert(isscalar(frictionCoefficient));
assert(isequal(size(frictionRange), [1 2]));

% Check variable values
assert(frictionCoefficient==0.45);

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: print the list
figNum = 10002;
titleString = sprintf('DEMO case: list');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[frictionCoefficient, frictionRange] = fcn_VD_roadFrictionCoefficient('list');
assert(isempty(frictionCoefficient) && isempty(frictionRange));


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

%% TEST case: Sean's values (D052), each typical value inside its range
figNum = 20001;
titleString = sprintf('TEST case: the D052 values');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

expected = struct('dry', [0.75 0.75], 'wet', [0.45 0.45], 'snow', [0.2 0.3], 'ice', [0.05 0.1]);
for surface = string(fieldnames(expected))'
	[frictionCoefficient, frictionRange] = fcn_VD_roadFrictionCoefficient(surface);
	assert(max(abs(frictionRange - expected.(surface))) < 1E-12);
	assert(frictionCoefficient >= frictionRange(1) && frictionCoefficient <= frictionRange(2));
end
% Slipperier surfaces have lower friction
muDry = fcn_VD_roadFrictionCoefficient('dry'); muWet = fcn_VD_roadFrictionCoefficient('wet');
muSnow = fcn_VD_roadFrictionCoefficient('snow'); muIce = fcn_VD_roadFrictionCoefficient('ice');
assert(muDry > muWet && muWet > muSnow && muSnow > muIce);

%% TEST case: case is ignored
figNum = 20002;
titleString = sprintf('TEST case: case ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(fcn_VD_roadFrictionCoefficient('DRY')==fcn_VD_roadFrictionCoefficient('dry'));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_roadFrictionCoefficient('gravel'); ...
	@() fcn_VD_roadFrictionCoefficient(1)};
for ith_call = 1:numel(badCalls)
	didError = false;
	try
		badCalls{ith_call}();
	catch
		didError = true;
	end
	assert(didError, 'Bad call %d did not error.', ith_call);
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

assert(fcn_VD_roadFrictionCoefficient('snow', FigNum=[])==0.25);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

assert(fcn_VD_roadFrictionCoefficient('snow', FigNum=-1)==0.25);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of normal versus fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
	frictionCoefficient = fcn_VD_roadFrictionCoefficient('ice', FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	frictionCoefficient = fcn_VD_roadFrictionCoefficient('ice', FigNum=-1);
end
fastMethod = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

fprintf(1,'Fast mode comparison (%d calls): normal %.4f s, fast %.4f s\n', Niterations, slowMethod, fastMethod);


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
	% An unknown surface errors
	fcn_VD_roadFrictionCoefficient('gravel');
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
