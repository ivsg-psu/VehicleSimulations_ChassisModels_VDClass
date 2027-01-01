% script_test_fcn_VD_maneuverEnvelopesBlocked.m
% tests fcn_VD_maneuverEnvelopesBlocked.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_maneuverBlocked
%
% 2026_12_04 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverBlocked
%   % * First write (W040 step 6; design note section 5 test 3)
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesBlocked
%   % * Renamed from script_test_fcn_VD_maneuverBlocked (W043, D066)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_maneuverEnvelopesBlocked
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

%% DEMO case: the 10 in cube 30 m ahead, Prius at 55 mph
figNum = 10001;
titleString = sprintf('DEMO case: cube 30 m ahead');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'),'vehicleParameters');
speed55 = 55*0.44704;
capability = fcn_VD_maneuverEnvelopesCapability(vehicleParameters, speed55);
times = (0:0.01:2)';
envelope = fcn_VD_maneuverEnvelopesSimulate(capability, times, fcn_VD_maneuverEnvelopesPrimitives(capability, times));
cubeCorners = 0.127*[-1 -1; 1 -1; 1 1; -1 1] + [30 0];
grownBox = fcn_VD_maneuverEnvelopesGrowObstacle(cubeCorners, VehicleParameters=vehicleParameters);
[flagBlocked, firstContactRow] = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=figNum);

% Check variable types
assert(islogical(flagBlocked));

% Check variable sizes
assert(isequal(size(flagBlocked), [1 21]));
assert(isequal(size(firstContactRow), [1 21]));

% Check variable values: the straight one is blocked, the sharpest turns are not
assert(flagBlocked(11));
assert(~flagBlocked(1) && ~flagBlocked(21));
assert(all(isnan(firstContactRow(~flagBlocked))));
fprintf(1,'   %d of 21 blocked\n', sum(flagBlocked));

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

%% TEST case: the straight maneuver's first contact is when U t reaches the near face
figNum = 20001;
titleString = sprintf('TEST case: time of first contact');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

contactRow = firstContactRow(11);
assert(speed55*times(contactRow) >= grownBox(1));
assert(speed55*times(contactRow-1) < grownBox(1));

%% TEST case: obstacles out of reach block nothing; one box per row works
figNum = 20002;
titleString = sprintf('TEST case: out of reach, several boxes');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

behind = [-20 -10 -1 1];
farAhead = [100 105 -1 1];
farLeft = [10 15 40 45];
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, [behind; farAhead; farLeft]);
assert(~any(flagBlocked));
% Boxes on both sides of the lane block the outer maneuvers, not the straight one
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, [20 40 3 30; 20 40 -30 -3]);
assert(~flagBlocked(11) && flagBlocked(1) && flagBlocked(21));

%% TEST case: 100 000 maneuvers checked at once
figNum = 20003;
titleString = sprintf('TEST case: K = 100 000');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timesCoarse = (0:0.05:2)';
bigEnvelope = fcn_VD_maneuverEnvelopesSimulate(capability, timesCoarse, ...
	fcn_VD_maneuverEnvelopesPrimitives(capability, timesCoarse, NumberOfPrimitives=100001, FigNum=-1), FigNum=-1);
tic;
flagBlocked = fcn_VD_maneuverEnvelopesBlocked(bigEnvelope, grownBox, FigNum=-1);
fprintf(1,'   100 001 maneuvers x %d times checked in %.3f s; %d blocked\n', numel(timesCoarse), toc, sum(flagBlocked));
assert(flagBlocked(50001) && ~flagBlocked(1) && ~flagBlocked(end));

%% TEST case: bad inputs stop with an error
figNum = 20004;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_maneuverEnvelopesBlocked(struct('a',1), grownBox); ...
	@() fcn_VD_maneuverEnvelopesBlocked(envelope, [1 2 3]); ...
	@() fcn_VD_maneuverEnvelopesBlocked(envelope, [2 1 0 1]); ...
	@() fcn_VD_maneuverEnvelopesBlocked(fcn_VD_maneuverEnvelopesPlace(envelope, [1 1 0]), grownBox)};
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

flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=[]);
assert(flagBlocked(11));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
figure(figNum); close(figNum);

flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=-1);
assert(flagBlocked(11));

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
	flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=[]);
end
slowMethod = toc;
tic;
for ith_test = 1:Niterations
	flagBlocked = fcn_VD_maneuverEnvelopesBlocked(envelope, grownBox, FigNum=-1);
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
	% A box with min > max
	fcn_VD_maneuverEnvelopesBlocked(envelope, [2 1 0 1]);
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
