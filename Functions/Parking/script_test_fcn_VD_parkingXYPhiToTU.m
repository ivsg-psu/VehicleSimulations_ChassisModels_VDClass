% script_test_fcn_VD_parkingXYPhiToTU
% tests fcn_VD_parkingXYPhiToTU.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_parkingXYPhiToTU
%
% 2026_10_28 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_parkingXYPhiToTU
%   % * First write of script
%   % * Used script_test_fcn_VD_parkingSolveUTFromStandardTurn as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingXYPhiToTU
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingXYPhiToTU
%   % * Section titles and header as in the IVSG template; same code (W189)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_parkingXYPhiToTU
%   % * New cases (W198):
%   %   BUG 90001: no empty figure

% TO-DO:
%
% 2026_10_28 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: basic call
figNum = 10001;
titleString = sprintf('DEMO case: basic call');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
	% load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
	load(dataFileName,'standardParkingTurnPath')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = standardParkingTurnPath(1,:);
finalXYPhi = standardParkingTurnPath(500,:);

% Call the function
[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
	initialXYPhi, finalXYPhi, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tDistance));
assert(isnumeric(uDistance));

% Check variable sizes
assert(size(tDistance,1)==1);
assert(size(tDistance,2)==1);
assert(size(uDistance,1)==1);
assert(size(uDistance,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% DEMO case: basic call, nonzero first point
figNum = 10002;
titleString = sprintf('DEMO case: basic call, nonzero first point');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
	% load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
	load(dataFileName,'standardParkingTurnPath')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = standardParkingTurnPath(300,:);
finalXYPhi = standardParkingTurnPath(500,:);

% Call the function
[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
	initialXYPhi, finalXYPhi, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(tDistance));
assert(isnumeric(uDistance));

% Check variable sizes
assert(size(tDistance,1)==1);
assert(size(tDistance,2)==1);
assert(size(uDistance,1)==1);
assert(size(uDistance,2)==1);

% Check variable values
% (too complex to check)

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
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
	% load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
	load(dataFileName,'standardParkingTurnPath')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = standardParkingTurnPath(1,:);
finalXYPhi = standardParkingTurnPath(500,:);

% Call the function
[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
	initialXYPhi, finalXYPhi, ([]));


% Check variable types
assert(isnumeric(tDistance));
assert(isnumeric(uDistance));

% Check variable sizes
assert(size(tDistance,1)==1);
assert(size(tDistance,2)==1);
assert(size(uDistance,1)==1);
assert(size(uDistance,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
	% load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
	load(dataFileName,'standardParkingTurnPath')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = standardParkingTurnPath(1,:);
finalXYPhi = standardParkingTurnPath(500,:);

% Call the function
[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
	initialXYPhi, finalXYPhi, (-1));


% Check variable types
assert(isnumeric(tDistance));
assert(isnumeric(uDistance));

% Check variable sizes
assert(size(tDistance,1)==1);
assert(size(tDistance,2)==1);
assert(size(uDistance,1)==1);
assert(size(uDistance,2)==1);

% Check variable values
% (too complex to check)

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set up inputs
dataFileName = fullfile(pwd,'Data','parkingData.mat');
if exist(dataFileName,'file')
	% load(dataFileName,'standardParkingTurnPath','tDistancesEachAngle','uDistancesEachAngle')
	load(dataFileName,'standardParkingTurnPath')
else
	error('Need to run a prior section to generate the data file');
end

initialXYPhi = standardParkingTurnPath(1,:);
finalXYPhi = standardParkingTurnPath(500,:);

Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations

	% Call the function
	[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
		initialXYPhi, finalXYPhi, ([]));

end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations

	% Call the function
	[tDistance, uDistance] = fcn_VD_parkingXYPhiToTU(...
		initialXYPhi, finalXYPhi, (-1));

end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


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

%% BUG 90001: no empty figure when no plot is asked for
figuresBefore = numel(findall(groot,'Type','figure'));
fcn_VD_parkingXYPhiToTU([0 0 0], [12 10 90*pi/180], -1);
fcn_VD_parkingXYPhiToTU([0 0 0], [12 10 90*pi/180], []);
assert(numel(findall(groot,'Type','figure')) == figuresBefore);


%% Fail conditions
if 1==0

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§
