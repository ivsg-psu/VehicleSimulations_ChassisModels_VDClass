% script_test_fcn_VD_createTransformMatrix.m
% tests fcn_VD_createTransformMatrix.m

% REVISION HISTORY:
%
% 2026_09_14 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_createTransformMatrix
%   % * Wrote the code originally, 
%   % * Using breakDataIntoLaps as starter
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_createTransformMatrix
%   % * FAST-mode sections no longer call sgtitle(titleString): it
%   %   used a variable made in an earlier section, so the section
%   %   failed when run alone (as fcn_DebugTools_testRepoForRelease
%   %   runs it), and it opened a stray figure. VDCore W065.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_createTransformMatrix
%   % * Fast mode is checked against makehgtform and normal mode over many
%   %   angles, and must be faster than normal mode (W164)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_createTransformMatrix
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_01_31 by Sean Brennan, sbrennan@psu.edu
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

% Set the input arguments
% rotations = [15 0 0]*pi/180; % radians <-- works
% rotations = [0 15 0]*pi/180; % radians <-- works
% rotations = [0 0 15]*pi/180; % radians <-- works
% translations = [ 0 0 0]; % 1 2 3]; % radians

rotations = [10 15 20]*pi/180; % radians <-- work
translations = [ 1 2 3]; % 1 2 3]; % radians

% Call the function
transformationMatrix = fcn_VD_createTransformMatrix( rotations, translations, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(transformationMatrix));

% Check variable sizes
assert(size(transformationMatrix,1)==4); 
assert(size(transformationMatrix,2)==4); 

% Check variable values
% Too hard to test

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

%% TEST case: fast mode gives the right matrix, with no self-check inside
figNum = 20001;
titleString = sprintf('TEST case: fast mode against makehgtform');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

angles = [-170 -90 -20 0 35 90 180]*pi/180;     % rad
for roll = angles
	for pitch = angles
		for yaw = angles
			translations = [1 -2 3] + [roll pitch yaw];
			fastMatrix = fcn_VD_createTransformMatrix([roll pitch yaw], translations, (-1));
			expected = makehgtform('translate',translations)*makehgtform('zrotate',yaw)*makehgtform('yrotate',pitch)*makehgtform('xrotate',roll);
			assert(max(abs(fastMatrix - expected),[],'all') < 1E-12);
			assert(isequal(fastMatrix, fcn_VD_createTransformMatrix([roll pitch yaw], translations)));
		end
	end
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
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

rotations = [10 15 20]*pi/180; % radians <-- work
translations = [ 1 2 3]; % 1 2 3]; % radians

% Call the function
transformationMatrix = fcn_VD_createTransformMatrix( rotations, translations, ([]));


% Check variable types
assert(isnumeric(transformationMatrix));

% Check variable sizes
assert(size(transformationMatrix,1)==4); 
assert(size(transformationMatrix,2)==4); 

% Check variable values
% Too hard to test

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

rotations = [10 15 20]*pi/180; % radians <-- work
translations = [ 1 2 3]; % 1 2 3]; % radians

% Call the function
transformationMatrix = fcn_VD_createTransformMatrix( rotations, translations, (-1));


% Check variable types
assert(isnumeric(transformationMatrix));

% Check variable sizes
assert(size(transformationMatrix,1)==4); 
assert(size(transformationMatrix,2)==4); 

% Check variable values
% Too hard to test

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

rotations = [10 15 20]*pi/180; % radians <-- work
translations = [ 1 2 3]; % 1 2 3]; % radians



Niterations = 500;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	transformationMatrix = fcn_VD_createTransformMatrix( rotations, translations, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	transformationMatrix = fcn_VD_createTransformMatrix( rotations, translations, (-1));
end
fast_method = toc;
fprintf(1,'   one matrix: %.4f ms in normal mode, %.4f ms in fast mode\n', 1000*slow_method/Niterations, 1000*fast_method/Niterations);
assert(fast_method < slow_method/3);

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

%% BUG 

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
