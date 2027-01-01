% script_test_fcn_VD_body2GlobalCoordinatesDerivatives.m
% tests fcn_VD_body2GlobalCoordinatesDerivatives.m

% REVISION HISTORY:
%
% 2026_09_10 by Sean Brennan, sbrennan@psu.edu
% - In script_test_fcn_VD_body2GlobalCoordinatesDerivatives
%   % * Wrote the code originally, 
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_body2GlobalCoordinatesDerivatives
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% 2026_09_10 by Sean Brennan, sbrennan@psu.edu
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
X = [10; 1; pi/4]; % meters, meters, radians
xdot = [10; 1; 5*pi/180]; % meters/sec, meters/sec, radians/sec

% Call the function
dXdt = fcn_VD_body2GlobalCoordinatesDerivatives( X, xdot, (figNum));

sgtitle(titleString, 'Interpreter','none');

% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==3); 
assert(size(dXdt,2)==1); 

% Check variable values
assert(isequal(dXdt, [xdot(1)*cos(X(3))-xdot(2)*sin(X(3)); xdot(1)*sin(X(3))+xdot(2)*cos(X(3)); xdot(3)])); 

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

% Set the input arguments
X = [10; 1; pi/4]; % meters, meters, radians
xdot = [10; 1; 5*pi/180]; % meters/sec, meters/sec, radians/sec


% Call the function
dXdt = fcn_VD_body2GlobalCoordinatesDerivatives( X, xdot, ([]));

% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==3); 
assert(size(dXdt,2)==1); 

% Check variable values
assert(isequal(dXdt, [xdot(1)*cos(X(3))-xdot(2)*sin(X(3)); xdot(1)*sin(X(3))+xdot(2)*cos(X(3)); xdot(3)])); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

% Set the input arguments
X = [10; 1; pi/4]; % meters, meters, radians
xdot = [10; 1; 5*pi/180]; % meters/sec, meters/sec, radians/sec


% Call the function
dXdt = fcn_VD_body2GlobalCoordinatesDerivatives( X, xdot, (-1));

% Check variable types
assert(isnumeric(dXdt));

% Check variable sizes
assert(size(dXdt,1)==3); 
assert(size(dXdt,2)==1); 

% Check variable values
assert(isequal(dXdt, [xdot(1)*cos(X(3))-xdot(2)*sin(X(3)); xdot(1)*sin(X(3))+xdot(2)*cos(X(3)); xdot(3)])); 

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum);
close(figNum);

% Set the input arguments
X = [10; 1; pi/4]; % meters, meters, radians
xdot = [10; 1; 5*pi/180]; % meters/sec, meters/sec, radians/sec


Niterations = 500;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
	% Call the function
	dXdt = fcn_VD_body2GlobalCoordinatesDerivatives( X, xdot, ([]));
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
	% Call the function
	dXdt = fcn_VD_body2GlobalCoordinatesDerivatives( X, xdot, (-1));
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
