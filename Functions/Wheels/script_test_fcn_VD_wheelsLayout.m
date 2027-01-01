% script_test_fcn_VD_wheelsLayout.m
% tests fcn_VD_wheelsLayout.m

% REVISION HISTORY:
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsLayout
%   % * First write (W172, Q391 B)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_wheelsLayout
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

%% DEMO case: where the four wheels of a car are
figNum = 10001;
titleString = sprintf('DEMO case: where the four wheels of a car are');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% a, b: from the CG to the front and rear axles; d: the track width (m)
wheelLayout = fcn_VD_wheelsLayout(4, struct('a', 1.2, 'b', 1.4, 'd', 1.6));
% Rows FL RL RR FR (README C5)
assert(isequal(wheelLayout.X, [1.2; -1.4; -1.4; 1.2]));
assert(isequal(wheelLayout.Y, [0.8; 0.8; -0.8; -0.8]));
assert(isequal(wheelLayout.IsFront, [true; false; false; true]));
assert(isequal(wheelLayout.LoadShare, 0.5*ones(4,1)));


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

%% TEST case: two wheels on the center line
figNum = 20001;
titleString = sprintf('TEST case: two wheels on the center line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelLayout = fcn_VD_wheelsLayout(2, struct('a', 1.2, 'b', 1.4));   % no track width needed
assert(isequal(wheelLayout.X, [1.2; -1.4]));
assert(isequal(wheelLayout.Y, [0; 0]));
assert(isequal(wheelLayout.Side, [0; 0]));
assert(isequal(wheelLayout.LoadShare, [1; 1]));

%% TEST case: the extra fields follow from the others
figNum = 20002;
titleString = sprintf('TEST case: the extra fields follow from the others');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

for numberOfWheels = [2 4]
	wheelLayout = fcn_VD_wheelsLayout(numberOfWheels, struct('a', 1.2, 'b', 1.4, 'd', 1.6));
	assert(isequal(wheelLayout.Front, double(wheelLayout.IsFront)) && isequal(wheelLayout.Front + wheelLayout.Rear, ones(numberOfWheels,1)));
	assert(sum(wheelLayout.Front.*wheelLayout.LoadShare)==1 && sum(wheelLayout.Rear.*wheelLayout.LoadShare)==1);
	assert(sum(wheelLayout.FrontToRear)==0);   % load moves between the axles; none is made
	assert(isequal(sign(wheelLayout.FrontToRear), wheelLayout.Rear - wheelLayout.Front));
	assert(isequal(sign(wheelLayout.Y), wheelLayout.Side));
end

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs stop with an error');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = {@() fcn_VD_wheelsLayout(3, struct('a', 1.2, 'b', 1.4, 'd', 1.6)); ...
	@() fcn_VD_wheelsLayout(4, struct('a', 1.2, 'b', 1.4)); ...
	@() fcn_VD_wheelsLayout(2, struct('a', 1.2))};
errorIDs = {'fcn_VD_wheelsLayout:numberOfWheels', 'fcn_VD_wheelsLayout:vehicle', 'fcn_VD_wheelsLayout:vehicle'};
for ith_call = 1:numel(badCalls)
	errorID = '';
	try
		badCalls{ith_call}();
	catch thisError
		errorID = thisError.identifier;
	end
	assert(strcmp(errorID, errorIDs{ith_call}));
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



%% Fast mode gives the same answer
assert(isequal(fcn_VD_wheelsLayout(4, struct('a', 1.2, 'b', 1.4, 'd', 1.6), FigNum=-1), fcn_VD_wheelsLayout(4, struct('a', 1.2, 'b', 1.4, 'd', 1.6))));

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
	% (none)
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
