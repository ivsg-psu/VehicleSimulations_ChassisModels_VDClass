% script_test_fcn_VD_tireRelaxationLength.m
% tests fcn_VD_tireRelaxationLength.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_tireRelaxationLength
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireRelaxationLength
%   % * First write (W131, D261)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_tireRelaxationLength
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

fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: one rolling radius
figNum = 10001;
fprintf(1,'Figure %.0f: DEMO case: one rolling radius\n',figNum);

% Inputs: the length asked for; each tire's rolling radius [m]
relaxationLengths = fcn_VD_tireRelaxationLength("rollingRadius", [0.316; 0.317]);

% Check variable sizes and values
assert(isequal(size(relaxationLengths), [2 1]));
assert(isequal(relaxationLengths, [0.316; 0.317]));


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

fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: a number for every tire, or one per tire; a column comes out
figNum = 20001;
fprintf(1,'Figure %.0f: TEST case: numbers in meters\n',figNum);
assert(isequal(fcn_VD_tireRelaxationLength(0.5, [0.3; 0.3; 0.3; 0.3]), 0.5*ones(4,1)));
assert(isequal(fcn_VD_tireRelaxationLength([0.5 0.7], [0.3 0.3]), [0.5; 0.7]));
assert(isequal(fcn_VD_tireRelaxationLength('RollingRadius', 0.3), 0.3));

%% TEST case: bad lengths stop with an error
figNum = 20002;
fprintf(1,'Figure %.0f: TEST case: bad lengths\n',figNum);
badLengths = {0, -1, NaN, Inf, [1 2 3], "circle", true};
for ith_bad = 1:numel(badLengths)
	flagStopped = false;
	try
		fcn_VD_tireRelaxationLength(badLengths{ith_bad}, [0.3; 0.3]);
	catch badCall
		flagStopped = strcmp(badCall.identifier, 'fcn_VD_tireRelaxationLength:badLength');
	end
	assert(flagStopped, 'Bad length %d did not stop', ith_bad);
end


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
% Figures start with 8 (8XXXXXX: FAST cases)

%% Fast mode gives the same answer
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);
assert(isequal(fcn_VD_tireRelaxationLength(0.5, [0.3; 0.3], FigNum=-1), fcn_VD_tireRelaxationLength(0.5, [0.3; 0.3])));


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

%% BUG

%% Fail conditions
if 1==0
	%% A length of zero
	fcn_VD_tireRelaxationLength(0, [0.3; 0.3]);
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
