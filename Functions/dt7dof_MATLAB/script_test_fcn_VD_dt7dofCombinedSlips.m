% script_test_fcn_VD_dt7dofCombinedSlips.m
% tests fcn_VD_dt7dofCombinedSlips.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtCombinedSlip
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtCombinedSlip
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtCombinedSlip
%   % * Real cases (VDClass W001): the formulas by hand, same as the
%   %   single-track fcn_VD_stCombinedSlip, locked wheel, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofCombinedSlips
%   % * Renamed from script_test_fcn_VD_dtCombinedSlip (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - No FigNum: FAST cases wait for W007. This and the st version could be
%   one N-wheel function (W017).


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

%% DEMO case: combined slip of four tires
figNum = 10001;
titleString = sprintf('DEMO case: combined slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

slipAngles = [3; 2.8; 1; 0.9]*pi/180;
wheelSlips = [-0.05; -0.04; 0.02; 0];
combinedSlip = fcn_VD_dt7dofCombinedSlips(slipAngles, wheelSlips);

% Check variable types and sizes: rows FL FR RL RR, columns [sigma-x sigma-y]
assert(isnumeric(combinedSlip));
assert(isequal(size(combinedSlip), [4 2]));

% Check variable values, by hand, and against the single-track version
assert(max(abs(combinedSlip - [wheelSlips./(1+wheelSlips), tan(slipAngles)./(1+wheelSlips)]), [], 'all') < 1E-15);
assert(isequal(combinedSlip([1 3],:), fcn_VD_st5dofCombinedSlips(slipAngles([1 3]), wheelSlips([1 3]))));


%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: no slip at all
figNum = 20001;
titleString = sprintf('TEST case: no slip');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

assert(isequal(fcn_VD_dt7dofCombinedSlips(zeros(4,1), zeros(4,1)), zeros(4,2)));

%% TEST case: a locked wheel (slip -1) does not divide by zero
figNum = 20002;
titleString = sprintf('TEST case: locked wheel');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

combinedSlip = fcn_VD_dt7dofCombinedSlips([0.01; 0; 0; 0], [-1; 0; 0; 0]);
assert(all(isfinite(combinedSlip(:))));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_dt7dofCombinedSlips(zeros(2,1), zeros(4,1)); ...
	@() fcn_VD_dt7dofCombinedSlips(zeros(4,1), zeros(2,1)); ...
	@() fcn_VD_dt7dofCombinedSlips(zeros(4,1))};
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

% (none: the function has no FigNum yet; see TO-DO)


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
	% Two slip angles for four wheels errors
	fcn_VD_dt7dofCombinedSlips(zeros(2,1), zeros(4,1));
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
