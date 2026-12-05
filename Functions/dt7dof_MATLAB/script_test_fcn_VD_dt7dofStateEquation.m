% script_test_fcn_VD_dt7dofStateEquation.m
% tests fcn_VD_dt7dofStateEquation.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_7dofStateEquation
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_7dofStateEquation
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_7dofStateEquation
%   % * Real cases (VDClass W001): by hand (body-frame terms r*V and
%   %   -r*U), steady turn, time ignored, bad inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofStateEquation
%   % * Renamed from script_test_fcn_VD_7dofStateEquation (W043, D066)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
% - The name has no "dt" (others are fcn_VD_dt7dof...): rename with W017
%   (list callers first). No FigNum: FAST cases wait for W007.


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

%% DEMO case: state derivatives of a cornering car
figNum = 10001;
titleString = sprintf('DEMO case: state derivatives');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

y = [20; 0.3; 0.2; 66; 67; 66.5; 67.5];          % [U; V; r; wheel speeds FL FR RL RR]
acceleration = [-1; 4; 0.1; 2; 2; -1; -1];        % from fcn_VD_dt7dofForceEquation
dydt = fcn_VD_dt7dofStateEquation(0, y, acceleration);

% Check variable types and sizes
assert(isnumeric(dydt));
assert(isequal(size(dydt), [7 1]));

% Check variable values, by hand: dU = ax + r*V, dV = ay - r*U
assert(max(abs(dydt - [-1 + 0.2*0.3; 4 - 0.2*20; 0.1; 2; 2; -1; -1])) < 1E-12);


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

%% TEST case: a steady turn: the sideways force exactly supplies r*U
figNum = 20001;
titleString = sprintf('TEST case: steady turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

U = 20; r = 0.25;
dydt = fcn_VD_dt7dofStateEquation(0, [U; 0; r; 0; 0; 0; 0], [0; r*U; 0; 0; 0; 0; 0]);
assert(isequal(dydt, zeros(7,1)));

%% TEST case: the time input is ignored
figNum = 20002;
titleString = sprintf('TEST case: time ignored');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

y = [20; 0.3; 0.2; 66; 67; 66.5; 67.5];
acceleration = [-1; 4; 0.1; 2; 2; -1; -1];
assert(isequal(fcn_VD_dt7dofStateEquation(0, y, acceleration), fcn_VD_dt7dofStateEquation(55.5, y, acceleration)));

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_dt7dofStateEquation(0, zeros(5,1), zeros(7,1)); ...
	@() fcn_VD_dt7dofStateEquation(0, zeros(7,1), zeros(5,1)); ...
	@() fcn_VD_dt7dofStateEquation(0, zeros(7,1))};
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
	% Five states instead of seven errors
	fcn_VD_dt7dofStateEquation(0, zeros(5,1), zeros(7,1));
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
