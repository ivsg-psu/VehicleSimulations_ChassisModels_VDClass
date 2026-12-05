% script_test_fcn_VD_dt7dofWheel2BodyCoordinates.m
% tests fcn_VD_dt7dofWheel2BodyCoordinates.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_dtWheel2BodyCoordinates
%
% 2026_12_02 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheel2BodyCoordinates
%   % * First write, as a placeholder (W038)
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dtWheel2BodyCoordinates
%   % * Real cases (VDClass W001): same rotation as the single-track
%   %   fcn_VD_stWheel2BodyCoordinates, no steering, quarter turn, bad
%   %   inputs.
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_dt7dofWheel2BodyCoordinates
%   % * Renamed from script_test_fcn_VD_dtWheel2BodyCoordinates (W043, D066)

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

%% DEMO case: four tire forces turned into the body's frame
figNum = 10001;
titleString = sprintf('DEMO case: front wheels steered');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelForces = [100 1000; 120 1100; 0 900; 0 950];   % rows FL FR RL RR; [along wheel, sideways]
steeringAngles = [0.10; 0.09; 0; 0];
bodyForces = fcn_VD_dt7dofWheel2BodyCoordinates(wheelForces, steeringAngles);

% Check variable types and sizes
assert(isnumeric(bodyForces));
assert(isequal(size(bodyForces), [4 2]));

% Check variable values: the same as the single-track version, two rows at a time
assert(max(abs(bodyForces([1 3],:) - fcn_VD_st5dofWheel2BodyCoordinates(wheelForces([1 3],:), steeringAngles([1 3]))), [], 'all') < 1E-12);
assert(max(abs(bodyForces([2 4],:) - fcn_VD_st5dofWheel2BodyCoordinates(wheelForces([2 4],:), steeringAngles([2 4]))), [], 'all') < 1E-12);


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

%% TEST case: no steering changes nothing
figNum = 20001;
titleString = sprintf('TEST case: no steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

wheelVariable = [1 2; 3 4; 5 6; 7 8];
assert(isequal(fcn_VD_dt7dofWheel2BodyCoordinates(wheelVariable, zeros(4,1)), wheelVariable));

%% TEST case: a quarter turn to the left on every wheel
figNum = 20002;
titleString = sprintf('TEST case: 90 deg steering');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

bodyVariable = fcn_VD_dt7dofWheel2BodyCoordinates(repmat([1 0], 4, 1), pi/2*ones(4,1));
assert(max(abs(bodyVariable - repmat([0 1], 4, 1)), [], 'all') < 1E-12);

%% TEST case: bad inputs stop with an error
figNum = 20003;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

badCalls = { ...
	@() fcn_VD_dt7dofWheel2BodyCoordinates(zeros(2,2), zeros(4,1)); ...
	@() fcn_VD_dt7dofWheel2BodyCoordinates(zeros(4,2), zeros(2,1)); ...
	@() fcn_VD_dt7dofWheel2BodyCoordinates(zeros(4,2))};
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
	% Two rows for four wheels errors
	fcn_VD_dt7dofWheel2BodyCoordinates(zeros(2,2), zeros(4,1));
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
