% script_test_fcn_VD_errorAssessment.m
% tests fcn_VD_errorAssessment.m

% REVISION HISTORY:
%
% As: script_test_fcn_VD_errorAssessment
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_errorAssessment
%   % * First write (VDClass W026). Each section makes its own inputs, so
%   %   it passes when run alone.
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_errorAssessment
%   % * Section titles and header as in the IVSG template; same code (W189)

%
% 2026_12_18 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_errorAssessment
%   % * The lateral error is r - y (README C2, W130)

% TO-DO:
%
% 2026_12_03 by Sean Brennan, sbrennan@psu.edu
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

%% DEMO case: a lateral offset that dies away passes a settling test
figNum = 10001;
titleString = sprintf('DEMO case: settling test on a straight path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

referencePath = [0 0; 100 0];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0.3*exp(-measuredTime)];
[flagPass, timeOfFirstFail, maxAbsError, errorTime, errorValues] = ...
	fcn_VD_errorAssessment(referencePath, measuredTrajectory, 3, 9, 0.05, FigNum=figNum);

% Check variable types and sizes
assert(islogical(flagPass) && isscalar(flagPass));
assert(isscalar(timeOfFirstFail) && isscalar(maxAbsError));
assert(isequal(size(errorTime), [91 1]));
assert(isequal(size(errorValues), [91 1]));

% Check variable values
assert(flagPass);
assert(isnan(timeOfFirstFail));
assert(abs(maxAbsError - 0.3*exp(-3)) < 1E-9);
assert(max(abs(errorValues + 0.3*exp(-measuredTime))) < 1E-9);   % left of the path: negative error (README C2)

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% DEMO case: the closing gate: perfect on the path, too late in time
figNum = 10002;
titleString = sprintf('DEMO case: the closing gate (hesitant driver)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% The reference drives 100 m in 10 s; the hesitant car drives 8 m/s, on
% the line the whole way
referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:10)';
measuredTrajectory = [measuredTime, 8*measuredTime, 0*measuredTime];

% Position: perfect
flagPassLateral = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 0.01, ...
	FlagReferenceIsTrajectory=true);
assert(flagPassLateral);

% Timing: at station 8t the reference was there at 0.8t, so the car is
% 0.2t s late, and more than 0.95 s late from t = 4.8 s
[flagPass, timeOfFirstFail] = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 0.95, ...
	FlagReferenceIsTrajectory=true, Signal='arrivalTimeError', FigNum=figNum);
assert(~flagPass);
assert(abs(timeOfFirstFail - 4.8) < 1E-9);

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

%% TEST case: a reference trajectory gives the same lateral error as its path
figNum = 20001;
titleString = sprintf('TEST case: lateral error, path vs trajectory reference');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:9)';
measuredTrajectory = [measuredTime, 10*measuredTime, 0.3*exp(-measuredTime)];
[~, ~, maxFromPath, ~, valuesFromPath] = fcn_VD_errorAssessment(referenceTrajectory(:,2:3), measuredTrajectory, -inf, inf, 1);
[~, ~, maxFromTrajectory, ~, valuesFromTrajectory] = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 1, ...
	FlagReferenceIsTrajectory=true);
assert(maxFromPath == maxFromTrajectory);
assert(isequaln(valuesFromPath, valuesFromTrajectory));

%% TEST case: points past the end of the path are not judged
figNum = 20002;
titleString = sprintf('TEST case: past the path end');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 10 0];
measuredTime = (0:1:20)';
measuredTrajectory = [measuredTime, measuredTime, 0*measuredTime];   % X runs to 20 m
[flagPass, ~, ~, ~, errorValues] = fcn_VD_errorAssessment(referencePath, measuredTrajectory, -inf, inf, 0.01);
assert(flagPass);
assert(all(isnan(errorValues(measuredTime >= 10))));
assert(all(~isnan(errorValues(measuredTime < 10))));

%% TEST case: a car that stops short fails once it is threshold seconds late
figNum = 20003;
titleString = sprintf('TEST case: stopped car keeps getting later');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:5)';
measuredTrajectory = [measuredTime, 10*min(measuredTime, 2), 0*measuredTime];   % stops at X = 20 m at t = 2 s
[flagPass, timeOfFirstFail] = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 0.45, ...
	FlagReferenceIsTrajectory=true, Signal='arrivalTimeError');
assert(~flagPass);
assert(abs(timeOfFirstFail - 2.5) < 1E-9);   % 0.5 s late at t = 2.5 s

%% TEST case: arriving early counts too (the error is judged by its size)
figNum = 20004;
titleString = sprintf('TEST case: early arrival');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:8)';
measuredTrajectory = [measuredTime, 12*measuredTime, 0*measuredTime];   % 0.2t s early
[flagPass, timeOfFirstFail, ~, ~, errorValues] = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 0.45, ...
	FlagReferenceIsTrajectory=true, Signal='arrivalTimeError');
assert(~flagPass);
assert(abs(timeOfFirstFail - 2.3) < 1E-9);
assert(all(errorValues(~isnan(errorValues)) <= 1E-12));   % early = negative

%% TEST case: a reference trajectory that stops is refused for timing
figNum = 20005;
titleString = sprintf('TEST case: reference that stops');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referenceTrajectory = [0 0 0; 1 10 0; 2 10 0; 3 20 0];   % waits at X = 10 m
measuredTrajectory = [(0:0.5:3)', 5*(0:0.5:3)', zeros(7,1)];
didError = false;
try
	fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 1, ...
		FlagReferenceIsTrajectory=true, Signal='arrivalTimeError');
catch thisError
	didError = strcmp(thisError.identifier, 'fcn_VD_errorAssessment:referenceStops');
end
assert(didError);

%% TEST case: bad inputs stop with an error
figNum = 20006;
titleString = sprintf('TEST case: bad inputs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

referencePath = [0 0; 100 0];
referenceTrajectory = [[0; 10], referencePath];
measuredTrajectory = [(0:1:5)', 10*(0:1:5)', zeros(6,1)];
badCalls = { ...
	@() fcn_VD_errorAssessment(referencePath, measuredTrajectory, -inf, inf, 1, Signal='arrivalTimeError'); ...   % timing needs a trajectory
	@() fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 1); ...                       % [t X Y] without the flag
	@() fcn_VD_errorAssessment(referencePath, measuredTrajectory, -inf, inf, 1, FlagReferenceIsTrajectory=true); ...  % [X Y] with the flag
	@() fcn_VD_errorAssessment(referencePath, flipud(measuredTrajectory), -inf, inf, 1); ...                     % time decreasing
	@() fcn_VD_errorAssessment(referencePath, measuredTrajectory, -inf, inf, 1, Signal='headingError')};        % unknown signal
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

%% Basic example - NO FIGURE, FAST MODE: same answer, no plot
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, FigNum=-1\n',figNum);

referenceTime = (0:0.1:10)';
referenceTrajectory = [referenceTime, 10*referenceTime, 0*referenceTime];
measuredTime = (0:0.1:10)';
measuredTrajectory = [measuredTime, 8*measuredTime, 0*measuredTime];
numFiguresBefore = numel(findall(groot, 'Type', 'figure'));
[flagPass, timeOfFirstFail] = fcn_VD_errorAssessment(referenceTrajectory, measuredTrajectory, -inf, inf, 0.95, ...
	FlagReferenceIsTrajectory=true, Signal='arrivalTimeError', FigNum=-1);
assert(~flagPass);
assert(abs(timeOfFirstFail - 4.8) < 1E-9);
assert(numel(findall(groot, 'Type', 'figure')) == numFiguresBefore);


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
	% Timing error asked for against a path (no time): errors
	fcn_VD_errorAssessment([0 0; 100 0], [(0:5)', 10*(0:5)', zeros(6,1)], -inf, inf, 1, Signal='arrivalTimeError');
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
