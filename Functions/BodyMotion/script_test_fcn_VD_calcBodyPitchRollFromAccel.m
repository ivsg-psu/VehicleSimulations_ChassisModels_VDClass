% script_test_fcn_VD_calcBodyPitchRollFromAccel
% Tests: fcn_VD_calcBodyPitchRollFromAccel

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_calcBodyPitchRollFromAccel
%   % * Wrote the code originally (AnimateCar3D, REQ_AnimateCar3D_W013)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_calcBodyPitchRollFromAccel
%   % * Taken into VDClass (W091): added TEST 20005 (row vectors are
%   %   % refused, now that DebugTools checks the inputs) and TEST 20006
%   %   % (times that do not increase are refused)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_calcBodyPitchRollFromAccel
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

%% Set up the workspace
close all

%% Code demos start here
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Demos%20Of%20Code
% Figures start with 1

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: braking, then a left turn
figNum = 10001;
titleString = sprintf('DEMO case: braking, then a left turn');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

% A vehicle brakes from 20 to 10 m/s over 2 s (about 0.5 g), then turns
% left at 10 m/s with a yaw rate of 0.4 rad/s (0.4 g sideways)
timeValues = (0:0.05:6)';                                         % s
speed = max(10, 20 - 5*timeValues);                                % m/s
yaw = cumsum([0; 0.4*(timeValues(2:end) > 3).*diff(timeValues)]);  % rad

[bodyPitch, bodyRoll, forwardAccel, sidewaysAccel] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=figNum);

sgtitle(titleString, 'Interpreter','none');

% Check variable types and sizes
assert(isnumeric(bodyPitch) && isequal(size(bodyPitch), size(timeValues)));
assert(isnumeric(bodyRoll) && isequal(size(bodyRoll), size(timeValues)));
assert(isnumeric(forwardAccel) && isequal(size(forwardAccel), size(timeValues)));
assert(isnumeric(sidewaysAccel) && isequal(size(sidewaysAccel), size(timeValues)));

% Check variable values: nose down while braking, right side down in the
% left turn
assert(bodyPitch(timeValues==1) > 0);
assert(bodyRoll(timeValues==5) > 0);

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
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=TESTS
% Figures start with 2

close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: steady braking at 0.5 g gives 0.75 degrees nose down
figNum = 20001;
titleString = sprintf('TEST case: steady braking at 0.5 g gives 0.75 degrees nose down');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

timeValues = (0:0.05:4)';
speed = 30 - 0.5*9.81*timeValues;
yaw = zeros(size(timeValues));

[bodyPitch, bodyRoll, forwardAccel, ~] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=figNum);

% Check variable values (away from the ends, where the average is short)
middle = timeValues > 1 & timeValues < 3;
assert(all(abs(forwardAccel(middle) + 0.5*9.81) < 1e-9));
assert(all(abs(rad2deg(bodyPitch(middle)) - 0.75) < 1e-9));
assert(all(bodyRoll == 0));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: steady left turn at 0.5 g gives 2 degrees of roll
figNum = 20002;
titleString = sprintf('TEST case: steady left turn at 0.5 g gives 2 degrees of roll');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

timeValues = (0:0.05:4)';
speed = 10*ones(size(timeValues));
yawRate = 0.5*9.81/10;              % sideways acceleration = speed * yaw rate
yaw = yawRate*timeValues;

[bodyPitch, bodyRoll, ~, sidewaysAccel] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=figNum);

assert(all(abs(sidewaysAccel - 0.5*9.81) < 1e-9));
assert(all(abs(rad2deg(bodyRoll) - 2) < 1e-9));
assert(all(bodyPitch == 0));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: BodyMotionScale scales both angles; 0 gives a rigid body
figNum = 20003;
titleString = sprintf('TEST case: BodyMotionScale scales both angles; 0 gives a rigid body');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

timeValues = (0:0.05:6)';
speed = max(10, 20 - 5*timeValues);
yaw = cumsum([0; 0.4*(timeValues(2:end) > 3).*diff(timeValues)]);

[pitch1, roll1] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw);
[pitch3, roll3] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, BodyMotionScale=3, FigNum=figNum);
[pitch0, roll0] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, BodyMotionScale=0);

assert(max(abs(pitch3 - 3*pitch1)) < 1e-12);
assert(max(abs(roll3 - 3*roll1)) < 1e-12);
assert(all(pitch0 == 0) && all(roll0 == 0));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% TEST case: one time only gives zero angles
figNum = 20004;
titleString = sprintf('TEST case: one time only gives zero angles');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

[bodyPitch, bodyRoll] = fcn_VD_calcBodyPitchRollFromAccel(0, 12, 0.3, FigNum=[]);
assert(bodyPitch == 0 && bodyRoll == 0);

%% TEST case: row vectors are refused (inputs must be K x 1)
figNum = 20005;
titleString = sprintf('TEST case: row vectors are refused (inputs must be K x 1)');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

timeValues = (0:0.05:1)';
flagErrored = false;
try
    fcn_VD_calcBodyPitchRollFromAccel(timeValues', 10*ones(size(timeValues')), zeros(size(timeValues')));
catch
    flagErrored = true;
end
assert(flagErrored);

%% TEST case: times that do not increase are refused
figNum = 20006;
titleString = sprintf('TEST case: times that do not increase are refused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

flagErrored = false;
try
    fcn_VD_calcBodyPitchRollFromAccel([0; 0.1; 0.1], [10; 10; 10], [0; 0; 0]);
catch errorCaught
    flagErrored = contains(errorCaught.message, 'strictly increasing');
end
assert(flagErrored);

%% Fast Mode Tests
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

timeValues = (0:0.05:6)';
speed = max(10, 20 - 5*timeValues);
yaw = cumsum([0; 0.4*(timeValues(2:end) > 3).*diff(timeValues)]);

[bodyPitch, bodyRoll] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=[]);
assert(isequal(size(bodyPitch), size(timeValues)) && isequal(size(bodyRoll), size(timeValues)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

[bodyPitch, bodyRoll] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=-1);
assert(isequal(size(bodyPitch), size(timeValues)) && isequal(size(bodyRoll), size(timeValues)));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
figure(figNum); close(figNum);

Niterations = 50;
tic;
for ith_test = 1:Niterations
    [~, ~] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=[]);
end
slowModeTime = toc;
tic;
for ith_test = 1:Niterations
    [~, ~] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, FigNum=-1);
end
fastModeTime = toc;
fprintf(1,'Fast mode response time (%.0f calls): slow mode %.3f s, fast mode %.3f s\n', ...
    Niterations, slowModeTime, fastModeTime);

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% BUG cases
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
% Figures start with 9

close all;
fprintf(1,'Figure: 9XXXXXX: BUG cases\n');

% (none)

%% Fail conditions
if 1==0
    %% Times that do not increase
    fcn_VD_calcBodyPitchRollFromAccel([0; 0.1; 0.1], [10; 10; 10], [0; 0; 0]);

    %% Speed of the wrong length
    fcn_VD_calcBodyPitchRollFromAccel((0:0.1:1)', 10*ones(5,1), zeros(11,1));

    %% A negative gain
    fcn_VD_calcBodyPitchRollFromAccel((0:0.1:1)', 10*ones(11,1), zeros(11,1), RollPerG=-4);
end

%% Functions follow
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions

% (none)
