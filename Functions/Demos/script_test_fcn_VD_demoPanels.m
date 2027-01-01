% script_test_fcn_VD_demoPanels.m
% tests fcn_VD_demoPanels.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code in VertexSkeleton, for its demoPanels function
%   % (VertexSkeleton W024, W025)
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - copied into Templates for fcn_Templates_demoPanels (Templates W034)
% - eight buttons now (Close added); TEST 20010: the Close button, and
%   % the q and Escape keys, close the figure (Templates Q031)
% - TEST 20001 checks Play / Pause is framed with a thick border and bold
%   % (Sean, T003)
% - the buttons show standard symbols, in Sean's order, with hover text;
%   % the speed shows between slower and faster (TEST 20001, 20003, 20008;
%   % Sean, T003)
% - TEST 20014: marks on the progress bar in a long animation, and a click
%   % near one lands on it (Templates W041)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added TEST cases for InPlace panels and the FigureSize option (W187)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20017: a panel's own name (W157)

% TO-DO:
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu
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
%
% Each DEMO case is written to be copied: the call is on its own line,
% exactly as a person would type it, with a comment explaining each input.
% Anything only the test needs is marked "For automatic testing only".
% Checks that need captured output (evalc) or hidden setup go in the TEST
% cases below, never here.

close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: A square, then the square shrinking in 10 steps
figNum = 10001;
titleString = sprintf('DEMO case: A square, then the square shrinking in 10 steps');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% The panels: each has its narration (Lines), its number of steps
% (Nsteps), how long each step shows while playing (Seconds), and a
% function that draws it from scratch at any step (DrawFcn)
panels(1).Lines = {'A 1 x 1 square'};
panels(1).Nsteps = 1;
panels(1).Seconds = 1;
panels(1).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0);
panels(2).Lines = {'The square shrinking: each wall moves in by 0.05 per step'};
panels(2).Nsteps = 10;
panels(2).Seconds = 0.2;
panels(2).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0.05*stepIndex);

% The call, exactly as you would type it:
%   panels    - the panels, above
%   Goal      - the first line of the title
%   WaitAtEnd - false: return once it has played (true, the default,
%               keeps the figure for the reader to step through, until
%               they close it)
%   FigNum    - the figure to use
demoFigure = fcn_VD_demoPanels(panels, Goal='Demo: a square', WaitAtEnd=false, FigNum=figNum);

% For automatic testing only: check the results. It played to the end of
% the last panel, and stopped.
state = getappdata(demoFigure, 'demoPanelsState');
assert(2==state.Panel && 10==state.Step && ~state.IsPlaying);
assert(contains(get(findobj(demoFigure,'Tag','demoPanels_label'),'String'), 'Panel 2 of 2, step 10 of 10'));

% Make sure plot opened up: this case's figure has axes and eight buttons
assert(~isempty(findobj(demoFigure,'Type','axes')));
assert(8==numel(findobj(demoFigure,'Style','pushbutton')));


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
fprintf(1,'Figure: 2XXXXXX: TEST cases\n');

%% TEST case: Opens paused at a chosen panel, with its title and label
figNum = 20001;
titleString = sprintf('TEST case: Opens paused at a chosen panel, with its title and label');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, Goal='Test goal', StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);

state = getappdata(demoFigure, 'demoPanelsState');
assert(2==state.Panel && 1==state.Step && ~state.IsPlaying);

% The text at the top: the goal with the count (bold), then the panel's
% lines and the step's lines (text boxes, found with findall)
goalText = get(findall(demoFigure,'Tag','demoPanels_goal'),'String');
assert(strcmp(goalText, 'Test goal   [Panel 2 of 3, step 1 of 4]'));
narrationText = get(findall(demoFigure,'Tag','demoPanels_narration'),'String');
assert(isequal(narrationText, {'Panel two'; 'drawn: panel 2, step 1'}));
% The axes' own title is left empty
assert(isempty(get(get(findobj(demoFigure,'Type','axes'),'Title'),'String')));

% The label and the Play button say it is paused
assert(contains(get(findobj(demoFigure,'Tag','demoPanels_label'),'String'), 'Panel 2 of 3, step 1 of 4'));
assert(contains(get(findobj(demoFigure,'Tag','demoPanels_label'),'String'), '(paused)'));
% (paused: the Play button shows the play icon, and its hover text says
% "Play")
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_play'),'UserData'), 'play'));
assert(startsWith(get(findobj(demoFigure,'Tag','demoPanels_play'),'TooltipString'), 'Play'));
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_speed'),'String'), '1.0x'));
% Layout L3 (D027), checked by position: every control has hover words;
% the top row, left to right, is back one panel, back one step, Play,
% forward one step, forward one panel, centered under the plot, with the
% panel buttons set further apart than the step buttons; the speed row
% (slower, speed, faster) is under Play and centered on it; Close is at
% the bottom right; everything is in the strip, below the plot axes
allControls = {'demoPanels_previousPanel','demoPanels_previousStep','demoPanels_play', ...
    'demoPanels_nextStep','demoPanels_nextPanel','demoPanels_slower','demoPanels_speed', ...
    'demoPanels_faster','demoPanels_close'};
controlBox = struct();
for ith_control = 1:numel(allControls)
    thisControl = findobj(demoFigure,'Tag',allControls{ith_control});
    assert(~isempty(get(thisControl,'TooltipString')), '%s has no hover text', allControls{ith_control});
    controlBox.(allControls{ith_control}) = getpixelposition(thisControl, true); % [left bottom width height], in the figure
end
figurePixels = getpixelposition(demoFigure);
middleOf = @(box) box(1) + box(3)/2;
topRow = {'demoPanels_previousPanel','demoPanels_previousStep','demoPanels_play','demoPanels_nextStep','demoPanels_nextPanel'};
topRowLefts = cellfun(@(name) controlBox.(name)(1), topRow);
assert(issorted(topRowLefts, 'strictascend'), 'the top row is not in Sean''s order');
assert(abs(middleOf(controlBox.demoPanels_play) - figurePixels(3)/2) <= 2, 'Play is not centered under the plot');
stepGap = controlBox.demoPanels_play(1) - (controlBox.demoPanels_previousStep(1) + controlBox.demoPanels_previousStep(3));
panelGap = controlBox.demoPanels_previousStep(1) - (controlBox.demoPanels_previousPanel(1) + controlBox.demoPanels_previousPanel(3));
assert(panelGap > 2*stepGap, 'the panel buttons are not set apart from the trio');
speedRow = {'demoPanels_slower','demoPanels_speed','demoPanels_faster'};
assert(issorted(cellfun(@(name) controlBox.(name)(1), speedRow), 'strictascend'));
assert(all(cellfun(@(name) controlBox.(name)(2) + controlBox.(name)(4), speedRow) < controlBox.demoPanels_play(2)), 'the speed row is not under Play');
assert(abs(middleOf(controlBox.demoPanels_speed) - middleOf(controlBox.demoPanels_play)) <= 2, 'the speed is not centered under Play');
assert(controlBox.demoPanels_slower(3) < controlBox.demoPanels_previousStep(3), 'minus is not smaller than the other buttons');
assert(figurePixels(3) - (controlBox.demoPanels_close(1) + controlBox.demoPanels_close(3)) <= 20 && controlBox.demoPanels_close(2) <= 20, 'Close is not at the bottom right');
% Rows do not touch: the progress bar is at least 8 pixels above Play's
% frame, and the status line at least 6 pixels above the bar (Sean, T003:
% the bar sat on Play's frame)
progressBox = getpixelposition(findall(demoFigure,'Tag','demoPanels_progress'), true);
playFrameBox = getpixelposition(findall(demoFigure,'Tag','demoPanels_playFrame'), true);
statusBox = getpixelposition(findobj(demoFigure,'Tag','demoPanels_label'), true);
assert(progressBox(2) >= playFrameBox(2) + playFrameBox(4) + 8, 'the progress bar is too close to Play');
assert(statusBox(2) >= progressBox(2) + progressBox(4) + 6, 'the status line is too close to the progress bar');
mainAxesBox = getpixelposition(findobj(demoFigure,'Type','axes'), true);
stripBox = getpixelposition(findall(demoFigure,'Tag','demoPanels_strip'));
assert(mainAxesBox(2) > stripBox(2) + stripBox(4), 'the plot axes reach into the control strip');
% The step icons are plainly smaller than the panel icons (Sean, T003):
% fewer dark pixels in a button of the same size
countDark = @(name) sum(sum(mean(get(findobj(demoFigure,'Tag',name),'CData'),3) < 0.5));
assert(countDark('demoPanels_nextPanel') >= 2*countDark('demoPanels_nextStep'), 'step icons are not plainly smaller than panel icons');
assert(countDark('demoPanels_previousPanel') >= 2*countDark('demoPanels_previousStep'));
% Play / Pause is the main button: in a frame with a thick border
playButton = findobj(demoFigure,'Tag','demoPanels_play');
assert(strcmp(get(get(playButton,'Parent'),'Tag'), 'demoPanels_playFrame'));
assert(get(get(playButton,'Parent'),'BorderWidth') >= 3);

% Drawn once
assert(1==drawCounter('2'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The step and panel buttons move back and forward
figNum = 20002;
titleString = sprintf('TEST case: The step and panel buttons move back and forward');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);

% From panel 1 (one step): step forward goes to panel 2, step 1
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
% Three more steps: panel 2, step 4; one more: panel 3, step 1
for ith_press = 1:3
    fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
end
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 4]));
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
% Step back from panel 3, step 1: the LAST step of panel 2
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 4]));
% Panel back: panel 1, step 1; again: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
% Step back at the very start: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
% Panel forward twice: panel 3; again: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
% Step forward to the last step, then once more: stays there
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 2]));

% Every move redraws from scratch: the axes hold only what the last draw
% made (one line)
assert(isscalar(findobj(findobj(demoFigure,'Type','axes'),'Type','line')));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The keyboard does what the buttons do
figNum = 20003;
titleString = sprintf('TEST case: The keyboard does what the buttons do');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
keyFcn = get(demoFigure, 'WindowKeyPressFcn');

keyFcn(demoFigure, struct('Key','downarrow'));   % next panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','rightarrow'));  % next step
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 2]));
keyFcn(demoFigure, struct('Key','leftarrow'));   % previous step
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','pagedown'));    % next panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
keyFcn(demoFigure, struct('Key','uparrow'));     % previous panel
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','x'));           % any other key: nothing
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
% Plus and minus change the speed (read from the typed character), not
% the place
keyFcn(demoFigure, struct('Key','equal','Character','+'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(1.5==state.PlaySpeed && isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
keyFcn(demoFigure, struct('Key','hyphen','Character','-'));
keyFcn(demoFigure, struct('Key','subtract','Character','-'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(abs(state.PlaySpeed-2/3) < 1E-12);
% The space bar plays (the loop is not running here, so it only marks it)
keyFcn(demoFigure, struct('Key','space'));
state = getappdata(demoFigure, 'demoPanelsState');
assert(state.IsPlaying);
% (playing: the pause icon, and the hover text says "Pause")
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_play'),'UserData'), 'pause'));
assert(startsWith(get(findobj(demoFigure,'Tag','demoPanels_play'),'TooltipString'), 'Pause'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Playing goes through every step once, then stops
figNum = 20004;
titleString = sprintf('TEST case: Playing goes through every step once, then stops');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, PlaySpeed=1000, WaitAtEnd=false, FigNum=figNum);

state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step && ~state.IsPlaying);
% Each step drawn once: panel 1 once, panel 2 four times, panel 3 twice
assert(1==drawCounter('1') && 4==drawCounter('2') && 2==drawCounter('3'));
% Play from the very end starts again at the first panel
fcn_INTERNAL_press(demoFigure, 'demoPanels_play');
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The figure is found by its Tag and reused
figNum = 20005;
titleString = sprintf('TEST case: The figure is found by its Tag and reused');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
firstFigure = fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_tag', AutoPlay=false, WaitAtEnd=false);
secondFigure = fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_tag', AutoPlay=false, WaitAtEnd=false);
assert(firstFigure==secondFigure);
assert(isscalar(findobj(groot,'Type','figure','Tag','test_demoPanels_tag')));
% Cleared before reuse: still eight buttons, not sixteen
assert(8==numel(findobj(secondFigure,'Style','pushbutton')));
close(secondFigure);

%% TEST case: Seconds may be given per step
figNum = 20006;
titleString = sprintf('TEST case: Seconds may be given per step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
panels(2).Seconds = [0.1 0.2 0.3 0.4];
demoFigure = fcn_VD_demoPanels(panels, PlaySpeed=1000, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step);

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Wrong panels and options are errors
figNum = 20007;
titleString = sprintf('TEST case: Wrong panels and options are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); close(figNum);

drawCounter = containers.Map('KeyType','char','ValueType','double');
goodPanels = fcn_INTERNAL_threePanels(drawCounter);
badCases = {
    {struct('Lines',{{'x'}})},                      'VD:demoPanels:badPanels';  % fields missing
    {fcn_INTERNAL_setField(goodPanels,1,'Nsteps',0)}, 'VD:demoPanels:badPanels';  % no steps
    {fcn_INTERNAL_setField(goodPanels,2,'Seconds',[1 2])}, 'VD:demoPanels:badPanels'; % wrong number of Seconds
    {fcn_INTERNAL_setField(goodPanels,1,'DrawFcn','draw')}, 'VD:demoPanels:badPanels'; % not a function
    {goodPanels, 'StartPanel', 4},                  'VD:demoPanels:badOption';  % past the last panel
    {goodPanels, 'PlaySpeed', 0},                   'VD:demoPanels:badOption'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VD_demoPanels(badCases{ith_case,1}{:}, 'AutoPlay', false, 'WaitAtEnd', false, 'FigNum', figNum);
    catch ME
        flag_errored = true;
        assert(strcmp(ME.identifier, badCases{ith_case,2}));
    end
    assert(flag_errored);
end
close all;

% Make sure plot did NOT stay open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: Slower and faster change the speed without pausing
figNum = 20008;
titleString = sprintf('TEST case: Slower and faster change the speed without pausing');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
speedHandle = findobj(demoFigure,'Tag','demoPanels_speed');
assert(strcmp(get(speedHandle,'String'), '1.0x'));

% Faster: up the ladder 1, 1.5, 2, 3, 4, and it stays at 4
expectedSpeeds = [1.5 2 3 4 4];
for ith_press = 1:numel(expectedSpeeds)
    fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
    state = getappdata(demoFigure, 'demoPanelsState');
    assert(expectedSpeeds(ith_press)==state.PlaySpeed);
end
assert(strcmp(get(speedHandle,'String'), '4.0x'));
% Slower: down to 0.25, and it stays there
for ith_press = 1:10
    fcn_INTERNAL_press(demoFigure, 'demoPanels_slower');
end
state = getappdata(demoFigure, 'demoPanelsState');
assert(0.25==state.PlaySpeed);
assert(strcmp(get(speedHandle,'String'), '0.25x'));
% The place did not move, nothing was redrawn, and playing was not changed
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]) && ~state.IsPlaying);
assert(1==drawCounter('2'));
% While playing, a speed change does not pause
fcn_INTERNAL_press(demoFigure, 'demoPanels_play');
fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
state = getappdata(demoFigure, 'demoPanelsState');
assert(state.IsPlaying && abs(state.PlaySpeed-1/3) < 1E-12);
% A speed off the ladder (as a test's 1000) moves to the nearest rung
demoFigure = fcn_VD_demoPanels(panels, PlaySpeed=1000, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
fcn_INTERNAL_press(demoFigure, 'demoPanels_slower');
state = getappdata(demoFigure, 'demoPanelsState');
assert(4==state.PlaySpeed);

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Tiles a step makes are cleared before the next step
figNum = 20009;
titleString = sprintf('TEST case: Tiles a step makes are cleared before the next step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
% Panel 2 draws its steps as two tiles, hiding the main axes
panels(2).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawTiles(axesHandle, stepIndex);
demoFigure = fcn_VD_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
mainAxes = state.Axes;
assert(2==numel(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
assert(strcmp(get(mainAxes,'Visible'),'off'));
% The next step of the same panel: still two tiles, not four
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(2==numel(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
% The next panel draws into the main axes: no tiles, main axes shown
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(isempty(findall(demoFigure,'Type','axes','Tag','demoPanels_tile')));
assert(strcmp(get(mainAxes,'Visible'),'on'));
assert(~isempty(get(mainAxes,'Children')));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Close, q and Escape close the figure
figNum = 20010;
titleString = sprintf('TEST case: Close, q and Escape close the figure');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
% The Close button is the last of the eight, and closes the figure
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_close'),'UserData'), 'close')); % the cross icon
assert(startsWith(get(findobj(demoFigure,'Tag','demoPanels_close'),'TooltipString'), 'Close'));
fcn_INTERNAL_press(demoFigure, 'demoPanels_close');
assert(~ishghandle(demoFigure));
% The q key closes it
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
keyFcn = get(demoFigure, 'WindowKeyPressFcn');
keyFcn(demoFigure, struct('Key','q','Character','q'));
assert(~ishghandle(demoFigure));
% The Escape key closes it
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
keyFcn = get(demoFigure, 'WindowKeyPressFcn');
keyFcn(demoFigure, struct('Key','escape'));
assert(~ishghandle(demoFigure));

% Make sure plot did NOT stay open
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

%% TEST case: The progress bar shows the place, and a click jumps to a step
figNum = 20011;
titleString = sprintf('TEST case: The progress bar shows the place, and a click jumps to a step');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter); % 1, 4 and 2 steps: 7 in all
demoFigure = fcn_VD_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
progressAxes = findall(demoFigure,'Tag','demoPanels_progress');
assert(isscalar(progressAxes) && strcmp(get(progressAxes,'HandleVisibility'),'off'));
assert(isequal(get(progressAxes,'XLim'), [0 7]));
% Panel 2, step 1 is step 2 of 7: the marker box is centered on its dot
% (x = 1.5), and two dots (steps 1 and 2) are black, five grey
markerBox = findall(progressAxes,'Tag','demoPanels_progressMarker');
markerPosition = get(markerBox,'Position');
assert(abs(markerPosition(1) + markerPosition(3)/2 - 1.5) < 1E-9, 'the marker box is not on the current step''s dot');
dotLines = findall(progressAxes,'Type','line','Marker','o');
blackDots = dotLines(arrayfun(@(dotLine) isequal(get(dotLine,'MarkerFaceColor'), [0 0 0]), dotLines));
assert(isequal(get(blackDots,'XData'), [0.5 1.5]));
% A tick between panels: after steps 1 and 5
tickLines = findall(progressAxes,'Type','line','Marker','none');
tickXs = sort(arrayfun(@(tickLine) tickLine.XData(1), tickLines));
assert(isequal(tickXs(:)', [1 5]));
% A click at x = 5.3 (inside step 6) jumps to panel 3, step 1, paused (a
% click's event data carries its point as IntersectionPoint)
clickFcn = get(progressAxes,'ButtonDownFcn');
clickFcn(progressAxes, struct('IntersectionPoint', [5.3 0.5 0]));
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 1]));
state = getappdata(demoFigure, 'demoPanelsState');
assert(~state.IsPlaying);
markerPosition = get(findall(progressAxes,'Tag','demoPanels_progressMarker'),'Position');
assert(abs(markerPosition(1) + markerPosition(3)/2 - 5.5) < 1E-9);
% A click past either end goes to the first or last step
clickFcn(progressAxes, struct('IntersectionPoint', [-3 0.5 0]));
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 1]));
clickFcn(progressAxes, struct('IntersectionPoint', [99 0.5 0]));
assert(isequal(fcn_INTERNAL_where(demoFigure), [3 2]));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: A demo menu's session speed carries from demo to demo
figNum = 20012;
titleString = sprintf('TEST case: A demo menu''s session speed carries from demo to demo');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
% For automatic testing only: what fcn_VD_demoMenu sets while it is
% open, here at 2x
setappdata(groot, 'demoPanelsSessionSpeed', 2);
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
assert(2==state.PlaySpeed, 'the demo did not start at the session speed');
assert(strcmp(get(findobj(demoFigure,'Tag','demoPanels_speed'),'String'), '2.0x'));
% A speed change is written back, for the next demo
fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
assert(3==getappdata(groot, 'demoPanelsSessionSpeed'));
% A PlaySpeed given to the call wins over the session's
demoFigure = fcn_VD_demoPanels(panels, PlaySpeed=1000, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
assert(1000==state.PlaySpeed);
% With no menu session, the default 1.0x
rmappdata(groot, 'demoPanelsSessionSpeed');
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
assert(1==state.PlaySpeed);
fcn_INTERNAL_press(demoFigure, 'demoPanels_faster');
assert(~isappdata(groot, 'demoPanelsSessionSpeed'), 'a speed change made a session speed with no menu open');

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: The plot box stays put when a legend appears
figNum = 20013;
titleString = sprintf('TEST case: The plot box stays put when a legend appears');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Panel 1 draws no legend; panel 2 adds a long legend outside the axes
panels = struct('Lines', {{'No legend'}, {'A long legend outside the axes'}}, 'Nsteps', {1, 1}, 'Seconds', {0.5, 0.5}, ...
    'DrawFcn', {@(axesHandle, stepIndex) fcn_INTERNAL_drawWithLegend(axesHandle, false), ...
    @(axesHandle, stepIndex) fcn_INTERNAL_drawWithLegend(axesHandle, true)});
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
state = getappdata(demoFigure, 'demoPanelsState');
boxWithoutLegend = get(state.Axes, 'InnerPosition');
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(~isempty(findobj(demoFigure, 'Type', 'legend')), 'panel 2 drew no legend');
boxWithLegend = get(state.Axes, 'InnerPosition');
assert(max(abs(boxWithLegend - boxWithoutLegend)) < 1E-9, 'the plot box moved when the legend appeared');
% The plot box is centered, and the legend sits below it, centered
% (Sean, Q057 A)
assert(abs(boxWithLegend(1) + boxWithLegend(3)/2 - 0.5) < 1E-9, 'the plot box is not centered');
legendBox = get(findobj(demoFigure, 'Type', 'legend'), 'Position');
assert(legendBox(2) + legendBox(4) < boxWithLegend(2), 'the legend is not below the plot box');
assert(abs(legendBox(1) + legendBox(3)/2 - 0.5) < 0.01, 'the legend is not centered');
assert(strcmp(get(findobj(demoFigure, 'Type', 'legend'), 'Orientation'), 'horizontal'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: Marks in a long animation show on the bar, and a click near one lands on it
figNum = 20014;
titleString = sprintf('TEST case: Marks in a long animation show on the bar, and a click near one lands on it');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% Panel 1 is one still step; panel 2 a 200-frame animation with marks at
% frames 40, 100 and 160 (steps 41, 101 and 161 of the whole demo)
panels = struct('Lines', {{'A still'}, {'A long animation'}}, 'Nsteps', {1, 200}, 'Seconds', {0.5, 0.02}, ...
    'DrawFcn', {@(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0), ...
    @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0.002*stepIndex)}, ...
    'Marks', {[], [40 100 160]});
demoFigure = fcn_VD_demoPanels(panels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
progressAxes = findall(demoFigure,'Tag','demoPanels_progress');
% Three marks, at x = step - 0.5
markLines = findall(progressAxes,'Tag','demoPanels_progressMark');
markXs = sort(arrayfun(@(markLine) markLine.XData(1), markLines));
assert(isequal(markXs(:)', [40.5 100.5 160.5]), 'the marks are not at their steps');
% 201 steps on a bar a few hundred pixels wide: no dot per step
assert(isempty(findall(progressAxes,'Type','line','Marker','o')), 'a long animation still shows a dot per step');
% A click 2 steps (a few pixels) from the middle mark lands exactly on it,
% paused
clickFcn = get(progressAxes,'ButtonDownFcn');
clickFcn(progressAxes, struct('IntersectionPoint', [102.4 0.5 0]));
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 100]), 'a click near a mark did not land on it');
state = getappdata(demoFigure, 'demoPanelsState');
assert(~state.IsPlaying);
% A click far from every mark goes to the step under it, as before
clickFcn(progressAxes, struct('IntersectionPoint', [130.2 0.5 0]));
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 130]), 'a click away from the marks did not go to the step under it');
% Marks outside a panel's steps are an error
badPanels = panels;
badPanels(2).Marks = [0 300];
errorID = '';
try
    fcn_VD_demoPanels(badPanels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
catch thisError
    errorID = thisError.identifier;
end
assert(strcmp(errorID, 'VD:demoPanels:badPanels'), 'marks outside the steps were not an error');

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));


%% TEST case: An InPlace panel moves what it drew, and keeps real time
figNum = 20015;
titleString = sprintf('TEST case: An InPlace panel moves what it drew, and keeps real time');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

% 100 steps of 0.02 s, each made to take 0.05 s: only by skipping steps can
% the panel end after 2 s. The Map counts the first draws and the moves
moveCounter = containers.Map({'drawn', 'moved'}, {0, 0});
panels = struct('Lines', {{'A dot that moves'}, {'A still'}}, 'Nsteps', {100, 1}, 'Seconds', {0.02, 0}, ...
    'DrawFcn', {@(axesHandle, stepIndex) fcn_INTERNAL_moveDot(axesHandle, stepIndex, 0.05, moveCounter), ...
    @(axesHandle, stepIndex) fcn_INTERNAL_drawSquare(axesHandle, 0)}, 'InPlace', {true, []});
startTime = tic;
demoFigure = fcn_VD_demoPanels(panels, WaitAtEnd=false, FigNum=figNum);
secondsPlayed = toc(startTime);
assert(isequal(fcn_INTERNAL_where(demoFigure), [2 1]));
assert(moveCounter('drawn') == 1, 'the panel was drawn %d times, not once', moveCounter('drawn'));
assert(moveCounter('moved') < 60, 'no steps were skipped');
assert(secondsPlayed > 1.9 && secondsPlayed < 5, 'it played in %.1f s, not about 2 s', secondsPlayed);
% Stepping back into it draws it anew, once; a step within it only moves the
% dot, and the title gives the step
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
fcn_INTERNAL_press(demoFigure, 'demoPanels_previousStep');
assert(moveCounter('drawn') == 2);
assert(isequal(fcn_INTERNAL_where(demoFigure), [1 99]));
assert(contains(strjoin(cellstr(get(findall(demoFigure,'Tag','demoPanels_goal'),'String'))), 'step 99 of 100'));
dotHandle = findall(demoFigure, 'Tag', 'test_dot');
assert(isscalar(dotHandle) && dotHandle.XData == 99);
% A new figure size draws it anew
set(demoFigure, 'Position', get(demoFigure, 'Position') + [0 0 100 0]);
drawnow;
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextStep');
assert(moveCounter('drawn') == 3);
% One time per step is an error for such a panel
badPanels = panels;
badPanels(1).Seconds = 0.02*ones(1,100);
errorID = '';
try
    fcn_VD_demoPanels(badPanels, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
catch thisError
    errorID = thisError.identifier;
end
assert(strcmp(errorID, 'VD:demoPanels:badPanels'));

% Make sure plot opened up
assert(~isempty(findobj(demoFigure,'Type','axes')));

%% TEST case: A new figure takes the size asked for
figNum = 20016;
titleString = sprintf('TEST case: A new figure takes the size asked for');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

panels = fcn_INTERNAL_threePanels(containers.Map('KeyType','char','ValueType','double'));
demoFigure = fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_size', FigureSize=[800 730], AutoPlay=false, WaitAtEnd=false);
newPosition = get(demoFigure, 'Position');
screenSize = get(groot, 'ScreenSize');
assert(newPosition(3) <= 800 && newPosition(3) >= 760 && newPosition(4) <= 730 && newPosition(4) >= 720);
assert(any(screenSize(3:4) < [840 850]) || isequal(newPosition(3:4), [800 730]));
close(demoFigure);

%% TEST case: A panel can have a name of its own
figNum = 20017;
titleString = sprintf('TEST case: A panel can have a name of its own');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

panels = fcn_INTERNAL_threePanels(containers.Map('KeyType','char','ValueType','double'));
[panels.Name] = deal('1', '2a', []);
demoFigure = fcn_VD_demoPanels(panels, StartPanel=2, AutoPlay=false, WaitAtEnd=false, FigNum=figNum);
labelNow = @() get(findobj(demoFigure, 'Tag', 'demoPanels_label'), 'String');
assert(startsWith(labelNow(), 'Panel 2a (2 of 3), step 1 of'));
assert(contains(strjoin(cellstr(get(findall(demoFigure,'Tag','demoPanels_goal'),'String'))), 'Panel 2a (2 of 3), step 1 of'));
fcn_INTERNAL_press(demoFigure, 'demoPanels_nextPanel');
assert(startsWith(labelNow(), 'Panel 3 of 3, step 1 of'));               % no name: the plain number
close(demoFigure);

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
% This function exists to show a figure, so it always makes one: an empty
% FigNum means "the figure with this Tag"
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);

drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_fast', PlaySpeed=1000, WaitAtEnd=false, FigNum=[]);
assert(strcmp(get(demoFigure,'Tag'),'test_demoPanels_fast'));
close(demoFigure);

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);

% FigNum=-1 skips the input checks; the panels are still shown
drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);
demoFigure = fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_fast', PlaySpeed=1000, WaitAtEnd=false, FigNum=-1);
state = getappdata(demoFigure, 'demoPanelsState');
assert(3==state.Panel && 2==state.Step);
close(demoFigure);

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);

Niterations = 5;
drawCounter = containers.Map('KeyType','char','ValueType','double');
panels = fcn_INTERNAL_threePanels(drawCounter);

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_speed', PlaySpeed=1000, WaitAtEnd=false, FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_VD_demoPanels(panels, FigureTag='test_demoPanels_speed', PlaySpeed=1000, WaitAtEnd=false, FigNum=-1);
end
fast_method = toc(fastTimer);
close(findobj(groot,'Type','figure','Tag','test_demoPanels_speed'));

% Plot results as bar chart
speedFigure = figure(373737);
clf(speedFigure);
speedAxes = axes(speedFigure);
hold(speedAxes, 'on');
barLabels = {'Normal mode','Fast mode (FigNum=-1)'};
X = categorical(barLabels);
X = reordercats(X,barLabels); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method]*1000/Niterations;
bar(speedAxes, X, Y)
ylabel(speedAxes, 'Execution time (Milliseconds)')
fprintf(1,'Average time per call (ms): normal %.3f, fast mode %.3f\n',Y(1),Y(2));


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
% (none yet)

%% Fail conditions
if 1==0

    %% Fails because a panel has no DrawFcn
    badPanels.Lines = {'no drawing function'};
    badPanels.Nsteps = 1;
    badPanels.Seconds = 1;
    fcn_VD_demoPanels(badPanels);

    %% Fails because StartPanel is past the last panel
    goodPanels.Lines = {'one panel'};
    goodPanels.Nsteps = 1;
    goodPanels.Seconds = 1;
    goodPanels.DrawFcn = @(axesHandle, stepIndex) {};
    fcn_VD_demoPanels(goodPanels, StartPanel=2);

    %% Fails because the option name is misspelled
    fcn_VD_demoPanels(goodPanels, Start=1);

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

%% fcn_INTERNAL_drawSquare
function stepLines = fcn_INTERNAL_drawSquare(axesHandle, cut)
% A 1 x 1 square with every wall moved in by cut, and the original square
% in gray
plot(axesHandle, [0 1 1 0 0], [0 0 1 1 0], '-', 'Color', [0.7 0.7 0.7]);
fill(axesHandle, cut + (1-2*cut)*[0 1 1 0], cut + (1-2*cut)*[0 0 1 1], [0.7 0.82 0.95]);
axis(axesHandle, 'equal');
axis(axesHandle, [-0.1 1.1 -0.1 1.1]);
stepLines = {sprintf('Cut %.2f', cut)};
end % Ends fcn_INTERNAL_drawSquare

%% fcn_INTERNAL_threePanels
function panels = fcn_INTERNAL_threePanels(drawCounter)
% Three panels of 1, 4 and 2 steps. Each draw adds 1 to drawCounter (a
% containers.Map, so the count is kept between calls) under the panel's
% number, draws one line, and returns one step line.
stepCounts = [1 4 2];
panelNames = {'Panel one','Panel two','Panel three'};
for ith_panel = 1:3
    panels(ith_panel).Lines = panelNames(ith_panel); %#ok<AGROW>
    panels(ith_panel).Nsteps = stepCounts(ith_panel); %#ok<AGROW>
    panels(ith_panel).Seconds = 0.5; %#ok<AGROW>
    panels(ith_panel).DrawFcn = @(axesHandle, stepIndex) fcn_INTERNAL_drawCounted(axesHandle, stepIndex, ith_panel, drawCounter); %#ok<AGROW>
end
end % Ends fcn_INTERNAL_threePanels

%% fcn_INTERNAL_drawCounted
function stepLines = fcn_INTERNAL_drawCounted(axesHandle, stepIndex, panelIndex, drawCounter)
% Counts the draw, draws one line with stepIndex points, says what it drew
% (A containers.Map is a handle: the caller sees the new count, although
% Code Analyzer reads these lines as unused assignments)
panelKey = sprintf('%.0f', panelIndex);
if isKey(drawCounter, panelKey)
    drawCounter(panelKey) = drawCounter(panelKey) + 1; %#ok<NASGU>
else
    drawCounter(panelKey) = 1; %#ok<NASGU>
end
plot(axesHandle, 1:stepIndex+1, panelIndex*ones(1,stepIndex+1), '.-');
stepLines = {sprintf('drawn: panel %.0f, step %.0f', panelIndex, stepIndex)};
end % Ends fcn_INTERNAL_drawCounted

%% fcn_INTERNAL_moveDot
function stepLines = fcn_INTERNAL_moveDot(axesHandle, stepIndex, secondsToDraw, moveCounter)
% Draws a dot when there is none yet, else moves it to stepIndex; takes
% secondsToDraw, and counts what it did
dotHandle = getappdata(axesHandle, 'demoPanels_held');
if isempty(dotHandle)
    dotHandle = plot(axesHandle, stepIndex, 0, 'o', 'Tag', 'test_dot');
    setappdata(axesHandle, 'demoPanels_held', dotHandle);
    moveCounter('drawn') = moveCounter('drawn') + 1; %#ok<NASGU>
else
    set(dotHandle, 'XData', stepIndex);
    moveCounter('moved') = moveCounter('moved') + 1; %#ok<NASGU>
    pause(secondsToDraw);
end
stepLines = {};
end % Ends fcn_INTERNAL_moveDot

%% fcn_INTERNAL_drawTiles
function stepLines = fcn_INTERNAL_drawTiles(axesHandle, stepIndex)
% Hides the main axes and draws two tiles side by side in its place, each
% tagged 'demoPanels_tile' so the navigator clears them
set(axesHandle, 'Visible', 'off');
demoFigure = ancestor(axesHandle, 'figure');
mainPosition = get(axesHandle, 'Position');
for ith_tile = 1:2
    tilePosition = [mainPosition(1) + (ith_tile-1)*mainPosition(3)/2, mainPosition(2), 0.45*mainPosition(3), mainPosition(4)];
    tileAxes = axes(demoFigure, 'Units', 'normalized', 'Position', tilePosition, 'Tag', 'demoPanels_tile');
    hold(tileAxes, 'on'); % without hold, plot resets the axes and its Tag
    plot(tileAxes, 1:stepIndex+1, ith_tile*ones(1,stepIndex+1), '.-');
end
stepLines = {sprintf('drawn: two tiles, step %.0f', stepIndex)};
end % Ends fcn_INTERNAL_drawTiles

%% fcn_INTERNAL_drawWithLegend
function stepLines = fcn_INTERNAL_drawWithLegend(axesHandle, flagLegend)
% A line, and (if asked) a legend with a long entry
plot(axesHandle, [0 1], [0 1], 'b-', 'DisplayName', 'A line with a long legend entry, to test the space it takes');
axis(axesHandle, [0 1 0 1]);
if flagLegend
    legend(axesHandle);
end
stepLines = {};
end % Ends fcn_INTERNAL_drawWithLegend

%% fcn_INTERNAL_press
function fcn_INTERNAL_press(demoFigure, buttonTag)
% Presses a button by calling its callback, as a click would
buttonHandle = findobj(demoFigure, 'Tag', buttonTag);
buttonCallback = get(buttonHandle, 'Callback');
buttonCallback(buttonHandle, []);
end % Ends fcn_INTERNAL_press

%% fcn_INTERNAL_where
function panelAndStep = fcn_INTERNAL_where(demoFigure)
% The panel and step shown, as [panel step]
state = getappdata(demoFigure, 'demoPanelsState');
panelAndStep = [state.Panel state.Step];
end % Ends fcn_INTERNAL_where

%% fcn_INTERNAL_setField
function panels = fcn_INTERNAL_setField(panels, panelIndex, fieldName, newValue)
% A copy of the panels with one field of one panel changed
panels(panelIndex).(fieldName) = newValue;
end % Ends fcn_INTERNAL_setField
