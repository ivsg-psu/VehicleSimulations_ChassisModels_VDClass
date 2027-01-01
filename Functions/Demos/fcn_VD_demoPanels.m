function demoFigure = fcn_VD_demoPanels(panels, options)
% fcn_VD_demoPanels
% Shows a demo as a list of panels in one figure, with buttons along the
% bottom to go back and forward through them. A panel is one step of the
% demo's story (the goal, the setup, step 1, ...); it may have several
% steps of its own (the frames of an animation). Each panel is drawn from
% scratch by its own drawing function, so any panel, at any step, can be
% shown again. Two lines of text across the top of the figure give the
% demo's goal with "Panel 3 of 9, step 7 of 52" (bold), then the panel's
% narration (wrapped to the figure's width), so a screenshot, or a
% sentence in an explanation file, can name the exact place.
%
% Every demo in a repo's DemoScripts folder plays through this function,
% so all demos look and work the same. Another repo copies it renamed
% fcn_<Repo>_demoPanels, with its error IDs and debug flags renamed too,
% so copies in two repos never shadow each other on the path.
%
% The demo starts playing: it moves on by itself, showing each step for
% the time the panel asks for. The controls sit in a shaded strip along
% the bottom, under a dark line, so the plot never meets them (layout L3):
%   - a status line (panel, step, playing or paused);
%   - a progress bar: a dot per step, a tick between panels, darker up to
%     the current step, a clear box on it; a click jumps to that step;
%   - centered under the plot, back one step, Play / Pause (framed, the
%     main button), forward one step, with back one panel and forward one
%     panel set apart on either side;
%   - under Play, small slower and faster buttons beside the speed (1.0x);
%   - Close, always at the bottom right.
% The buttons show standard media icons; hovering over one shows its
% words. Any click on a step or panel button pauses the playing; Play
% goes on from where the reader is. Slower and faster change the playing
% speed (0.25x to 4x) without pausing. Close (or the q or Escape
% key) closes the figure and ends the demo. The keyboard does the rest
% too: left and right arrows step, up and down arrows (or page up and
% page down) change panel, the space bar plays or pauses, minus and plus
% play slower and faster. At the end it waits until the figure is closed.
%
% In a hidden run (MATLAB started with -batch, or a hidden figure) it
% plays every panel through once, leaves the figure open, and returns.
%
% FORMAT:
%
%       demoFigure = fcn_VD_demoPanels(panels, ...
%           (Goal=goal), (FigureTag=figureTag), (StartPanel=startPanel), ...
%           (AutoPlay=autoPlay), (PlaySpeed=playSpeed), (WaitAtEnd=waitAtEnd), ...
%           (FigureSize=figureSize), (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      panels: a structure array, one element per panel, in order, with the
%      fields
%         Lines    - the panel's narration: a cell array of lines of text,
%                    shown at the top of the figure under the goal
%         Nsteps   - how many steps the panel has: 1 for a still picture,
%                    one per frame for an animation
%         Seconds  - how long each step is shown while playing: one number
%                    for every step, or one per step (Nsteps of them)
%         DrawFcn  - a function handle, called as
%                       stepLines = DrawFcn(axesHandle, stepIndex)
%                    It draws the panel at that step into axesHandle,
%                    which has been cleared (all its children deleted, no
%                    legend, no colour bar) and has "hold on". It sets its
%                    own axis limits. Its plot box is centered and held in
%                    place: a legend it makes, legend(axesHandle), is moved
%                    to a band under the plot, centered, in one or two
%                    rows, so the plot never moves when it appears. It returns a cell array of extra
%                    narration lines for that step ({} for none), for
%                    example {'Now at cut 0.50 m'}, shown under the
%                    panel's Lines.
%                    A step that needs several plots side by side (tiles)
%                    may hide axesHandle and make its own axes in the
%                    figure, ancestor(axesHandle,'figure'), each with the
%                    Tag 'demoPanels_tile'. Before the next step is drawn,
%                    every axes with that Tag is deleted and axesHandle is
%                    shown again. Put each tile on "hold on" before
%                    plotting into it: a plot into axes without hold
%                    resets them, Tag included, and the tile then stays.
%         Marks    - (optional field) the steps of this panel worth jumping
%                    to, as step numbers (for example the frames of a
%                    continuous animation where something changes). Each
%                    shows on the progress bar as a blue tick with a small
%                    triangle above it, and a click within 8 pixels of one
%                    lands exactly on it. [] or a missing field for none.
%                    A panel whose steps sit closer than 5 pixels apart on
%                    the bar shows no dot per step, so a long animation's
%                    bar reads as one smooth bar.
%                    While playing, the time spent drawing a step counts
%                    toward its Seconds. For a smooth animation keep each
%                    frame quick: a legend costs about 60 ms to build
%                    (measured, hidden), so an animation's frames are
%                    best drawn without one (label things in the plot,
%                    and give the legend in a still panel before it).
%         InPlace  - (optional field) true for an animation that must keep
%                    real time. Within such a panel nothing is deleted from
%                    one step to the next: DrawFcn draws everything at the
%                    first step it is asked for, keeps the handles with
%                       setappdata(axesHandle, 'demoPanels_held', handles)
%                    and after that only moves them;
%                       getappdata(axesHandle, 'demoPanels_held')
%                    is [] whenever it must draw anew. Seconds is then one
%                    number. While playing, steps are skipped when the
%                    computer cannot draw them all, so the motion never
%                    falls behind the clock, and the step count and progress
%                    bar are refreshed 4 times per second. [] or a missing
%                    field for false.
%         Name     - (optional field) the panel's own name, such as '11a', for
%                    demos whose panels have steps with letters. The count then
%                    reads "Panel 11a (14 of 27)". [] or a missing field for the
%                    plain number.
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      Goal: the demo's goal, the first (bold) line at the top of the
%      figure, before the panel and step count. Default is '' (the count
%      only).
%
%      FigureTag: the Tag of the demo's figure. If a figure with this Tag
%      is open, it is reused (cleared); otherwise a new one is made.
%      Default is 'fcn_VD_demoPanels'.
%
%      StartPanel: the panel to open at. Default is 1. (A demo script
%      passes on a variable demoStartPanel the reader has set, so that an
%      explanation file can say "run with demoStartPanel = 4".)
%
%      AutoPlay: true to start playing, false to open paused at the first
%      step of StartPanel. Default is true.
%
%      PlaySpeed: how much faster than the panels' Seconds to play: 2
%      halves every pause, 1000 plays with almost no pause (for tests).
%      Default is 1. The slower and faster buttons move it along the
%      ladder 0.25, 0.33, 0.5, 0.67, 1, 1.5, 2, 3, 4. While a demo menu
%      (fcn_VD_demoMenu) is open, a demo left at the default starts
%      at the speed last set in that menu session, and its speed changes
%      carry to the next demo run from the menu.
%
%      WaitAtEnd: true to wait, after playing, until the reader closes the
%      figure (the reader can still step back and forward meanwhile);
%      false to return once playing stops. In a hidden run it never waits.
%      Default is true.
%
%      FigureSize: [width height] in pixels of a new figure. Default is
%      [760 720]. A screen that is smaller gets a smaller figure.
%
%      FigNum: a figure number to use instead of the figure found by
%      FigureTag. Default is [] (use FigureTag). If set to -1, skips any
%      input checking or debugging (the panels are still shown, which is
%      what this function is for).
%
% OUTPUTS:
%
%      demoFigure: the handle of the demo's figure (deleted if the reader
%      closed it). While it is open, its application data
%      'demoPanelsState' holds the panel and step shown (fields Panel,
%      Step, IsPlaying, PlaySpeed); the buttons have the Tags
%      'demoPanels_previousPanel', 'demoPanels_previousStep',
%      'demoPanels_slower', 'demoPanels_play', 'demoPanels_faster',
%      'demoPanels_nextStep', 'demoPanels_nextPanel', 'demoPanels_close',
%      the speed between slower and faster the Tag 'demoPanels_speed',
%      the status line the Tag 'demoPanels_label', the progress bar (an
%      axes with HandleVisibility 'off', found with findall) the Tag
%      'demoPanels_progress', and its marker box the Tag
%      'demoPanels_progressMarker'; each icon button's UserData names its
%      icon (Play's is 'play' or 'pause'),
%      and the two text boxes at the top (annotations, found with
%      findall) the Tags 'demoPanels_goal' and 'demoPanels_narration', so
%      a test can press the buttons and read the result.
%
% DEPENDENCIES:
%
%      fcn_VD_demoIcon (this repo; nothing outside base MATLAB)
%
% EXAMPLES:
%
%       % A one-panel demo: a square that shrinks in 10 steps, half a
%       % second each. drawSquare is your own function: drawSquare(ax, k)
%       % draws the square at step k into the axes ax and returns {}.
%       panels.Lines = {'A square shrinking'};
%       panels.Nsteps = 10;
%       panels.Seconds = 0.5;
%       panels.DrawFcn = @(ax, k) drawSquare(ax, k);
%       fcn_VD_demoPanels(panels, Goal='Demo: a square');
%
%       See the script:
%       script_test_fcn_VD_demoPanels for a full test suite, and
%       the demos in DemoScripts (script_demo_Templates_measurePath, for
%       example).
%
% This function was written on 2026_12_14 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_14 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code in VertexSkeleton, as its demoPanels function: back and
%   % forward buttons, play and pause, a panel and step count, slower and
%   % faster buttons, and tiles (VertexSkeleton W024, W025)
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - copied into Templates as fcn_Templates_demoPanels, so every IVSG
%   % repo's demos can use it (VertexSkeleton's request W026; Templates
%   % W034, D023)
% - a Close button, and the q and Escape keys, close the figure and end
%   % the demo (Templates Q031)
% - the label says only "(playing)" or "(paused)", to leave room for the
%   % Close button
% - Play / Pause, the main button, sits in a frame with a thick dark-blue
%   % border, is slightly taller, and has bold text (Sean, T003, 01:20:
%   % "This is the main button in the demo, but that is not clear")
% - The buttons show standard media symbols, in the order Sean set (back
%   % one panel, back one step, Play / Pause, forward one step, forward
%   % one panel, slower, the speed, faster, Close), with their words in
%   % the hover text, for readers whose first language is not English
%   % (Sean, T003, 01:27). The speed shows between slower and faster
%   % ("1.0x"), no longer in the label. The step buttons' symbols are
%   % plainly smaller than the panel buttons' (9 and 16 point; Sean,
%   % T003, 01:30).
% - Layout L3 (D027, Sean's mockup review 01:46-02:10): a shaded control
%   % strip under a dark line, laid out in pixels and kept in place when
%   % the figure is resized; a status line; a progress bar that a click
%   % jumps along; the step and play trio centered under the plot, the
%   % panel buttons set apart; the speed row under Play; Close at the
%   % bottom right. Icons are drawn by fcn_VD_demoIcon, not taken
%   % from a font. A new figure opens 760 x 720 pixels.
% - The strip is 170 pixels tall (was 150, which put the progress bar on
%   % Play's frame; Sean, T003, 03:58)
% - The playing speed carries from one demo to the next run from the same
%   % demo menu, through the menu session's speed on groot (Sean, Q056 A)
% - The plot box is centered and held fixed (PositionConstraint
%   % 'innerposition'), and a demo's legend is placed in a band under the
%   % plot, horizontal and centered, in as few rows as fit (Location
%   % 'none', so MATLAB does not move the plot): the plot no longer jumps
%   % when the first legend appears, and stays centered (Sean, T003, 04:39;
%   % Q057 A)
% - An optional Marks field per panel: steps worth jumping to, shown as
%   % blue ticks on the progress bar; a click near one lands on it. The
%   % per-step dots are left out when closer than 5 pixels apart, so a
%   % continuous animation's bar is one smooth bar (Sean, 2026-12-16
%   % 12:38, the continuous-animation example; Templates W041)
% - While playing, the time spent drawing a step counts toward its
%   % Seconds, so an animation keeps its pace as long as drawing is
%   % quicker than Seconds (W041)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - copied into VDClass from Templates (release Templates_2026_12_16) as
%   % fcn_VD_demoPanels, with its error IDs and debug flags renamed, so
%   % every VDClass demo plays as panels (VDClass W109, D157). The code is
%   % otherwise unchanged; fixes go to Templates first.
% - closes the demo menu's "starting" window (Tag 'demoMenu_loading')
%   % when the demo's figure opens (VDClass W128, MF7 and MF11; to be
%   % reported to Templates, W112)
%
% 2026_12_29 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added the panel field InPlace, for animations that keep real time: the
%   % step's objects are moved, not drawn anew, and steps are skipped when
%   % drawing falls behind (VDClass W187; Sean, T030: "they still do not come
%   % close to realtime"; to be reported to Templates)
% - Added the FigureSize option, for panels with many plots (W187)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - Added the panel field Name, for panels with lettered steps (W157; to be
%   % reported to Templates)

% TO-DO:
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu
% - if the demo helpers grow into a small self-contained set, move them
%   % to their own repo (for example DemoHelper; Sean, Templates Q026)


% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments
    panels
    options.Goal = ''                             % First title line: the demo's goal
    options.FigureTag = 'fcn_VD_demoPanels' % Tag of the demo's figure
    options.StartPanel = 1                        % Panel to open at
    options.AutoPlay = true                       % Start playing
    options.PlaySpeed = 1                         % How much faster than Seconds to play
    options.WaitAtEnd = true                      % Wait for the reader to close the figure
    options.FigureSize = [760 720]                % Size of a new figure, pixels
    options.FigNum = []                           % Figure to use; [] by tag, -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % Flag to plot the results for debugging
    flag_check_inputs = 1; % Flag to perform input checking
    MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
    MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
    if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
        flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
        flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
    end
end

% flag_do_debug = 1;

if flag_do_debug % If debugging is on, print on entry/exit to the function
    st = dbstack; %#ok<*UNRCH>
    fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
    debug_figNum = 999978; %#ok<NASGU>
else
    debug_figNum = []; %#ok<NASGU>
end

%% check input arguments?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                   _
%  |_   _|                 | |
%    | |  _ __  _ __  _   _| |_ ___
%    | | | '_ \| '_ \| | | | __/ __|
%   _| |_| | | | |_) | |_| | |_\__ \
%  |_____|_| |_| .__/ \__,_|\__|___/
%              | |
%              |_|
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Inputs
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if 0==flag_max_speed
    if flag_check_inputs
        % The number of inputs and the option names are checked by the
        % arguments block above

        % Check the panels: a non-empty structure array with the four fields
        if ~isstruct(panels) || isempty(panels) || ~all(isfield(panels,{'Lines','Nsteps','Seconds','DrawFcn'}))
            error('VD:demoPanels:badPanels','panels must be a structure array with the fields Lines, Nsteps, Seconds and DrawFcn.');
        end
        for ith_panel = 1:numel(panels)
            thisPanel = panels(ith_panel);
            if ~iscell(thisPanel.Lines)
                error('VD:demoPanels:badPanels','panels(%.0f).Lines must be a cell array of lines of text.', ith_panel);
            end
            if ~isnumeric(thisPanel.Nsteps) || ~isscalar(thisPanel.Nsteps) || thisPanel.Nsteps<1 || thisPanel.Nsteps~=round(thisPanel.Nsteps)
                error('VD:demoPanels:badPanels','panels(%.0f).Nsteps must be a whole number, 1 or more.', ith_panel);
            end
            if ~isnumeric(thisPanel.Seconds) || any(thisPanel.Seconds<0) || ~(isscalar(thisPanel.Seconds) || numel(thisPanel.Seconds)==thisPanel.Nsteps)
                error('VD:demoPanels:badPanels','panels(%.0f).Seconds must be one number, 0 or more, or one per step.', ith_panel);
            end
            if ~isa(thisPanel.DrawFcn,'function_handle')
                error('VD:demoPanels:badPanels','panels(%.0f).DrawFcn must be a function handle.', ith_panel);
            end
            if fcn_INTERNAL_isInPlace(thisPanel) && ~isscalar(thisPanel.Seconds)
                error('VD:demoPanels:badPanels','panels(%.0f).Seconds must be one number, since the panel is InPlace.', ith_panel);
            end
            if isfield(thisPanel,'Marks') && ~isempty(thisPanel.Marks)
                if ~isnumeric(thisPanel.Marks) || any(thisPanel.Marks<1) || any(thisPanel.Marks>thisPanel.Nsteps) || any(thisPanel.Marks~=round(thisPanel.Marks))
                    error('VD:demoPanels:badPanels','panels(%.0f).Marks must be step numbers from 1 to %.0f (its Nsteps).', ith_panel, thisPanel.Nsteps);
                end
            end
        end

        % Check the options
        if ~(ischar(options.Goal) || isstring(options.Goal) || iscell(options.Goal))
            error('VD:demoPanels:badOption','The Goal option must be text.');
        end
        if ~isnumeric(options.StartPanel) || ~isscalar(options.StartPanel) || options.StartPanel<1 || options.StartPanel>numel(panels) || options.StartPanel~=round(options.StartPanel)
            error('VD:demoPanels:badOption','The StartPanel option must be a whole number from 1 to %.0f (the number of panels).', numel(panels));
        end
        if ~isnumeric(options.PlaySpeed) || ~isscalar(options.PlaySpeed) || options.PlaySpeed<=0
            error('VD:demoPanels:badOption','The PlaySpeed option must be one number above 0.');
        end
        if ~isnumeric(options.FigureSize) || numel(options.FigureSize)~=2 || any(options.FigureSize<200)
            error('VD:demoPanels:badOption','The FigureSize option must be [width height] in pixels, 200 or more each.');
        end
        if ~isscalar(options.AutoPlay) || ~isscalar(options.WaitAtEnd)
            error('VD:demoPanels:badOption','The AutoPlay and WaitAtEnd options must each be true or false.');
        end
    end
end

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The figure: by number if given, else the one with this demo's Tag
if ~isempty(options.FigNum) && ~isequal(options.FigNum,-1)
    demoFigure = figure(options.FigNum);
    set(demoFigure,'Tag',options.FigureTag);
else
    demoFigure = findobj(groot, 'Type', 'figure', 'Tag', options.FigureTag);
    if isempty(demoFigure)
        % A new figure is made taller than MATLAB's default, so the plot
        % keeps its room above the control strip
        defaultPosition = get(groot, 'DefaultFigurePosition');
        figureSize = options.FigureSize(:)';
        if ~isequal(figureSize, [760 720])
            % Room for the title bar and the taskbar
            screenSize = get(groot, 'ScreenSize');
            figureSize = min(figureSize, max(screenSize(3:4) - [40 120], [760 720]));
        end
        figureBottom = max(defaultPosition(2) + defaultPosition(4) - figureSize(2), 40);
        demoFigure = figure('Tag', options.FigureTag, 'Position', [defaultPosition(1) figureBottom figureSize]);
    else
        demoFigure = demoFigure(1);
        if strcmp(demoFigure.Visible, 'on')
            figure(demoFigure); % bring it to the front
        end
    end
end
clf(demoFigure);
% The demo menu's "starting" window, if one is open, has done its job: the
% demo's own window is here (VDClass MF7, MF11)
delete(findall(groot, 'Type', 'figure', 'Tag', 'demoMenu_loading'));
goalText = char(strjoin(cellstr(options.Goal), ' '));
set(demoFigure, 'Name', goalText, 'NumberTitle', 'off');

% Is anyone there to press the buttons? Not under -batch, nor with a
% hidden figure
flagHidden = batchStartupOptionUsed || strcmp(demoFigure.Visible, 'off');

% The axes, between the text at the top and the control strip at the
% bottom (fcn_INTERNAL_layout places them, and keeps them placed when the
% figure is resized)
demoAxes = axes(demoFigure, 'Units', 'normalized', 'OuterPosition', [0 0.3 1 0.5]);

% The control strip along the bottom, the text boxes at the top
progressAxes = fcn_INTERNAL_makeControls(demoFigure);

% Everything the callbacks need lives in the figure's application data
state.Panels = panels;
state.Goal = goalText;
state.Axes = demoAxes;
state.ProgressAxes = progressAxes;
state.Panel = options.StartPanel;
state.Step = 1;
state.IsPlaying = logical(options.AutoPlay);
% The playing speed: while a demo menu is open (fcn_VD_demoMenu),
% the menu session's speed, so a speed set in one demo carries to the
% next one run from the menu (Sean, Q056 A); a PlaySpeed given here other
% than the default 1 still wins
state.PlaySpeed = options.PlaySpeed;
if isequal(options.PlaySpeed, 1) && isappdata(groot, 'demoPanelsSessionSpeed')
    state.PlaySpeed = getappdata(groot, 'demoPanelsSessionSpeed');
end
state.ChangeCount = 0; % goes up whenever a button moves the reader
state.RenderedAt = []; % when the step shown was drawn (tic), set by fcn_INTERNAL_render
setappdata(demoFigure, 'demoPanelsState', state);
set(demoFigure, 'WindowKeyPressFcn', @(figureHandle, keyEvent) fcn_INTERNAL_keyPressed(figureHandle, keyEvent));
set(demoFigure, 'SizeChangedFcn', @(figureHandle, ~) fcn_INTERNAL_layout(figureHandle));
fcn_INTERNAL_layout(demoFigure);

fcn_INTERNAL_render(demoFigure);

% Play, and wait: the loop ends when the figure is closed, or when
% playing stops and there is no reason to wait
playClock = []; % for InPlace panels: when their playing started, and at which step
while ishghandle(demoFigure)
    state = getappdata(demoFigure, 'demoPanelsState');
    if state.IsPlaying
        % Show this step for its time, then move on, unless a button
        % moved the reader meanwhile (then the button has drawn already)
        % The time spent drawing this step counts toward its time, so a
        % fast animation keeps its pace (Seconds is then the time from
        % one frame to the next, as long as drawing takes less)
        countBefore = state.ChangeCount;
        secondsLeft = fcn_INTERNAL_secondsOf(state.Panels(state.Panel), state.Step)/state.PlaySpeed;
        if isfield(state, 'RenderedAt') && ~isempty(state.RenderedAt)
            secondsLeft = secondsLeft - toc(state.RenderedAt);
        end
        isInPlace = fcn_INTERNAL_isInPlace(state.Panels(state.Panel));
        if isInPlace
            % The clock starts anew in every panel, and after every button
            clockKey = [state.Panel state.ChangeCount state.PlaySpeed];
            if isempty(playClock) || ~isequal(playClock.Key, clockKey)
                playClock = struct('Key', clockKey, 'Start', tic, 'Step', state.Step);
            end
            stepsPerSecond = state.PlaySpeed/max(state.Panels(state.Panel).Seconds, 1E-6);
            secondsLeft = (state.Step + 1 - playClock.Step)/stepsPerSecond - toc(playClock.Start);
        end
        pause(max(secondsLeft, 0));
        if ~ishghandle(demoFigure)
            break
        end
        state = getappdata(demoFigure, 'demoPanelsState');
        if state.IsPlaying && state.ChangeCount==countBefore
            [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
            if isInPlace && nextPanel==state.Panel && ~flagPastEnd
                % Behind the clock: skip to the step that is due now
                stepDue = playClock.Step + floor(toc(playClock.Start)*stepsPerSecond);
                nextStep = min(max(nextStep, stepDue), state.Panels(state.Panel).Nsteps);
            end
            if flagPastEnd
                state.IsPlaying = false;
                setappdata(demoFigure, 'demoPanelsState', state);
                fcn_INTERNAL_updateControls(demoFigure);
            else
                state.Panel = nextPanel;
                state.Step = nextStep;
                setappdata(demoFigure, 'demoPanelsState', state);
                fcn_INTERNAL_render(demoFigure);
            end
        end
    else
        if flagHidden || ~options.WaitAtEnd
            break
        end
        % Paused or finished: wait for a button (Play wakes this up) or
        % for the figure to be closed
        uiwait(demoFigure);
    end
end

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Nothing more to plot: the panels are the plot

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function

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

%% fcn_INTERNAL_makeControls
function progressAxes = fcn_INTERNAL_makeControls(demoFigure)
% Makes the control strip (layout L3, D027): a dark line, then a shaded
% strip holding the status line, the progress bar, the buttons and the
% speed; fcn_INTERNAL_layout places them. The buttons show icons drawn by
% fcn_VD_demoIcon (standard media symbols, the same on every
% computer), so readers of any language know them; hovering over a button
% shows its words (Sean, T003). Each icon button's UserData names its
% icon, so a test can read which icon it shows.
stripColor = [0.91 0.91 0.91];
buttonColor = [0.97 0.97 0.97];
uipanel(demoFigure, 'Units', 'pixels', 'Position', [0 170 100 2], 'BorderType', 'none', ...
    'BackgroundColor', [0.37 0.37 0.37], 'Tag', 'demoPanels_separator');
strip = uipanel(demoFigure, 'Units', 'pixels', 'Position', [0 0 100 170], 'BorderType', 'none', ...
    'BackgroundColor', stripColor, 'Tag', 'demoPanels_strip');

% The status line (panel, step, playing or paused), centered
uicontrol(strip, 'Style', 'text', 'Units', 'pixels', 'Position', [20 108 60 20], 'String', '', ...
    'Tag', 'demoPanels_label', 'HorizontalAlignment', 'center', 'FontSize', 10, 'BackgroundColor', stripColor);

% The progress bar: an axes with nothing but its drawing; a click on it
% jumps to the nearest step. HandleVisibility 'off', so a demo's own
% findobj or gca never finds it.
progressAxes = axes(strip, 'Units', 'pixels', 'Position', [20 80 60 18], 'Visible', 'off', ...
    'PickableParts', 'all', 'HitTest', 'on', 'HandleVisibility', 'off', 'Tag', 'demoPanels_progress', ...
    'ButtonDownFcn', @(axesHandle, clickEvent) fcn_INTERNAL_progressClicked(axesHandle, clickEvent));
hold(progressAxes, 'on');

% The buttons: tag, icon, icon size in pixels, hover words, action. Step
% icons are drawn small and panel icons large (Sean, T003).
buttonSpecs = {
    'demoPanels_previousPanel', 'panelBack',    24, 'Back one panel (up arrow)',         'previousPanel';
    'demoPanels_previousStep',  'stepBack',     24, 'Back one step (left arrow)',        'previousStep';
    'demoPanels_play',          'pause',        28, 'Pause (space bar)',                 'play';
    'demoPanels_nextStep',      'stepForward',  24, 'Forward one step (right arrow)',    'nextStep';
    'demoPanels_nextPanel',     'panelForward', 24, 'Forward one panel (down arrow)',    'nextPanel';
    'demoPanels_slower',        'minus',        12, 'Play slower (minus key)',           'slower';
    'demoPanels_faster',        'plus',         12, 'Play faster (plus key)',            'faster';
    'demoPanels_close',         'close',        22, 'Close: end the demo (q or Escape)', 'close'};
for ith_button = 1:size(buttonSpecs,1)
    thisAction = buttonSpecs{ith_button,5};
    iconImage = fcn_VD_demoIcon(buttonSpecs{ith_button,2}, SizePixels=buttonSpecs{ith_button,3}, BackgroundColor=buttonColor);
    if strcmp(thisAction, 'play')
        % Play / Pause is the main button: it sits in a frame with a thick
        % dark-blue border (a pushbutton has no border width of its own)
        buttonParent = uipanel(strip, 'Units', 'pixels', 'Position', [20 44 60 44], ...
            'BorderType', 'line', 'BorderWidth', 3, 'HighlightColor', [0.05 0.27 0.49], ...
            'BackgroundColor', buttonColor, 'Tag', 'demoPanels_playFrame');
        buttonUnits = 'normalized';
        buttonPosition = [0 0 1 1];
    else
        buttonParent = strip;
        buttonUnits = 'pixels';
        buttonPosition = [20 20 30 30];
    end
    uicontrol(buttonParent, 'Style', 'pushbutton', 'Units', buttonUnits, 'Position', buttonPosition, ...
        'String', '', 'CData', iconImage, 'UserData', buttonSpecs{ith_button,2}, ...
        'BackgroundColor', buttonColor, 'Tag', buttonSpecs{ith_button,1}, ...
        'TooltipString', buttonSpecs{ith_button,4}, ...
        'Callback', @(buttonHandle, ~) fcn_INTERNAL_act(ancestor(buttonHandle,'figure'), thisAction));
end

% The speed, between the small minus and plus buttons (not a button)
uicontrol(strip, 'Style', 'text', 'Units', 'pixels', 'Position', [20 12 46 18], 'String', '1.0x', ...
    'Tag', 'demoPanels_speed', 'TooltipString', 'Playing speed', 'FontSize', 10, ...
    'HorizontalAlignment', 'center', 'BackgroundColor', stripColor);

% Both Play / Pause icons, kept so they are not drawn again at each step
playIcons.play = fcn_VD_demoIcon('play', SizePixels=28, BackgroundColor=buttonColor);
playIcons.pause = fcn_VD_demoIcon('pause', SizePixels=28, BackgroundColor=buttonColor);
setappdata(demoFigure, 'demoPanelsPlayIcons', playIcons);
% The goal (bold, one line) and the narration (wrapped to the figure's
% width) across the top. They are text boxes, not the axes' title, so a
% long line never runs into the plot, and they are kept when the figure is
% saved as a picture (the buttons are not).
annotation(demoFigure, 'textbox', [0.01 0.935 0.98 0.06], 'String', '', 'Tag', 'demoPanels_goal', ...
    'FontWeight', 'bold', 'FontSize', 11, 'EdgeColor', 'none', 'Interpreter', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FitBoxToText', 'off');
annotation(demoFigure, 'textbox', [0.01 0.80 0.98 0.135], 'String', '', 'Tag', 'demoPanels_narration', ...
    'FontSize', 10.5, 'EdgeColor', 'none', 'Interpreter', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FitBoxToText', 'off');
end % Ends fcn_INTERNAL_makeControls

%% fcn_INTERNAL_layout
function fcn_INTERNAL_layout(demoFigure)
% Places the control strip and everything in it, in pixels, so the
% controls keep their sizes whatever the figure's size (layout L3, D027):
% the strip, a fixed 170 pixels tall, runs along the bottom under a dark
% line; the status line is centered at its top, the progress bar under
% it; the step and play trio is centered under the plot, with the two
% panel buttons set apart from it; the small speed row sits under Play,
% near the strip's bottom; Close is always at the bottom right. The plot
% axes fill the space between the strip and the text at the top, so a
% plot, legend or subplot never meets a control.
if ~ishghandle(demoFigure)
    return
end
state = getappdata(demoFigure, 'demoPanelsState');
figurePosition = getpixelposition(demoFigure);
figureWidth = figurePosition(3);
figureHeight = figurePosition(4);
stripHeight = 170; % 150 put the progress bar on top of Play's frame (Sean, T003, 03:58)
centerX = figureWidth/2;

set(findobj(demoFigure, 'Tag', 'demoPanels_strip'), 'Units', 'pixels', 'Position', [0 0 figureWidth stripHeight]);
set(findobj(demoFigure, 'Tag', 'demoPanels_separator'), 'Units', 'pixels', 'Position', [0 stripHeight figureWidth 2]);
set(findobj(demoFigure, 'Tag', 'demoPanels_label'), 'Position', [20 stripHeight-42 max(figureWidth-40,10) 20]);
progressWidth = max(min(460, figureWidth-220), 60);
if ~isempty(state)
    set(state.ProgressAxes, 'Units', 'pixels', 'Position', [centerX-progressWidth/2 stripHeight-70 progressWidth 18]);
end

% The trio: Play (framed) in the middle, a step button either side
set(findobj(demoFigure, 'Tag', 'demoPanels_playFrame'), 'Units', 'pixels', 'Position', [centerX-30 44 60 44]);
set(findobj(demoFigure, 'Tag', 'demoPanels_previousStep'), 'Position', [centerX-30-10-38 51 38 30]);
set(findobj(demoFigure, 'Tag', 'demoPanels_nextStep'), 'Position', [centerX+30+10 51 38 30]);
% The panel buttons, set apart from the trio (Sean, T003)
set(findobj(demoFigure, 'Tag', 'demoPanels_previousPanel'), 'Position', [centerX-30-10-38-28-42 49 42 34]);
set(findobj(demoFigure, 'Tag', 'demoPanels_nextPanel'), 'Position', [centerX+30+10+38+28 49 42 34]);
% The speed row under Play: small minus and plus close beside the speed
set(findobj(demoFigure, 'Tag', 'demoPanels_slower'), 'Position', [centerX-46 10 22 22]);
set(findobj(demoFigure, 'Tag', 'demoPanels_speed'), 'Position', [centerX-23 12 46 18]);
set(findobj(demoFigure, 'Tag', 'demoPanels_faster'), 'Position', [centerX+24 10 22 22]);
% Close: always the bottom right corner
set(findobj(demoFigure, 'Tag', 'demoPanels_close'), 'Position', [figureWidth-56 10 44 40]);

% The plot axes: the plot box (the inner position) is centered in the
% figure and held fixed, from above the legend band to the text at the
% top, so the plot never moves when a panel adds, removes or widens its
% legend (Sean, T003, 04:39 and Q057 A). Under the box: room for tick
% labels and the x label, then a band for the legend, in one or two
% centered rows (fcn_INTERNAL_placeLegend), then the strip.
legendBandHeight = 48;
axesBottom = (stripHeight + 2 + legendBandHeight + 46)/figureHeight;
axesTop = 0.78;
if ~isempty(state) && axesBottom < axesTop - 0.05
    set(state.Axes, 'Units', 'normalized', 'PositionConstraint', 'innerposition', ...
        'InnerPosition', [0.10 axesBottom 0.80 axesTop-axesBottom]);
    fcn_INTERNAL_placeLegend(demoFigure);
    fcn_INTERNAL_drawProgress(demoFigure); % its marker box is sized in pixels
    state.DrawnPanel = 0; % an InPlace panel must be laid out anew in the new size
    setappdata(demoFigure, 'demoPanelsState', state);
end
end % Ends fcn_INTERNAL_layout

%% fcn_INTERNAL_placeLegend
function fcn_INTERNAL_placeLegend(demoFigure)
% Puts the plot's legend, if it has one, in the band under the plot:
% horizontal, centered, in one row, or in two (or more) if one row is
% wider than the figure. Location 'none' keeps MATLAB from moving the
% plot to make room for it (Sean, Q057 A).
state = getappdata(demoFigure, 'demoPanelsState');
if isempty(state) || ~ishghandle(state.Axes)
    return
end
legendHandle = get(state.Axes, 'Legend');
if isempty(legendHandle) || ~isvalid(legendHandle)
    return
end
figurePosition = getpixelposition(demoFigure);
numEntries = numel(legendHandle.String);
set(legendHandle, 'Orientation', 'horizontal', 'Location', 'none', 'Units', 'pixels', 'NumColumns', max(numEntries,1));
legendPixels = get(legendHandle, 'Position');
numColumns = max(numEntries,1);
while legendPixels(3) > figurePosition(3) - 20 && numColumns > 1
    numColumns = numColumns - 1;
    set(legendHandle, 'NumColumns', numColumns);
    legendPixels = get(legendHandle, 'Position');
end
bandBottom = 170 + 2 + 6; % just above the strip and its line
set(legendHandle, 'Position', [(figurePosition(3) - legendPixels(3))/2, bandBottom, legendPixels(3), legendPixels(4)]);
set(legendHandle, 'Units', 'normalized');
end % Ends fcn_INTERNAL_placeLegend

%% fcn_INTERNAL_drawProgress
function fcn_INTERNAL_drawProgress(demoFigure)
% The progress bar (D027): light grey, darker up to the current step; a
% dark tick between panels; a dot for each step, black for the steps
% played and the current one, grey for the rest; and a clear box on the
% current step's dot. Its x axis counts steps: step k of the whole demo
% sits at x = k - 0.5.
state = getappdata(demoFigure, 'demoPanelsState');
progressAxes = state.ProgressAxes;
delete(allchild(progressAxes));
stepCounts = [state.Panels.Nsteps];
numStepsTotal = sum(stepCounts);
currentStep = sum(stepCounts(1:state.Panel-1)) + state.Step;
set(progressAxes, 'XLim', [0 numStepsTotal], 'YLim', [0 1]);
darkGrey = [0.17 0.17 0.17];
midGrey = [0.53 0.53 0.53];
rectangle(progressAxes, 'Position', [0 0.32 numStepsTotal 0.36], 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', 'none', 'PickableParts', 'none');
rectangle(progressAxes, 'Position', [0 0.32 currentStep-0.5 0.36], 'FaceColor', midGrey, 'EdgeColor', 'none', 'PickableParts', 'none');
panelEnds = cumsum(stepCounts(1:end-1));
for ith_tick = 1:numel(panelEnds)
    if panelEnds(ith_tick) < currentStep
        tickColor = darkGrey;
    else
        tickColor = [0.37 0.37 0.37];
    end
    line(progressAxes, panelEnds(ith_tick)*[1 1], [0.08 0.92], 'Color', tickColor, 'LineWidth', 2, 'PickableParts', 'none');
end
% A dot per step, unless the steps sit closer than 5 pixels apart (a long
% animation): then the bar's darker part alone shows how far it has played
axesPixels = getpixelposition(progressAxes);
pixelsPerStep = axesPixels(3)/numStepsTotal;
if pixelsPerStep >= 5
    stepCenters = (1:numStepsTotal) - 0.5;
    isPlayed = (1:numStepsTotal) <= currentStep;
    line(progressAxes, stepCenters(isPlayed), 0.5*ones(1,sum(isPlayed)), 'LineStyle', 'none', 'Marker', 'o', ...
        'MarkerSize', 4, 'MarkerFaceColor', [0 0 0], 'MarkerEdgeColor', [0 0 0], 'PickableParts', 'none');
    if any(~isPlayed)
        line(progressAxes, stepCenters(~isPlayed), 0.5*ones(1,sum(~isPlayed)), 'LineStyle', 'none', 'Marker', 'o', ...
            'MarkerSize', 4, 'MarkerFaceColor', midGrey, 'MarkerEdgeColor', midGrey, 'PickableParts', 'none');
    end
end
% The marks (a panel's Marks field): a blue tick through the bar with a
% small triangle above it, at each step worth jumping to. A click near one
% lands on it (fcn_INTERNAL_jumpToStep).
markSteps = fcn_INTERNAL_markSteps(state.Panels);
markBlue = [0.05 0.27 0.49];
for ith_mark = 1:numel(markSteps)
    line(progressAxes, (markSteps(ith_mark)-0.5)*[1 1], [0.05 0.95], 'Color', markBlue, 'LineWidth', 2, ...
        'Tag', 'demoPanels_progressMark', 'PickableParts', 'none', 'Clipping', 'off');
    line(progressAxes, markSteps(ith_mark)-0.5, 1.12, 'LineStyle', 'none', 'Marker', 'v', 'MarkerSize', 5, ...
        'MarkerFaceColor', markBlue, 'MarkerEdgeColor', markBlue, 'PickableParts', 'none', 'Clipping', 'off');
end
% The marker: a clear box, 16 pixels square, on the current step's dot
boxHalfWidth = 8*numStepsTotal/max(axesPixels(3),1);
rectangle(progressAxes, 'Position', [currentStep-0.5-boxHalfWidth 0.03 2*boxHalfWidth 0.94], ...
    'FaceColor', 'none', 'EdgeColor', darkGrey, 'LineWidth', 1.5, 'Tag', 'demoPanels_progressMarker', 'PickableParts', 'none');
end % Ends fcn_INTERNAL_drawProgress

%% fcn_INTERNAL_progressClicked
function fcn_INTERNAL_progressClicked(progressAxes, clickEvent)
% A click on the progress bar jumps to the nearest step (Q049 A). The
% click's point comes in its event data (IntersectionPoint, in the bar's
% own units), so a test can give one too.
clickedPoint = clickEvent.IntersectionPoint;
fcn_INTERNAL_jumpToStep(ancestor(progressAxes, 'figure'), clickedPoint(1));
end % Ends fcn_INTERNAL_progressClicked

%% fcn_INTERNAL_jumpToStep
function fcn_INTERNAL_jumpToStep(demoFigure, clickedX)
% Moves to the step nearest x on the progress bar, pausing, as a step
% button does. A click within 8 pixels of a mark lands exactly on the
% mark, so a reader can hit one in a long animation without aiming for a
% single frame.
state = getappdata(demoFigure, 'demoPanelsState');
stepCounts = [state.Panels.Nsteps];
stepNumber = min(max(ceil(clickedX), 1), sum(stepCounts));
markSteps = fcn_INTERNAL_markSteps(state.Panels);
if ~isempty(markSteps)
    axesPixels = getpixelposition(state.ProgressAxes);
    snapDistance = 8*sum(stepCounts)/max(axesPixels(3),1); % 8 pixels, in steps
    [nearestDistance, nearestMark] = min(abs((markSteps - 0.5) - clickedX));
    if nearestDistance <= snapDistance
        stepNumber = markSteps(nearestMark);
    end
end
panelEnds = cumsum(stepCounts);
state.Panel = find(stepNumber <= panelEnds, 1, 'first');
state.Step = stepNumber - (panelEnds(state.Panel) - stepCounts(state.Panel));
state.IsPlaying = false;
state.ChangeCount = state.ChangeCount + 1;
setappdata(demoFigure, 'demoPanelsState', state);
fcn_INTERNAL_render(demoFigure);
uiresume(demoFigure);
end % Ends fcn_INTERNAL_jumpToStep

%% fcn_INTERNAL_markSteps
function markSteps = fcn_INTERNAL_markSteps(panels)
% Every panel's Marks, counted as steps of the whole demo (step k of the
% whole demo sits at x = k - 0.5 on the progress bar), in order
markSteps = zeros(1,0);
if ~isfield(panels, 'Marks')
    return
end
stepsBefore = 0;
for ith_panel = 1:numel(panels)
    thesePanelMarks = panels(ith_panel).Marks;
    markSteps = [markSteps, stepsBefore + thesePanelMarks(:)']; %#ok<AGROW>
    stepsBefore = stepsBefore + panels(ith_panel).Nsteps;
end
end % Ends fcn_INTERNAL_markSteps

%% fcn_INTERNAL_act
function fcn_INTERNAL_act(demoFigure, action)
% What a button (or its key) does. Any move pauses the playing; Play
% toggles it; Close closes the figure. The moved-to step is drawn at once.
if ~ishghandle(demoFigure)
    return
end
% Close: deleting the figure ends the main loop (it checks ishghandle)
if strcmp(action, 'close')
    delete(demoFigure);
    return
end
state = getappdata(demoFigure, 'demoPanelsState');
% Slower and faster change only the speed: no pause, no redraw, and the
% step being shown keeps going (the new speed counts from the next step)
if any(strcmp(action, {'slower','faster'}))
    state.PlaySpeed = fcn_INTERNAL_nextSpeed(state.PlaySpeed, action);
    if isappdata(groot, 'demoPanelsSessionSpeed')
        setappdata(groot, 'demoPanelsSessionSpeed', state.PlaySpeed); % the next demo from the menu starts at it
    end
    setappdata(demoFigure, 'demoPanelsState', state);
    fcn_INTERNAL_updateControls(demoFigure);
    return
end
switch action
    case 'play'
        state.IsPlaying = ~state.IsPlaying;
        if state.IsPlaying
            % Playing from the very end starts again at the first panel
            [~, ~, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
            if flagPastEnd
                state.Panel = 1;
                state.Step = 1;
            end
        end
    case 'previousPanel'
        state.IsPlaying = false;
        state.Panel = max(state.Panel-1, 1);
        state.Step = 1;
    case 'nextPanel'
        state.IsPlaying = false;
        state.Panel = min(state.Panel+1, numel(state.Panels));
        state.Step = 1;
    case 'previousStep'
        state.IsPlaying = false;
        if state.Step > 1
            state.Step = state.Step - 1;
        elseif state.Panel > 1
            state.Panel = state.Panel - 1;
            state.Step = state.Panels(state.Panel).Nsteps;
        end
    case 'nextStep'
        state.IsPlaying = false;
        [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(state.Panels, state.Panel, state.Step);
        if ~flagPastEnd
            state.Panel = nextPanel;
            state.Step = nextStep;
        end
end
state.ChangeCount = state.ChangeCount + 1;
setappdata(demoFigure, 'demoPanelsState', state);
fcn_INTERNAL_render(demoFigure);
% Wake the main loop if it is waiting, so that Play takes effect
uiresume(demoFigure);
end % Ends fcn_INTERNAL_act

%% fcn_INTERNAL_keyPressed
function fcn_INTERNAL_keyPressed(demoFigure, keyEvent)
% The keyboard does what the buttons do. Minus and plus are read from the
% typed character, so the number pad's keys work too ('=' is the plus
% key without shift).
try
    typedCharacter = keyEvent.Character;
catch
    typedCharacter = ''; % a key event made by a test may have no Character
end
if any(strcmp(typedCharacter, {'-','_'}))
    fcn_INTERNAL_act(demoFigure, 'slower');
    return
elseif any(strcmp(typedCharacter, {'+','='}))
    fcn_INTERNAL_act(demoFigure, 'faster');
    return
end
switch keyEvent.Key
    case 'leftarrow'
        fcn_INTERNAL_act(demoFigure, 'previousStep');
    case 'rightarrow'
        fcn_INTERNAL_act(demoFigure, 'nextStep');
    case {'uparrow','pageup'}
        fcn_INTERNAL_act(demoFigure, 'previousPanel');
    case {'downarrow','pagedown'}
        fcn_INTERNAL_act(demoFigure, 'nextPanel');
    case 'space'
        fcn_INTERNAL_act(demoFigure, 'play');
    case {'q','escape'}
        fcn_INTERNAL_act(demoFigure, 'close');
end
end % Ends fcn_INTERNAL_keyPressed

%% fcn_INTERNAL_stepForward
function [nextPanel, nextStep, flagPastEnd] = fcn_INTERNAL_stepForward(panels, thisPanel, thisStep)
% The step after this one: the next step of this panel, or the first step
% of the next panel; flagPastEnd is true if this is the last step of all
nextPanel = thisPanel;
nextStep = thisStep + 1;
flagPastEnd = false;
if nextStep > panels(thisPanel).Nsteps
    nextPanel = thisPanel + 1;
    nextStep = 1;
    if nextPanel > numel(panels)
        nextPanel = thisPanel;
        nextStep = thisStep;
        flagPastEnd = true;
    end
end
end % Ends fcn_INTERNAL_stepForward

%% fcn_INTERNAL_nextSpeed
function newSpeed = fcn_INTERNAL_nextSpeed(oldSpeed, action)
% The next speed along the ladder, slower or faster. A speed off the
% ladder (a test's 1000) moves to the nearest rung in that direction;
% at either end it stays.
speedLadder = [0.25 1/3 0.5 2/3 1 1.5 2 3 4];
tolerance = 1E-6;
if strcmp(action, 'faster')
    nextRung = find(speedLadder > oldSpeed + tolerance, 1, 'first');
else
    nextRung = find(speedLadder < oldSpeed - tolerance, 1, 'last');
end
if isempty(nextRung)
    newSpeed = oldSpeed;
else
    newSpeed = speedLadder(nextRung);
end
end % Ends fcn_INTERNAL_nextSpeed

%% fcn_INTERNAL_isInPlace
function isInPlace = fcn_INTERNAL_isInPlace(thisPanel)
% True for a panel whose steps move what is drawn, instead of drawing anew
isInPlace = isfield(thisPanel, 'InPlace') && isequal(thisPanel.InPlace, true);
end % Ends fcn_INTERNAL_isInPlace

%% fcn_INTERNAL_secondsOf
function seconds = fcn_INTERNAL_secondsOf(thisPanel, thisStep)
% How long a step is shown while playing
if isscalar(thisPanel.Seconds)
    seconds = thisPanel.Seconds;
else
    seconds = thisPanel.Seconds(thisStep);
end
end % Ends fcn_INTERNAL_secondsOf

%% fcn_INTERNAL_render
function fcn_INTERNAL_render(demoFigure)
% Draws the panel and step the state names, from scratch: clears the
% axes, calls the panel's drawing function, then writes the goal, the
% narration and the label, and sets the Play button's text
state = getappdata(demoFigure, 'demoPanelsState');
state.RenderedAt = tic; % the playing loop counts the drawing time toward the step's time
setappdata(demoFigure, 'demoPanelsState', state);
demoAxes = state.Axes;
thisPanel = state.Panels(state.Panel);
isMovedOnly = fcn_INTERNAL_isInPlace(thisPanel) && isfield(state, 'DrawnPanel') && state.DrawnPanel==state.Panel;
if isMovedOnly
    % An InPlace panel that is already there: its DrawFcn moves what it drew
    stepLines = thisPanel.DrawFcn(demoAxes, state.Step);
    isStatusDue = ~state.IsPlaying || state.Step==thisPanel.Nsteps || toc(state.StatusAt) > 0.25;
    if ~isStatusDue
        drawnow;
        return
    end
else
    setappdata(demoAxes, 'demoPanels_held', []);
    % Tiles an earlier step made go, and the main axes come back
    delete(findall(demoFigure, 'Type', 'axes', 'Tag', 'demoPanels_tile'));
    set(demoAxes, 'Visible', 'on');
    delete(allchild(demoAxes));
    legend(demoAxes, 'off');
    colorbar(demoAxes, 'off');
    hold(demoAxes, 'on');
    stepLines = thisPanel.DrawFcn(demoAxes, state.Step);
end
state.DrawnPanel = state.Panel;
state.StatusAt = tic;
setappdata(demoFigure, 'demoPanelsState', state);
countText = fcn_INTERNAL_countText(state);
if isempty(state.Goal)
    goalLine = countText;
else
    goalLine = sprintf('%s   [%s]', state.Goal, countText);
end
set(findall(demoFigure, 'Tag', 'demoPanels_goal'), 'String', goalLine);
set(findall(demoFigure, 'Tag', 'demoPanels_narration'), 'String', [thisPanel.Lines(:); stepLines(:)]);
title(demoAxes, '');
fcn_INTERNAL_placeLegend(demoFigure);
fcn_INTERNAL_drawProgress(demoFigure);
fcn_INTERNAL_updateControls(demoFigure);
drawnow;
end % Ends fcn_INTERNAL_render

%% fcn_INTERNAL_countText
function countText = fcn_INTERNAL_countText(state)
% Which panel and step is shown, by the panel's own name if it has one
thisPanel = state.Panels(state.Panel);
panelText = sprintf('Panel %.0f of %.0f', state.Panel, numel(state.Panels));
if isfield(thisPanel, 'Name') && ~isempty(thisPanel.Name)
    panelText = sprintf('Panel %s (%.0f of %.0f)', thisPanel.Name, state.Panel, numel(state.Panels));
end
countText = sprintf('%s, step %.0f of %.0f', panelText, state.Step, thisPanel.Nsteps);
end % Ends fcn_INTERNAL_countText

%% fcn_INTERNAL_updateControls
function fcn_INTERNAL_updateControls(demoFigure)
% The status line gives the panel and step; the speed shows between
% slower and faster; the Play button shows what a click will do (two thin
% bars while playing, a triangle while paused), and its hover text says
% it in words
state = getappdata(demoFigure, 'demoPanelsState');
playIcons = getappdata(demoFigure, 'demoPanelsPlayIcons');
labelHandle = findobj(demoFigure, 'Tag', 'demoPanels_label');
playHandle = findobj(demoFigure, 'Tag', 'demoPanels_play');
speedHandle = findobj(demoFigure, 'Tag', 'demoPanels_speed');
countText = fcn_INTERNAL_countText(state);
if abs(state.PlaySpeed - round(state.PlaySpeed)) < 1E-9
    set(speedHandle, 'String', sprintf('%.1fx', state.PlaySpeed)); % 1.0x, 2.0x
else
    set(speedHandle, 'String', sprintf('%.2gx', state.PlaySpeed)); % 0.25x, 0.33x, 1.5x
end
if state.IsPlaying
    set(playHandle, 'CData', playIcons.pause, 'UserData', 'pause', 'TooltipString', 'Pause (space bar)');
    set(labelHandle, 'String', [countText '  (playing)']);
else
    set(playHandle, 'CData', playIcons.play, 'UserData', 'play', 'TooltipString', 'Play (space bar)');
    set(labelHandle, 'String', [countText '  (paused)']);
end
end % Ends fcn_INTERNAL_updateControls
