function menuResult = fcn_VD_demoMenu(demoList, options)
% fcn_VD_demoMenu
% Shows a repo's demos as a menu in one figure: one button per demo, with
% its title and about how long it takes. Clicking a demo runs it (in the
% base workspace, so its results stay there), marks it "shown", and
% prints the one command that runs it outside the menu. The next demo not
% yet shown is marked "next"; Enter runs it, so pressing Enter again and
% again leads the reader through every demo. "Play all" runs every demo
% not yet shown, in order; "Start over" clears the marks; "Close" (or q,
% or Escape) closes the menu. A demo's number runs it too: with up to 9
% demos at once, with more after Enter ("14", then Enter). Backspace takes the
% last digit back, and Escape clears the number.
%
% A long list scrolls: the menu shows at most MaxRowsShown demos at once, and
% never more than the screen has room for. The rest is reached with the bar at
% the right, the mouse wheel, or the arrow, Page Up, Page Down, Home and End
% keys. The next demo, and the one running, are scrolled into view.
%
% It needs nothing outside base MATLAB. It replaces the Command Window
% menu that used fcn_DebugTools_menuManageSelections (Templates W034, D024).
% Another repo copies it renamed fcn_<Repo>_demoMenu, with its error IDs
% renamed too, as for fcn_VD_demoPanels.
%
% The menu waits in a loop, and runs each chosen demo from that loop (not
% from inside a button's callback), so a demo that waits for its own
% figure (fcn_VD_demoPanels does) never runs inside the menu's
% callback.
%
% FORMAT:
%
%       menuResult = fcn_VD_demoMenu(demoList, ...
%           (MenuTitle=menuTitle), (FigureTag=figureTag), ...
%           (MemoryFile=memoryFile), (Responses=responses), ...
%           (WaitForChoice=waitForChoice), (MaxRowsShown=maxRowsShown), ...
%           (FigNum=figNum))
%
%      Optional inputs are given as Name=Value pairs after the required
%      input, in any order. Any option not given takes its default.
%
% INPUTS:
%
%      demoList: an N x 3 cell array, one row per demo: the script's name
%      (on the path), its title, and about how long it takes (text, such
%      as 'about 15 s').
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      MenuTitle: the title at the top of the menu, and the figure's name:
%      a title only, no instructions (those are at the bottom). Default is
%      'Demos'; a repo's main demo passes '<RepoShortName> demos'.
%
%      FigureTag: the Tag of the menu's figure. If a figure with this Tag
%      is open, it is reused (cleared). Default is
%      'fcn_VD_demoMenu'.
%
%      MemoryFile: a .mat file that keeps the "shown" marks between runs
%      (read at the start, written after each change). Default is '' (no
%      memory: every demo starts unshown).
%
%      Responses: answers given in advance, for tests and hidden runs, as
%      one text separated by '|': a demo's number runs it, '' (nothing
%      between two bars) is Enter, 'a' is Play all, 's' is Start over, 'q'
%      is Close. For example '3|q' runs demo 3 then closes; '1|2|' runs
%      demos 1 and 2, then Enter. When given, the menu's figure is hidden,
%      the answers are used in order, and the function returns when they
%      run out (closing the menu). Default is '' (a person answers).
%
%      WaitForChoice: true to wait for the reader's choices until the menu
%      is closed; false to build the menu and return at once (for a test
%      that presses its buttons). Under matlab -batch with no Responses it
%      never waits, since no one can answer. Default is true.
%
%      MaxRowsShown: the most demos the menu shows at once, a whole number,
%      1 or more; a longer list scrolls. Default is 20.
%
%      FigNum: a figure number to use instead of the figure found by
%      FigureTag. Default is [] (use FigureTag). If set to -1, skips any
%      input checking or debugging (the menu is still shown).
%
% OUTPUTS:
%
%      menuResult: a structure with the fields
%         Shown      - N x 1 logical: which demos are marked shown
%         DemosRun   - the script names run, in order (a cell array)
%         MenuFigure - the menu's figure (deleted once the menu is closed)
%
%      While the menu is open, its figure's application data
%      'demoMenuState' holds the fields DemoList, Shown, Choice (the
%      choice waiting to be run: '' for none), Running (the demo
%      running, 0 for none) and Typed (the number typed so far, '' for
%      none). Each demo's clickable words have the Tag
%      'demoMenu_demo<n>' (n = 1, 2, ...; a click runs its ButtonDownFcn),
%      its framed row 'demoMenu_row<n>', its mark 'demoMenu_mark<n>'
%      (UserData 'done', 'notYet' or 'running'); the buttons have the
%      Tags 'demoMenu_playAll', 'demoMenu_startOver' and 'demoMenu_close';
%      the status line 'demoMenu_status' and the instructions
%      'demoMenu_help', so a test can press them and read them. The rows
%      sit in the panel 'demoMenu_list', which moves up and down inside
%      'demoMenu_viewport'; the bar 'demoMenu_slider' is there only when
%      the list is longer than what fits.
%
% DEPENDENCIES:
%
%      fcn_VD_demoIcon (this repo; nothing outside base MATLAB)
%
% EXAMPLES:
%
%       % Two demos: the scripts must be on the path
%       demoList = {
%           'script_demo_Templates_measurePath', 'Measure a path', 'about 15 s';
%           'script_demo_Templates_fastMode',    'Fast mode',      'about 10 s'};
%       fcn_VD_demoMenu(demoList, MenuTitle='Templates demos');
%
%       See the script:
%       script_test_fcn_VD_demoMenu for a full test suite, and the
%       demo menu in script_demo_Templates.
%
% This function was written on 2026_12_16 by S. Brennan
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - wrote the code: a figure menu of the demos, in Templates' own code,
%   % to replace the Command Window menu of DebugTools (Templates W034,
%   % Sean's Q033 and Q037). It keeps what Sean liked in the old menu
%   % (T002): Enter runs the next demo not yet shown, and the shown marks
%   % are kept between runs.
% - Layout M2 (D028, Sean's mockup review 02:10-02:20): title only (default
%   % 'Demos'); rows left-justified as "Demo <n>: ..."; a green check or
%   % grey "?" at each row's left; done rows dark grey; a bold blue
%   % outline only on the next demo or the one running, which gets a
%   % blinking run arrow; icon buttons (play all "1 -> N", start over),
%   % Close at the bottom right; a bold status line, then the
%   % instructions below it.
% - A speed set in one demo carries to the next demo run from this menu;
%   % back to 1.0x when the menu closes (Sean, Q056 A)
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - copied into VDClass from Templates (release Templates_2026_12_16) as
%   % fcn_VD_demoMenu, with its error IDs and debug flags renamed; it
%   % replaces the DebugTools Command Window menu in script_demo_VD
%   % (VDClass W109, D157). Otherwise unchanged; fixes go to Templates
%   % first.
% - the menu is as wide as its longest row, so no title is cut off (at
%   % most the screen's width; MF1); a small "starting" window, whose bar
%   % moves, shows from the click until the demo's figure opens (MF7,
%   % MF11) (VDClass W128, Sean's review D171 to D173; to be reported to
%   % Templates, W112)
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - a long list scrolls (option MaxRowsShown): with 32 demos the menu was
%   % taller than a 1080-pixel screen; with many demos shown, the status
%   % line counts them instead of naming each (VDClass W195, D356; goes to
%   % Templates once Sean has approved it, D358)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - with more than 9 demos, a demo's number is typed in full and Enter runs
%   % it: before, typing 14 started demo 1 at the first digit (VDClass W195,
%   % Sean's Q442 A; goes to Templates)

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
    demoList
    options.MenuTitle = 'Demos'                       % Top line and figure name
    options.FigureTag = 'fcn_VD_demoMenu'      % Tag of the menu's figure
    options.MemoryFile = ''                           % .mat file for the shown marks; '' for none
    options.Responses = ''                            % Answers given in advance, separated by |
    options.WaitForChoice = true                      % Wait for choices until the menu is closed
    options.MaxRowsShown = 20                         % Most demos shown at once; a longer list scrolls
    options.FigNum = []                               % Figure to use; [] by tag, -1 for fast mode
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

        % Check the list: N x 3 cells of text, N at least 1
        if ~iscell(demoList) || isempty(demoList) || size(demoList,2)~=3 || ~all(cellfun(@(x) ischar(x) || isstring(x), demoList(:)))
            error('VD:demoMenu:badList','demoList must be an N x 3 cell array of text: script name, title, about how long.');
        end

        % Check the options
        if ~(ischar(options.Responses) || isstring(options.Responses))
            error('VD:demoMenu:badOption','The Responses option must be text, such as ''3|q''.');
        end
        if ~(ischar(options.MemoryFile) || isstring(options.MemoryFile))
            error('VD:demoMenu:badOption','The MemoryFile option must be text: a file name, or '''' for none.');
        end
        if ~isscalar(options.WaitForChoice)
            error('VD:demoMenu:badOption','The WaitForChoice option must be true or false.');
        end
        if ~isnumeric(options.MaxRowsShown) || ~isscalar(options.MaxRowsShown) || ~(options.MaxRowsShown>=1) || options.MaxRowsShown~=round(options.MaxRowsShown)
            error('VD:demoMenu:badOption','The MaxRowsShown option must be a whole number, 1 or more.');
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

flagScripted = ~isempty(char(options.Responses));
numDemos = size(demoList,1);

% The shown marks: from the memory file, if there is one with this list
state.DemoList = demoList;
state.Shown = false(numDemos,1);
state.Choice = '';
state.Running = 0; % the demo running now; 0 for none
state.Typed = ''; % the number typed so far, in a menu of more than 9 demos
state.MemoryFile = char(options.MemoryFile);
% (A file made by something else, such as the old DebugTools menu, which
% used the same name, is left unread: the marks then start empty and the
% file is rewritten at the first change.)
if ~isempty(state.MemoryFile) && isfile(state.MemoryFile)
    savedNames = whos('-file', state.MemoryFile);
    if any(strcmp({savedNames.name}, 'shownScripts'))
        savedMemory = load(state.MemoryFile, 'shownScripts');
        state.Shown = ismember(demoList(:,1), savedMemory.shownScripts);
    end
end

% The figure: by number if given, else the one with this menu's Tag.
% Hidden when the answers are given in advance.
if ~isempty(options.FigNum) && ~isequal(options.FigNum,-1)
    menuFigure = figure(options.FigNum);
    set(menuFigure,'Tag',options.FigureTag);
else
    menuFigure = findobj(groot, 'Type', 'figure', 'Tag', options.FigureTag);
    if isempty(menuFigure)
        if flagScripted
            menuFigure = figure('Tag', options.FigureTag, 'Visible', 'off');
        else
            menuFigure = figure('Tag', options.FigureTag);
        end
    else
        menuFigure = menuFigure(1);
    end
end
clf(menuFigure);
fcn_INTERNAL_makeControls(menuFigure, demoList, char(options.MenuTitle), options.MaxRowsShown);
setappdata(menuFigure, 'demoMenuState', state);
set(menuFigure, 'WindowKeyPressFcn', @(figureHandle, keyEvent) fcn_INTERNAL_keyPressed(figureHandle, keyEvent));
set(menuFigure, 'WindowScrollWheelFcn', @(figureHandle, wheelEvent) fcn_INTERNAL_scrollBy(figureHandle, 2*wheelEvent.VerticalScrollCount));
fcn_INTERNAL_render(menuFigure);
fcn_INTERNAL_showRow(menuFigure, find(~state.Shown, 1, 'first'));

demosRun = {};

% The menu session's playing speed: demos run from this menu start at the
% speed last set in any of them (fcn_VD_demoPanels reads and writes
% it); it starts at 1.0x and is removed when this function returns
% (Sean, Q056 A)
setappdata(groot, 'demoPanelsSessionSpeed', 1);
removeSessionSpeed = onCleanup(@() fcn_INTERNAL_removeSessionSpeed());

if flagScripted
    % Answers given in advance: use them in order, then close the menu
    answerList = strsplit(char(options.Responses), '|', 'CollapseDelimiters', false);
    for ith_answer = 1:numel(answerList)
        try
            [demosRun, flagQuit] = fcn_INTERNAL_doChoice(menuFigure, strtrim(answerList{ith_answer}), demosRun);
        catch choiceError
            delete(menuFigure); % a wrong answer leaves no hidden menu behind
            rethrow(choiceError);
        end
        if flagQuit
            break
        end
    end
    state = getappdata(menuFigure, 'demoMenuState');
    delete(menuFigure);
elseif options.WaitForChoice && ~batchStartupOptionUsed
    % A person answers: wait for a choice, run it here (outside the
    % button's callback), and wait again, until the menu is closed
    while ishghandle(menuFigure)
        uiwait(menuFigure);
        if ~ishghandle(menuFigure)
            break
        end
        state = getappdata(menuFigure, 'demoMenuState');
        thisChoice = state.Choice;
        state.Choice = '';
        setappdata(menuFigure, 'demoMenuState', state);
        [demosRun, flagQuit] = fcn_INTERNAL_doChoice(menuFigure, thisChoice, demosRun);
        if ishghandle(menuFigure)
            state = getappdata(menuFigure, 'demoMenuState'); % the latest marks, for the output
        end
        if flagQuit && ishghandle(menuFigure)
            delete(menuFigure);
        end
    end
else
    % Build the menu and return (a test presses the buttons)
    state = getappdata(menuFigure, 'demoMenuState');
end

menuResult.Shown = state.Shown;
menuResult.DemosRun = demosRun;
menuResult.MenuFigure = menuFigure;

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
% Nothing more to plot: the menu is the plot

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
function fcn_INTERNAL_makeControls(menuFigure, demoList, menuTitle, maxRowsShown)
% The menu, layout M2 (D028), in pixels from the top down; the figure is
% sized to fit the number of demos:
%   - the title (title only: the instructions are at the bottom);
%   - one row per demo, "Demo <n>: <title> (<about how long>)",
%     left-justified, with its mark at the left (a green check once shown,
%     a grey "?" before; a blinking green run arrow while it runs). A row
%     is a framed panel holding a text that takes clicks (a text control
%     with Enable 'inactive' runs its ButtonDownFcn on a left click), so
%     its words can be left-justified, which a pushbutton's cannot. The rows
%     are in one tall panel, and a second panel, the viewport, shows a part
%     of it; a bar at the right moves the tall one when not all rows fit;
%   - a dark line, then the icon buttons: play all ("1 -> N"), start over
%     (the circle arrow), and Close at the bottom right;
%   - the status line in bold, then the instructions under it.
numDemos = size(demoList,1);
rowHeight = 34;
bottomHeight = 136;
% The width: wide enough for the longest row's words, whole (MF1, Sean
% 2026-12-17: titles were cut off), at least 620 pixels and at most the
% screen's width less a margin. The words are measured in a hidden text
% control of the same font, then it is deleted.
rowTexts = arrayfun(@(ith_demo) sprintf('Demo %.0f: %s (%s)', ith_demo, demoList{ith_demo,2}, demoList{ith_demo,3}), ...
    (1:numDemos)', 'UniformOutput', false);
measureText = uicontrol(menuFigure, 'Style', 'text', 'Units', 'pixels', 'Visible', 'off', 'FontSize', 10, 'FontWeight', 'bold');
textWidths = zeros(numDemos,1);
for ith_demo = 1:numDemos
    set(measureText, 'String', rowTexts{ith_demo});
    textExtent = get(measureText, 'Extent');
    textWidths(ith_demo) = textExtent(3);
end
delete(measureText);
screenSize = get(groot, 'ScreenSize');
% The row's words sit in 97% of a frame that starts 48 pixels in and ends
% 15 pixels before the edge; 20 pixels spare for the frame's border
figureWidth = round(max(620, min(screenSize(3) - 40, 48 + 15 + (max(textWidths) + 20)/0.97)));
% The height: as many rows as the screen has room for (120 pixels are kept
% for the window's title bar and the task bar), at most maxRowsShown
rowsThatFit = max(3, floor((screenSize(4) - 120 - 52 - 10 - bottomHeight)/rowHeight));
rowsShown = min([numDemos, maxRowsShown, rowsThatFit]);
listWidth = figureWidth;
if rowsShown < numDemos
    figureWidth = figureWidth + 20; % room for the scroll bar
end
listHeight = rowHeight*numDemos;
viewHeight = rowHeight*rowsShown;
figureHeight = 52 + viewHeight + 10 + bottomHeight;
oldPosition = get(menuFigure, 'Position');
leftEdge = max(10, min(oldPosition(1), screenSize(3) - figureWidth - 10)); % kept on the screen
% Its top stays where it was, unless that puts its bottom behind the task bar
bottomEdge = max(45, min(oldPosition(2)+oldPosition(4), screenSize(4)-75) - figureHeight);
set(menuFigure, 'Position', [leftEdge bottomEdge figureWidth figureHeight], ...
    'Name', menuTitle, 'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Resize', 'off');
backgroundColor = get(menuFigure, 'Color');
buttonColor = [0.97 0.97 0.97];

uicontrol(menuFigure, 'Style', 'text', 'Units', 'pixels', 'Position', [15 figureHeight-42 figureWidth-30 28], ...
    'String', menuTitle, 'FontSize', 13, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
    'BackgroundColor', backgroundColor, 'Tag', 'demoMenu_title');

% The viewport, and in it the tall panel with every row
viewport = uipanel(menuFigure, 'Units', 'pixels', 'Position', [0 bottomHeight+10 listWidth viewHeight], ...
    'BorderType', 'none', 'BackgroundColor', backgroundColor, 'Tag', 'demoMenu_viewport');
listPanel = uipanel(viewport, 'Units', 'pixels', 'Position', [0 viewHeight-listHeight listWidth listHeight], ...
    'BorderType', 'none', 'BackgroundColor', backgroundColor, 'Tag', 'demoMenu_list');
if rowsShown < numDemos
    % The bar's value is how far the list is from its end: the largest at the top
    largestScroll = listHeight - viewHeight;
    scrollBar = uicontrol(menuFigure, 'Style', 'slider', 'Units', 'pixels', 'Position', [listWidth-6 bottomHeight+10 18 viewHeight], ...
        'Min', 0, 'Max', largestScroll, 'Value', largestScroll, 'SliderStep', [min(1, rowHeight/largestScroll), viewHeight/largestScroll], ...
        'TooltipString', 'More demos: drag, or use the mouse wheel', 'Tag', 'demoMenu_slider', ...
        'Callback', @(sliderHandle, ~) fcn_INTERNAL_sliderMoved(sliderHandle));
    addlistener(scrollBar, 'ContinuousValueChange', @(sliderHandle, ~) fcn_INTERNAL_sliderMoved(sliderHandle)); % while it is dragged
end

keyText = 'key %.0f';
if numDemos > 9
    keyText = 'type %.0f, then Enter';
end
for ith_demo = 1:numDemos
    rowBottom = listHeight - rowHeight*ith_demo;
    thisChoice = sprintf('%.0f', ith_demo);
    % The mark, at the row's left (a button that takes no clicks)
    uicontrol(listPanel, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [15 rowBottom+4 24 24], ...
        'String', '', 'Enable', 'inactive', 'FontSize', 11, 'FontWeight', 'bold', ...
        'BackgroundColor', backgroundColor, 'Tag', sprintf('demoMenu_mark%.0f', ith_demo));
    % The row: a framed panel, and in it the demo's words, which take clicks
    rowFrame = uipanel(listPanel, 'Units', 'pixels', 'Position', [48 rowBottom+1 listWidth-63 rowHeight-4], ...
        'BorderType', 'line', 'BorderWidth', 1, 'HighlightColor', [0.53 0.53 0.53], ...
        'BackgroundColor', [1 1 1], 'Tag', sprintf('demoMenu_row%.0f', ith_demo));
    uicontrol(rowFrame, 'Style', 'text', 'Units', 'normalized', 'Position', [0.015 0.12 0.97 0.72], ...
        'String', rowTexts{ith_demo}, ...
        'HorizontalAlignment', 'left', 'FontSize', 10, 'Enable', 'inactive', 'BackgroundColor', [1 1 1], ...
        'Tag', sprintf('demoMenu_demo%.0f', ith_demo), ...
        'TooltipString', sprintf(['Runs %s (' keyText ')'], demoList{ith_demo,1}, ith_demo), ...
        'ButtonDownFcn', @(textHandle, ~) fcn_INTERNAL_choose(ancestor(textHandle,'figure'), thisChoice));
end

% A dark line between the demos and the buttons
uipanel(menuFigure, 'Units', 'pixels', 'Position', [0 bottomHeight figureWidth 2], 'BorderType', 'none', ...
    'BackgroundColor', [0.37 0.37 0.37], 'Tag', 'demoMenu_separator');

% The icon buttons: play all shows "1 -> N" beside its triangle (always
% the whole range, Q053 A; it skips demos already shown, as its hover
% words say); start over is the circle arrow; Close sits at the bottom
% right corner
uicontrol(menuFigure, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [15 88 110 36], ...
    'String', sprintf('%s  1 %s %.0f', char(9654), char(8594), numDemos), 'FontSize', 12, 'FontWeight', 'bold', ...
    'BackgroundColor', buttonColor, 'Tag', 'demoMenu_playAll', ...
    'TooltipString', sprintf('Play demos 1 to %.0f in order, skipping those already shown (key a)', numDemos), ...
    'Callback', @(buttonHandle, ~) fcn_INTERNAL_choose(ancestor(buttonHandle,'figure'), 'a'));
uicontrol(menuFigure, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [135 88 42 36], ...
    'String', '', 'CData', fcn_VD_demoIcon('startOver', SizePixels=22, BackgroundColor=buttonColor), ...
    'UserData', 'startOver', 'BackgroundColor', buttonColor, 'Tag', 'demoMenu_startOver', ...
    'TooltipString', 'Start over: clear the checks (key s)', ...
    'Callback', @(buttonHandle, ~) fcn_INTERNAL_choose(ancestor(buttonHandle,'figure'), 's'));
uicontrol(menuFigure, 'Style', 'pushbutton', 'Units', 'pixels', 'Position', [figureWidth-56 10 44 40], ...
    'String', '', 'CData', fcn_VD_demoIcon('close', SizePixels=22, BackgroundColor=buttonColor), ...
    'UserData', 'close', 'BackgroundColor', buttonColor, 'Tag', 'demoMenu_close', ...
    'TooltipString', 'Close the menu (q or Escape)', ...
    'Callback', @(buttonHandle, ~) fcn_INTERNAL_choose(ancestor(buttonHandle,'figure'), 'q'));

% The status (bold), then the instructions on their own lines below it
uicontrol(menuFigure, 'Style', 'text', 'Units', 'pixels', 'Position', [15 56 figureWidth-80 20], ...
    'String', '', 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
    'BackgroundColor', backgroundColor, 'Tag', 'demoMenu_status');
uicontrol(menuFigure, 'Style', 'text', 'Units', 'pixels', 'Position', [15 10 figureWidth-80 40], ...
    'String', '', 'FontSize', 9, 'HorizontalAlignment', 'left', ...
    'BackgroundColor', backgroundColor, 'Tag', 'demoMenu_help');

% The marks' icons, drawn once
markIcons.check = fcn_VD_demoIcon('check', SizePixels=20, Color=[0.23 0.43 0.07], BackgroundColor=backgroundColor);
markIcons.run = fcn_VD_demoIcon('run', SizePixels=20, Color=[0.23 0.43 0.07], BackgroundColor=backgroundColor);
markIcons.blank = fcn_VD_demoIcon('blank', SizePixels=20, BackgroundColor=backgroundColor);
setappdata(menuFigure, 'demoMenuMarkIcons', markIcons);
end % Ends fcn_INTERNAL_makeControls

%% fcn_INTERNAL_choose
function fcn_INTERNAL_choose(menuFigure, thisChoice)
% A button (or its key) only records the choice and wakes the menu's
% loop, which runs it; nothing slow happens inside the callback
if ~ishghandle(menuFigure)
    return
end
state = getappdata(menuFigure, 'demoMenuState');
state.Choice = thisChoice;
state.Typed = '';
setappdata(menuFigure, 'demoMenuState', state);
uiresume(menuFigure);
end % Ends fcn_INTERNAL_choose

%% fcn_INTERNAL_keyPressed
function fcn_INTERNAL_keyPressed(menuFigure, keyEvent)
% The keyboard: a demo's number runs it (after Enter, if there are more than
% 9 demos), Enter alone runs the next demo not yet shown, a plays all, s
% starts over, q or Escape closes (Escape first clears a number typed)
try
    typedCharacter = keyEvent.Character;
catch
    typedCharacter = ''; % a key event made by a test may have no Character
end
state = getappdata(menuFigure, 'demoMenuState');
numDemos = size(state.DemoList,1);
if isscalar(typedCharacter) && any(typedCharacter == '0123456789')
    newNumber = str2double([state.Typed typedCharacter]);
    if newNumber < 1 || newNumber > numDemos || state.Running > 0
        return % no such demo: the digit is not taken
    elseif numDemos <= 9
        fcn_INTERNAL_choose(menuFigure, typedCharacter);
    else
        fcn_INTERNAL_setTyped(menuFigure, sprintf('%.0f', newNumber));
    end
    return
end
if ~isempty(state.Typed) && any(strcmp(keyEvent.Key, {'return','backspace','escape'}))
    switch keyEvent.Key
        case 'return'
            fcn_INTERNAL_choose(menuFigure, state.Typed);
        case 'backspace'
            fcn_INTERNAL_setTyped(menuFigure, state.Typed(1:end-1));
        case 'escape'
            fcn_INTERNAL_setTyped(menuFigure, '');
    end
    return
end
switch keyEvent.Key
    case 'return'
        fcn_INTERNAL_choose(menuFigure, 'enter');
    case 'a'
        fcn_INTERNAL_choose(menuFigure, 'a');
    case 's'
        fcn_INTERNAL_choose(menuFigure, 's');
    case {'q','escape'}
        fcn_INTERNAL_choose(menuFigure, 'q');
    case {'uparrow','downarrow'}
        % (After a click on the bar, the bar answers the arrows itself)
        if ~strcmp(get(get(menuFigure, 'CurrentObject'), 'Tag'), 'demoMenu_slider')
            fcn_INTERNAL_scrollBy(menuFigure, 1 - 2*strcmp(keyEvent.Key, 'uparrow'));
        end
    case 'pageup'
        fcn_INTERNAL_scrollBy(menuFigure, -10);
    case 'pagedown'
        fcn_INTERNAL_scrollBy(menuFigure, 10);
    case 'home'
        fcn_INTERNAL_scrollBy(menuFigure, -Inf);
    case 'end'
        fcn_INTERNAL_scrollBy(menuFigure, Inf);
end
end % Ends fcn_INTERNAL_keyPressed

%% fcn_INTERNAL_setTyped
function fcn_INTERNAL_setTyped(menuFigure, newTyped)
% Keeps the number typed so far, says it in the status line, and scrolls to
% that demo's row
state = getappdata(menuFigure, 'demoMenuState');
state.Typed = newTyped;
setappdata(menuFigure, 'demoMenuState', state);
if ~isempty(newTyped)
    fcn_INTERNAL_showRow(menuFigure, str2double(newTyped));
end
fcn_INTERNAL_writeStatus(menuFigure);
end % Ends fcn_INTERNAL_setTyped

%% fcn_INTERNAL_scrollBy
function fcn_INTERNAL_scrollBy(menuFigure, numRows)
% Moves the list by this many rows (down if positive, Inf for its end), no
% further than its first or last row. A list that fits does not move
listPanel = findobj(menuFigure, 'Tag', 'demoMenu_list');
viewBox = get(findobj(menuFigure, 'Tag', 'demoMenu_viewport'), 'Position');
listBox = get(listPanel, 'Position');
rowHeight = listBox(4)/size(getappdata(menuFigure, 'demoMenuState').DemoList, 1);
listBottom = min(0, max(viewBox(4) - listBox(4), listBox(2) + rowHeight*numRows));
set(listPanel, 'Position', [listBox(1) listBottom listBox(3) listBox(4)]);
set(findobj(menuFigure, 'Tag', 'demoMenu_slider'), 'Value', -listBottom);
end % Ends fcn_INTERNAL_scrollBy

%% fcn_INTERNAL_sliderMoved
function fcn_INTERNAL_sliderMoved(sliderHandle)
% Puts the list where the bar says
listPanel = findobj(ancestor(sliderHandle, 'figure'), 'Tag', 'demoMenu_list');
listBox = get(listPanel, 'Position');
set(listPanel, 'Position', [listBox(1) -get(sliderHandle, 'Value') listBox(3) listBox(4)]);
end % Ends fcn_INTERNAL_sliderMoved

%% fcn_INTERNAL_showRow
function fcn_INTERNAL_showRow(menuFigure, demoNumber)
% Scrolls no more than needed to bring a demo's row into view, with one
% more row above and below it where there is one
if isempty(demoNumber)
    return
end
viewBox = get(findobj(menuFigure, 'Tag', 'demoMenu_viewport'), 'Position');
listBox = get(findobj(menuFigure, 'Tag', 'demoMenu_list'), 'Position');
rowHeight = listBox(4)/size(getappdata(menuFigure, 'demoMenuState').DemoList, 1);
rowBottom = listBox(2) + listBox(4) - rowHeight*demoNumber; % from the viewport's bottom
if rowBottom < rowHeight
    fcn_INTERNAL_scrollBy(menuFigure, 1 - rowBottom/rowHeight);
elseif rowBottom > viewBox(4) - 2*rowHeight
    fcn_INTERNAL_scrollBy(menuFigure, (viewBox(4) - 2*rowHeight - rowBottom)/rowHeight);
end
end % Ends fcn_INTERNAL_showRow

%% fcn_INTERNAL_doChoice
function [demosRun, flagQuit] = fcn_INTERNAL_doChoice(menuFigure, thisChoice, demosRun)
% Does one choice: a demo's number, '' or 'enter' (the next demo not yet
% shown; once all are shown, close), 'a' (play all not yet shown), 's'
% (start over) or 'q' (close)
flagQuit = false;
state = getappdata(menuFigure, 'demoMenuState');
numDemos = size(state.DemoList,1);
switch thisChoice
    case {'', 'enter'}
        nextDemo = find(~state.Shown, 1, 'first');
        if isempty(nextDemo)
            flagQuit = true;
        else
            demosRun = fcn_INTERNAL_runDemo(menuFigure, nextDemo, demosRun);
        end
    case 'a'
        for ith_demo = reshape(find(~state.Shown), 1, [])
            if ~ishghandle(menuFigure)
                break
            end
            demosRun = fcn_INTERNAL_runDemo(menuFigure, ith_demo, demosRun);
        end
    case 's'
        state.Shown(:) = false;
        setappdata(menuFigure, 'demoMenuState', state);
        fcn_INTERNAL_saveMemory(state);
        fcn_INTERNAL_render(menuFigure);
        fcn_INTERNAL_showRow(menuFigure, 1);
    case 'q'
        flagQuit = true;
    otherwise
        demoNumber = str2double(thisChoice);
        if ~isnan(demoNumber) && demoNumber==round(demoNumber) && demoNumber>=1 && demoNumber<=numDemos
            demosRun = fcn_INTERNAL_runDemo(menuFigure, demoNumber, demosRun);
        else
            error('VD:demoMenu:badChoice','"%s" is not a choice of this menu: a demo''s number, '''' (Enter), a, s or q.', thisChoice);
        end
end
end % Ends fcn_INTERNAL_doChoice

%% fcn_INTERNAL_runDemo
function demosRun = fcn_INTERNAL_runDemo(menuFigure, demoNumber, demosRun)
% Runs one demo in the base workspace, with the menu's buttons switched
% off meanwhile; marks it shown, and prints the one command that runs it
% outside the menu. An error in the demo is printed, and the menu goes on.
state = getappdata(menuFigure, 'demoMenuState');
scriptName = state.DemoList{demoNumber,1};
state.Running = demoNumber;
setappdata(menuFigure, 'demoMenuState', state);
fcn_INTERNAL_showRow(menuFigure, demoNumber);
fcn_INTERNAL_render(menuFigure); % rows and buttons inactive, the run arrow on this demo

% The run arrow blinks, once a second, while the demo runs (a timer; it
% is stopped and deleted however the demo ends)
markHandle = findobj(menuFigure, 'Tag', sprintf('demoMenu_mark%.0f', demoNumber));
blinkTimer = timer('ExecutionMode', 'fixedSpacing', 'Period', 0.5, 'Name', 'demoMenu_blink', ...
    'TimerFcn', @(~, ~) fcn_INTERNAL_blink(markHandle, getappdata(menuFigure, 'demoMenuMarkIcons')));
stopBlinking = onCleanup(@() fcn_INTERNAL_stopTimer(blinkTimer));
start(blinkTimer);

% A small "starting" window, so the reader sees the click was received
% while a demo computes before its own window opens (MF7, MF11; Sean,
% 2026-12-17: "Without this wait bar, it very much seems like the
% demonstration has somehow locked up"). It has the Tag
% 'demoMenu_loading'; fcn_VD_demoPanels deletes it when the demo's
% figure opens, and it is deleted here when the demo returns, whichever
% comes first. Only when the menu is on screen (hidden in tests).
loadingWindow = [];
if strcmp(get(menuFigure, 'Visible'), 'on') && ~batchStartupOptionUsed
    loadingWindow = waitbar(0, sprintf('Demo %.0f is starting (%s in all).\nIts window opens when its runs are computed.', ...
        demoNumber, state.DemoList{demoNumber,3}), 'Name', sprintf('Starting demo %.0f', demoNumber), 'Tag', 'demoMenu_loading');
end
removeLoading = onCleanup(@() fcn_INTERNAL_deleteIfThere(loadingWindow));
drawnow;

% The demo names its figure "Demo <n>: ..." from demoMenuChoice, and
% clears it
assignin('base', 'demoMenuChoice', sprintf('%.0f', demoNumber));
try
    evalin('base', scriptName);
catch demoError
    fprintf(1, 'Demo %.0f (%s) stopped with an error:\n%s\n', demoNumber, scriptName, demoError.message);
end
clear stopBlinking removeLoading % stops and deletes the timer and the starting window now
demosRun{end+1} = scriptName;
fprintf(1, ' \nThe previous demonstration can be run outside the menu via the following command:\n    %s\n \n', scriptName);

if ishghandle(menuFigure)
    state = getappdata(menuFigure, 'demoMenuState');
    state.Shown(demoNumber) = true;
    state.Running = 0;
    setappdata(menuFigure, 'demoMenuState', state);
    fcn_INTERNAL_saveMemory(state);
    if isequal(find(~state.Shown, 1, 'first'), demoNumber + 1)
        fcn_INTERNAL_showRow(menuFigure, demoNumber + 1); % Enter goes on from here; otherwise the list stays put
    end
    fcn_INTERNAL_render(menuFigure);
end
end % Ends fcn_INTERNAL_runDemo

%% fcn_INTERNAL_saveMemory
function fcn_INTERNAL_saveMemory(state)
% Keeps the shown marks in the memory file, by script name, so a demo
% added to the list later starts unshown
if isempty(state.MemoryFile)
    return
end
shownScripts = state.DemoList(state.Shown,1);
save(state.MemoryFile, 'shownScripts');
end % Ends fcn_INTERNAL_saveMemory

%% fcn_INTERNAL_render
function fcn_INTERNAL_render(menuFigure)
% Draws each row and mark as layout M2 says (D028), then the status and
% instructions:
%   - done: dark grey row, no bold outline, a green check;
%   - the demo running, or (when none runs) the next demo not yet shown:
%     a bold blue outline and bold words; the running one has the run
%     arrow, the next one a grey "?";
%   - not yet shown: a white row and a grey "?";
%   - while a demo runs, every other row and button is inactive and pale.
% Each mark's UserData says which it shows: 'done', 'notYet' or 'running'.
state = getappdata(menuFigure, 'demoMenuState');
markIcons = getappdata(menuFigure, 'demoMenuMarkIcons');
numDemos = size(state.DemoList,1);
flagRunning = state.Running > 0;
nextDemo = find(~state.Shown, 1, 'first');
if flagRunning
    outlinedDemo = state.Running;
else
    outlinedDemo = nextDemo;
end
doneColor = [0.70 0.70 0.70];
paleColor = [0.90 0.90 0.90];
for ith_demo = 1:numDemos
    rowFrame = findobj(menuFigure, 'Tag', sprintf('demoMenu_row%.0f', ith_demo));
    rowText = findobj(menuFigure, 'Tag', sprintf('demoMenu_demo%.0f', ith_demo));
    markHandle = findobj(menuFigure, 'Tag', sprintf('demoMenu_mark%.0f', ith_demo));
    flagOutlined = isequal(ith_demo, outlinedDemo);
    % The row's colour and outline
    if flagOutlined
        rowColor = [1 1 1];
        set(rowFrame, 'BorderWidth', 3, 'HighlightColor', [0.05 0.27 0.49]);
        set(rowText, 'FontWeight', 'bold', 'ForegroundColor', [0 0 0]);
    else
        if state.Shown(ith_demo)
            rowColor = doneColor;
        elseif flagRunning
            rowColor = paleColor;
        else
            rowColor = [1 1 1];
        end
        set(rowFrame, 'BorderWidth', 1, 'HighlightColor', [0.53 0.53 0.53]);
        if flagRunning && ~state.Shown(ith_demo)
            set(rowText, 'FontWeight', 'normal', 'ForegroundColor', [0.5 0.5 0.5]);
        else
            set(rowText, 'FontWeight', 'normal', 'ForegroundColor', [0 0 0]);
        end
    end
    set(rowFrame, 'BackgroundColor', rowColor);
    set(rowText, 'BackgroundColor', rowColor);
    % Rows take clicks only while no demo runs
    if flagRunning
        set(rowText, 'ButtonDownFcn', '');
    else
        thisChoice = sprintf('%.0f', ith_demo);
        set(rowText, 'ButtonDownFcn', @(textHandle, ~) fcn_INTERNAL_choose(ancestor(textHandle,'figure'), thisChoice));
    end
    % The mark
    if flagRunning && ith_demo==state.Running
        set(markHandle, 'CData', markIcons.run, 'String', '', 'UserData', 'running', 'TooltipString', 'Running now');
    elseif state.Shown(ith_demo)
        set(markHandle, 'CData', markIcons.check, 'String', '', 'UserData', 'done', 'TooltipString', 'Shown');
    else
        set(markHandle, 'CData', [], 'String', '?', 'ForegroundColor', [0.53 0.53 0.53], 'UserData', 'notYet', 'TooltipString', 'Not shown yet');
    end
end

% The buttons: inactive while a demo runs
if flagRunning
    set(findobj(menuFigure, '-regexp', 'Tag', '^demoMenu_(playAll|startOver|close)$'), 'Enable', 'off');
else
    set(findobj(menuFigure, '-regexp', 'Tag', '^demoMenu_(playAll|startOver|close)$'), 'Enable', 'on');
end

fcn_INTERNAL_writeStatus(menuFigure);
drawnow;
end % Ends fcn_INTERNAL_render

%% fcn_INTERNAL_writeStatus
function fcn_INTERNAL_writeStatus(menuFigure)
% The status (bold), then the instructions on their own lines
state = getappdata(menuFigure, 'demoMenuState');
numDemos = size(state.DemoList,1);
nextDemo = find(~state.Shown, 1, 'first');
shownNumbers = find(state.Shown);
numberHelp = 'type its number. Enter runs the next one';
if numDemos > 9
    numberHelp = 'type its number, then Enter. Enter alone runs the next one';
end
if ~isempty(state.Typed)
    statusLine = sprintf('Demo %s: press Enter to run it.', state.Typed);
    helpLines = 'Type another digit, or Backspace to take the last one back. Escape clears the number.';
elseif state.Running > 0
    statusLine = sprintf('Status: running demo %.0f.', state.Running);
    helpLines = 'Press the cross button (or type q) in the demo window to come back to this menu.';
elseif isempty(shownNumbers)
    statusLine = sprintf('Status: no demo shown yet; next is demo %.0f.', nextDemo);
    helpLines = ['Click a demo, or ' numberHelp '; a plays all not yet shown; s starts over; q closes.'];
elseif isempty(nextDemo)
    statusLine = 'Status: every demo has been shown.';
    helpLines = ['Click a demo to see it again, or ' strtok(numberHelp, '.') '. s starts over; Enter alone or q closes.'];
else
    if numel(shownNumbers) > 6
        shownText = sprintf('%.0f of %.0f demos', numel(shownNumbers), numDemos); % naming each would not fit on the line
    else
        shownText = fcn_INTERNAL_listDemos(shownNumbers);
    end
    statusLine = sprintf('Status: %s shown; next is demo %.0f.', shownText, nextDemo);
    helpLines = ['Click a demo, or ' numberHelp '; a plays all not yet shown; s starts over; q closes.'];
end
set(findobj(menuFigure, 'Tag', 'demoMenu_status'), 'String', statusLine);
set(findobj(menuFigure, 'Tag', 'demoMenu_help'), 'String', helpLines);
end % Ends fcn_INTERNAL_writeStatus

%% fcn_INTERNAL_listDemos
function listText = fcn_INTERNAL_listDemos(demoNumbers)
% "demo 2", "demos 1 and 2", "demos 1, 2 and 4"
numberTexts = arrayfun(@(demoNumber) sprintf('%.0f', demoNumber), demoNumbers(:)', 'UniformOutput', false);
if isscalar(numberTexts)
    listText = ['demo ' numberTexts{1}];
else
    listText = ['demos ' strjoin(numberTexts(1:end-1), ', ') ' and ' numberTexts{end}];
end
end % Ends fcn_INTERNAL_listDemos

%% fcn_INTERNAL_blink
function fcn_INTERNAL_blink(markHandle, markIcons)
% Swaps the run arrow and a blank, so the arrow blinks
if ~ishghandle(markHandle)
    return
end
if isequal(get(markHandle, 'CData'), markIcons.run)
    set(markHandle, 'CData', markIcons.blank);
else
    set(markHandle, 'CData', markIcons.run);
end
% The starting window's bar moves too, round and round, so it never looks
% stuck (it moves whenever MATLAB draws, which a computing demo does now
% and then)
loadingWindow = findall(groot, 'Type', 'figure', 'Tag', 'demoMenu_loading');
if ~isempty(loadingWindow)
    barPatch = findall(loadingWindow(1), 'Type', 'patch');
    if ~isempty(barPatch)
        oldX = get(barPatch(1), 'XData');
        newFraction = mod(max(oldX(:))/100 + 0.05, 1.05);
        waitbar(newFraction, loadingWindow(1));
    end
end
end % Ends fcn_INTERNAL_blink

%% fcn_INTERNAL_removeSessionSpeed
function fcn_INTERNAL_removeSessionSpeed()
% Ends the menu session's playing speed, so a demo run on its own later
% starts at 1.0x
if isappdata(groot, 'demoPanelsSessionSpeed')
    rmappdata(groot, 'demoPanelsSessionSpeed');
end
end % Ends fcn_INTERNAL_removeSessionSpeed

%% fcn_INTERNAL_deleteIfThere
function fcn_INTERNAL_deleteIfThere(graphicsHandle)
% Deletes a window if it is still open (the demo may have closed it)
if ~isempty(graphicsHandle) && ishghandle(graphicsHandle)
    delete(graphicsHandle);
end
end % Ends fcn_INTERNAL_deleteIfThere

%% fcn_INTERNAL_stopTimer
function fcn_INTERNAL_stopTimer(thisTimer)
% Stops and deletes a timer, if it is still there
if isvalid(thisTimer)
    stop(thisTimer);
    delete(thisTimer);
end
end % Ends fcn_INTERNAL_stopTimer
