% script_test_fcn_VD_demoMenu.m
% tests fcn_VD_demoMenu.m
%
% IVSG template: test script v1.2 (2026-12-12)

% REVISION HISTORY:
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - first write of the code (Templates W034)
% - each section makes its own test demos (fcn_INTERNAL_testSetup): the
%   % release check runs every section as a separate test, sharing
%   % nothing, so a setup section's variables were missing there
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20010: the menu widens to show its longest title whole (W128, MF1)
%
% 2026_12_31 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - TEST 20011 and 20012: a long list scrolls (W195)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoMenu
%   % * Section titles and header as in the IVSG template; same code (W189)
%   % * TEST 20013: a number of two digits is typed, then Enter (W195, Q442)

% TO-DO:
%
% 2026_12_16 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


%% Set up the workspace
close all

% For automatic testing only: each section makes its own test demos and
% list (fcn_INTERNAL_testSetup, at the end), because a release check runs
% every section of this script as a separate test, sharing nothing

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___|___/  \____/|_|    \_____\___/ \__,_|\___|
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

%% DEMO case: A menu of two demos; run the second, then close
figNum = 10001;
titleString = sprintf('DEMO case: A menu of two demos; run the second, then close');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

% For automatic testing only: start with no record of demos run
evalin('base', 'clear demoTestRecord');

% The call, exactly as you would type it:
%   testDemoList - the demos: script name, title, about how long
%   MenuTitle    - the line at the top of the menu
%   Responses    - for automatic testing only: the answers a person would
%                  give (2 runs the second demo, q closes the menu). Leave
%                  it out and the menu waits for clicks.
menuResult = fcn_VD_demoMenu(testDemoList, MenuTitle='Test demos', Responses='2|q');

% For automatic testing only: check the results
assert(isequal(menuResult.DemosRun, {'script_demo_TestMenu_beta'}));
assert(isequal(menuResult.Shown, [false; true]));
assert(isequal(evalin('base','demoTestRecord'), {'B2'}));
% The menu closed itself when the answers ran out
assert(~ishghandle(menuResult.MenuFigure));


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

%% TEST case: The menu's buttons, marks and help line
figNum = 20001;
titleString = sprintf('TEST case: The menu''s buttons, marks and help line');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

menuResult = fcn_VD_demoMenu(testDemoList, MenuTitle='Test demos', WaitForChoice=false, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
% Layout M2 (D028): the title only; one row per demo, "Demo <n>: ...",
% left-justified; play all shows 1 -> 2; start over and Close are icons
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_title'),'String'), 'Test demos'));
assert(strcmp(get(menuFigure,'Name'), 'Test demos'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_demo1'),'String'), 'Demo 1: The first test demo (about 1 s)'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_demo2'),'String'), 'Demo 2: The second test demo (about 1 s)'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_demo1'),'HorizontalAlignment'), 'left'));
assert(contains(get(findobj(menuFigure,'Tag','demoMenu_playAll'),'String'), ['1 ' char(8594) ' 2']));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_startOver'),'UserData'), 'startOver'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_close'),'UserData'), 'close'));
% Close sits at the bottom right corner
menuPixels = getpixelposition(menuFigure);
closePixels = getpixelposition(findobj(menuFigure,'Tag','demoMenu_close'));
assert(menuPixels(3) - (closePixels(1)+closePixels(3)) <= 20 && closePixels(2) <= 20);
% Nothing shown yet: both marks are a grey "?"; demo 1, the next, has the
% bold blue outline and bold words; demo 2 a thin outline
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_mark1'),'UserData'), 'notYet'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_mark1'),'String'), '?'));
assert(get(findobj(menuFigure,'Tag','demoMenu_row1'),'BorderWidth') >= 3);
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_demo1'),'FontWeight'), 'bold'));
assert(1==get(findobj(menuFigure,'Tag','demoMenu_row2'),'BorderWidth'));
% The status (bold) and the instructions are separate lines
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_status'),'String'), 'Status: no demo shown yet; next is demo 1.'));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_status'),'FontWeight'), 'bold'));
assert(startsWith(get(findobj(menuFigure,'Tag','demoMenu_help'),'String'), 'Click a demo'));
% A row or button only records the choice (the menu's loop runs it)
fcn_INTERNAL_press(menuFigure, 'demoMenu_demo2');
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, '2'));
fcn_INTERNAL_press(menuFigure, 'demoMenu_playAll');
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'a'));
fcn_INTERNAL_press(menuFigure, 'demoMenu_close');
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'q'));

% Make sure plot opened up
assert(isequal(get(menuFigure,'Number'),figNum));

%% TEST case: Enter leads through every demo, then closes the menu
figNum = 20002;
titleString = sprintf('TEST case: Enter leads through every demo, then closes the menu');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

evalin('base', 'clear demoTestRecord');
% Three Enters: demo 1, demo 2, then (all shown) close
printedText = evalc('menuResult = fcn_VD_demoMenu(testDemoList, Responses=''||'');');
assert(isequal(menuResult.DemosRun, testDemoFiles));
assert(all(menuResult.Shown));
assert(isequal(evalin('base','demoTestRecord'), {'A1','B2'}));
% After each demo, the one command that runs it outside the menu
assert(contains(printedText, sprintf('The previous demonstration can be run outside the menu via the following command:\n    script_demo_TestMenu_alpha')));
assert(contains(printedText, sprintf('The previous demonstration can be run outside the menu via the following command:\n    script_demo_TestMenu_beta')));
assert(~ishghandle(menuResult.MenuFigure));

%% TEST case: Start over clears the marks; Play all runs every demo not yet shown
figNum = 20003;
titleString = sprintf('TEST case: Start over clears the marks; Play all runs every demo not yet shown');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

evalin('base', 'clear demoTestRecord');
evalc('menuResult = fcn_VD_demoMenu(testDemoList, Responses=''1|s|a|q'');');
assert(isequal(menuResult.DemosRun, {'script_demo_TestMenu_alpha','script_demo_TestMenu_alpha','script_demo_TestMenu_beta'}));
assert(all(menuResult.Shown));
% Play all after demo 2 only: runs demo 1 alone
evalc('menuResult = fcn_VD_demoMenu(testDemoList, Responses=''2|a'');');
assert(isequal(menuResult.DemosRun, {'script_demo_TestMenu_beta','script_demo_TestMenu_alpha'}));

%% TEST case: The memory file keeps the shown marks between runs
figNum = 20004;
titleString = sprintf('TEST case: The memory file keeps the shown marks between runs');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)
if isfile(memoryFile)
    delete(memoryFile); % for automatic testing only: start with no memory
end

evalc('fcn_VD_demoMenu(testDemoList, MemoryFile=memoryFile, Responses=''2'');');
savedMemory = load(memoryFile, 'shownScripts');
assert(isequal(savedMemory.shownScripts, {'script_demo_TestMenu_beta'}));
% Opened again: demo 2 is done (dark grey row, thin outline, a green
% check), demo 1 is next (bold blue outline)
menuResult = fcn_VD_demoMenu(testDemoList, MemoryFile=memoryFile, WaitForChoice=false, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
assert(isequal(menuResult.Shown, [false; true]));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_mark2'),'UserData'), 'done'));
assert(~isempty(get(findobj(menuFigure,'Tag','demoMenu_mark2'),'CData')));
assert(isequal(get(findobj(menuFigure,'Tag','demoMenu_row2'),'BackgroundColor'), [0.70 0.70 0.70]));
assert(1==get(findobj(menuFigure,'Tag','demoMenu_row2'),'BorderWidth'));
assert(get(findobj(menuFigure,'Tag','demoMenu_row1'),'BorderWidth') >= 3);
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_status'),'String'), 'Status: demo 2 shown; next is demo 1.'));
% Make sure plot opened up (checked now: the runs below find this menu by
% its Tag, reuse it, and close it, as one menu should)
assert(isequal(get(menuFigure,'Number'),figNum));
% Start over empties the file too
evalc('fcn_VD_demoMenu(testDemoList, MemoryFile=memoryFile, Responses=''s'');');
savedMemory = load(memoryFile, 'shownScripts');
assert(isempty(savedMemory.shownScripts));
% No memory file given: no file is read or written
memoryBefore = dir(memoryFile);
evalc('fcn_VD_demoMenu(testDemoList, Responses=''1'');');
assert(isequal(dir(memoryFile), memoryBefore));
% A memory file made by something else (the old DebugTools menu used the
% same name): read as no marks, with no warning, and rewritten at the
% first change
answersSoFar = {'shown', ''}; % saved just below, as the old menu did
save(memoryFile, 'answersSoFar');
lastwarn('');
printedText = evalc('menuResult = fcn_VD_demoMenu(testDemoList, MemoryFile=memoryFile, Responses=''2'');');
assert(isempty(lastwarn) && ~contains(printedText, 'Warning'));
assert(isequal(menuResult.Shown, [false; true]));
savedMemory = load(memoryFile, 'shownScripts');
assert(isequal(savedMemory.shownScripts, {'script_demo_TestMenu_beta'}));
% The open menu was reused and closed by those runs: still only one menu
assert(~ishghandle(menuFigure));

%% TEST case: The keyboard does what the buttons do
figNum = 20005;
titleString = sprintf('TEST case: The keyboard does what the buttons do');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

menuResult = fcn_VD_demoMenu(testDemoList, WaitForChoice=false, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
keyFcn = get(menuFigure, 'WindowKeyPressFcn');
keyFcn(menuFigure, struct('Key','2','Character','2'));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, '2'));
keyFcn(menuFigure, struct('Key','return','Character',char(13)));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'enter'));
keyFcn(menuFigure, struct('Key','a','Character','a'));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'a'));
keyFcn(menuFigure, struct('Key','s','Character','s'));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 's'));
keyFcn(menuFigure, struct('Key','escape'));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'q'));
% A number with no demo does nothing
keyFcn(menuFigure, struct('Key','7','Character','7'));
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, 'q'));

% Make sure plot opened up
assert(isequal(get(menuFigure,'Number'),figNum));

%% TEST case: A demo that stops with an error does not stop the menu
figNum = 20006;
titleString = sprintf('TEST case: A demo that stops with an error does not stop the menu');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

evalin('base', 'clear demoTestRecord');
brokenList = [{'script_demo_TestMenu_broken', 'A demo that stops', 'about 1 s'}; testDemoList];
printedText = evalc('menuResult = fcn_VD_demoMenu(brokenList, Responses=''1|2|q'');');
assert(contains(printedText, 'Demo 1 (script_demo_TestMenu_broken) stopped with an error:'));
assert(contains(printedText, 'This test demo always stops here.'));
assert(isequal(menuResult.DemosRun, {'script_demo_TestMenu_broken','script_demo_TestMenu_alpha'}));
assert(isequal(evalin('base','demoTestRecord'), {'A2'}));

%% TEST case: While a demo runs, its run arrow blinks and the rest waits
figNum = 20007;
titleString = sprintf('TEST case: While a demo runs, its run arrow blinks and the rest waits');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

evalin('base', 'clear demoTestPeek');
peekList = [{'script_demo_TestMenu_peek', 'A demo that looks at the menu', 'about 1 s'}; testDemoList];
evalc('menuResult = fcn_VD_demoMenu(peekList, Responses=''1|q'');');
demoTestPeek = evalin('base', 'demoTestPeek');
assert(strcmp(demoTestPeek{1}, 'running'), 'the running demo''s mark is "%s"', demoTestPeek{1});
assert(strcmp(demoTestPeek{2}, 'Status: running demo 1.'));
assert(strcmp(demoTestPeek{3}, 'off'), 'Close was active while a demo ran');
assert(1==demoTestPeek{4}, 'no blink timer while the demo ran');
% Afterward the timer is gone and the demo is marked done
assert(isempty(timerfindall('Name','demoMenu_blink')), 'the blink timer was left behind');
assert(isequal(menuResult.Shown, [true; false; false]));
evalin('base', 'clear demoTestPeek');

%% TEST case: The speed set in one demo carries to the next from the menu
figNum = 20008;
titleString = sprintf('TEST case: The speed set in one demo carries to the next from the menu');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

evalin('base', 'clear demoTestSpeeds');
speedList = {'script_demo_TestMenu_speed', 'A demo that sets the speed', 'about 1 s'};
% Run it twice from the menu: the first run starts at 1x and sets 3x; the
% second starts at 3x
evalc('fcn_VD_demoMenu(speedList, Responses=''1|1|q'');');
assert(isequal(evalin('base','demoTestSpeeds'), [1 3]), 'the speed did not carry to the next demo');
% Once the menu closes, there is no session speed (a demo run on its own
% starts at 1x)
assert(~isappdata(groot, 'demoPanelsSessionSpeed'), 'the session speed was left behind');
evalin('base', 'clear demoTestSpeeds');

%% TEST case: The menu is wide enough for its longest title (MF1)
figNum = 20010;
titleString = sprintf('TEST case: The menu is wide enough for its longest title');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)
% A title much longer than the old fixed 620-pixel menu could show
longDemoList = testDemoList;
longDemoList{2,2} = ['A very long demo title that goes on and on, much longer than the old fixed ' ...
    'menu width could show without cutting it off'];
menuResult = fcn_VD_demoMenu(longDemoList, MenuTitle='Test demos', WaitForChoice=false, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
rowText = findobj(menuFigure,'Tag','demoMenu_demo2');
textExtent = get(rowText, 'Extent');      % the words' own width, in pixels
textPixels = getpixelposition(rowText);   % the box that shows them
screenSize = get(groot, 'ScreenSize');
menuPixels = getpixelposition(menuFigure);
% Either the words fit in their box, or the menu already fills the screen
assert(textExtent(3) <= textPixels(3) || menuPixels(3) >= screenSize(3) - 41, ...
    'the long title is cut off: %.0f pixels of words in a %.0f-pixel box', textExtent(3), textPixels(3));
assert(menuPixels(3) > 620, 'the menu did not widen for the long title');
delete(menuFigure);

%% TEST case: A long list scrolls, by bar, wheel and keys
figNum = 20011;
titleString = sprintf('TEST case: A long list scrolls, by bar, wheel and keys');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)
longDemoList = repmat(testDemoList, 20, 1); % 40 demos
menuResult = fcn_VD_demoMenu(longDemoList, MenuTitle='Test demos', WaitForChoice=false, MaxRowsShown=8, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
slider = findobj(menuFigure,'Tag','demoMenu_slider');
wheelFcn = get(menuFigure, 'WindowScrollWheelFcn');
keyFcn = get(menuFigure, 'WindowKeyPressFcn');
% The window has the height of 8 rows, not of 40, and fits the screen
menuPixels = getpixelposition(menuFigure);
screenSize = get(groot, 'ScreenSize');
assert(menuPixels(4) < 500 && menuPixels(4) < screenSize(4));
% At the start, rows 1 to 8 are whole in the window; the others are not in it
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 1:8));
% The wheel moves it by 2 rows per notch, and never past the ends
wheelFcn(menuFigure, struct('VerticalScrollCount', 1));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 3:10));
wheelFcn(menuFigure, struct('VerticalScrollCount', -5));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 1:8));
% The keys
keyFcn(menuFigure, struct('Key','downarrow','Character',''));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 2:9));
keyFcn(menuFigure, struct('Key','uparrow','Character',''));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 1:8));
keyFcn(menuFigure, struct('Key','pagedown','Character',''));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 11:18));
keyFcn(menuFigure, struct('Key','pageup','Character',''));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 1:8));
keyFcn(menuFigure, struct('Key','end','Character',''));
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 33:40));
assert(abs(get(slider,'Value')) < 0.5); % the bar follows
% A row that was scrolled to is chosen by a click
fcn_INTERNAL_press(menuFigure, 'demoMenu_demo40');
assert(strcmp(getappdata(menuFigure,'demoMenuState').Choice, '40'));
% The bar: its top is the list's start
set(slider, 'Value', get(slider,'Max'));
sliderFcn = get(slider, 'Callback');
sliderFcn(slider, []);
assert(isequal(fcn_INTERNAL_rowsInView(menuFigure), 1:8));
% The bar does not cover the rows
sliderPixels = getpixelposition(slider, true);
rowPixels = getpixelposition(findobj(menuFigure,'Tag','demoMenu_row1'), true);
assert(rowPixels(1) + rowPixels(3) <= sliderPixels(1) + 1);
% Make sure plot opened up
assert(isequal(get(menuFigure,'Number'),figNum));
delete(menuFigure);
% A list that fits has no bar, and the wheel does not move it
menuResult = fcn_VD_demoMenu(testDemoList, WaitForChoice=false, FigNum=figNum);
assert(isempty(findobj(menuResult.MenuFigure,'Tag','demoMenu_slider')));
wheelFcn = get(menuResult.MenuFigure, 'WindowScrollWheelFcn');
wheelFcn(menuResult.MenuFigure, struct('VerticalScrollCount', 3));
assert(isequal(fcn_INTERNAL_rowsInView(menuResult.MenuFigure), 1:2));
delete(menuResult.MenuFigure);

%% TEST case: A long list opens at the next demo, and counts those shown
figNum = 20012;
titleString = sprintf('TEST case: A long list opens at the next demo, and counts those shown');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)
% 40 demos with names of their own; the memory file says the first 25 are shown
longDemoList = repmat(testDemoList, 20, 1);
longDemoList(:,1) = arrayfun(@(n) sprintf('script_demo_none%.0f', n), (1:40)', 'UniformOutput', false);
shownScripts = longDemoList(1:25,1);
save(memoryFile, 'shownScripts');
menuResult = fcn_VD_demoMenu(longDemoList, MemoryFile=memoryFile, WaitForChoice=false, MaxRowsShown=8, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
rowsInView = fcn_INTERNAL_rowsInView(menuFigure);
assert(all(ismember(25:27, rowsInView)), 'demo 26 is next, but rows %s are in view', mat2str(rowsInView));
assert(strcmp(get(findobj(menuFigure,'Tag','demoMenu_status'),'String'), 'Status: 25 of 40 demos shown; next is demo 26.'));
assert(isequal(get(menuFigure,'Number'),figNum));
delete(menuFigure);
delete(memoryFile); % for automatic testing only: made by this section

%% TEST case: With more than 9 demos, a number is typed, then Enter
figNum = 20013;
titleString = sprintf('TEST case: With more than 9 demos, a number is typed, then Enter');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)
longDemoList = repmat(testDemoList, 20, 1); % 40 demos
menuResult = fcn_VD_demoMenu(longDemoList, MenuTitle='Test demos', WaitForChoice=false, MaxRowsShown=8, FigNum=figNum);
menuFigure = menuResult.MenuFigure;
keyFcn = get(menuFigure, 'WindowKeyPressFcn');
pressKeys = @(characters) arrayfun(@(c) keyFcn(menuFigure, struct('Key',c,'Character',c)), characters);
statusNow = @() get(findobj(menuFigure,'Tag','demoMenu_status'),'String');
choiceNow = @() getappdata(menuFigure,'demoMenuState').Choice;
assert(contains(get(findobj(menuFigure,'Tag','demoMenu_help'),'String'), 'type its number, then Enter'));
% The first digit runs nothing; both digits, then Enter, choose demo 14, whose
% row is scrolled into view
pressKeys('1');
assert(isempty(choiceNow()) && strcmp(statusNow(), 'Demo 1: press Enter to run it.'));
pressKeys('4');
assert(isempty(choiceNow()) && strcmp(statusNow(), 'Demo 14: press Enter to run it.'));
assert(ismember(14, fcn_INTERNAL_rowsInView(menuFigure)));
keyFcn(menuFigure, struct('Key','return','Character',char(13)));
assert(strcmp(choiceNow(), '14'));
assert(isempty(getappdata(menuFigure,'demoMenuState').Typed)); % the next number starts afresh
% Digits that make no demo's number are not taken: 0 first, or 41
pressKeys('041');
assert(strcmp(statusNow(), 'Demo 4: press Enter to run it.'));
% Backspace takes the last digit back; with none left, the usual status
pressKeys('0');
assert(strcmp(statusNow(), 'Demo 40: press Enter to run it.'));
keyFcn(menuFigure, struct('Key','backspace','Character',char(8)));
assert(strcmp(statusNow(), 'Demo 4: press Enter to run it.'));
keyFcn(menuFigure, struct('Key','backspace','Character',char(8)));
assert(strcmp(statusNow(), 'Status: no demo shown yet; next is demo 1.'));
% Escape clears a number first, and closes the menu only without one
pressKeys('2');
keyFcn(menuFigure, struct('Key','escape','Character',char(27)));
assert(strcmp(choiceNow(), '14') && startsWith(statusNow(), 'Status:'));
keyFcn(menuFigure, struct('Key','escape','Character',char(27)));
assert(strcmp(choiceNow(), 'q'));
% Enter alone still means the next demo; a click needs no Enter
keyFcn(menuFigure, struct('Key','return','Character',char(13)));
assert(strcmp(choiceNow(), 'enter'));
pressKeys('3');
fcn_INTERNAL_press(menuFigure, 'demoMenu_demo12');
assert(strcmp(choiceNow(), '12') && isempty(getappdata(menuFigure,'demoMenuState').Typed));
assert(isequal(get(menuFigure,'Number'),figNum));
delete(menuFigure);

%% TEST case: Wrong inputs and choices are errors
figNum = 20009;
titleString = sprintf('TEST case: Wrong inputs and choices are errors');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
[testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup(); %#ok<ASGLU> for automatic testing only (the same line in every section)

badCases = {
    {{'only one column'}},                         'VD:demoMenu:badList';
    {testDemoList(:,1:2)},                         'VD:demoMenu:badList';
    {testDemoList, 'Responses', 3},                'VD:demoMenu:badOption';
    {testDemoList, 'MaxRowsShown', 0},             'VD:demoMenu:badOption';
    {testDemoList, 'Responses', 'x'},              'VD:demoMenu:badChoice';
    {testDemoList, 'Responses', '3'},              'VD:demoMenu:badChoice'};
for ith_case = 1:size(badCases,1)
    flag_errored = false;
    try
        fcn_VD_demoMenu(badCases{ith_case,1}{:});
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
% This function exists to show a menu, so it always makes a figure: an
% empty FigNum means "the figure with this Tag"
figNum = 80001;
fprintf(1,'Figure: %.0f: FAST mode, empty figNum\n',figNum);
testDemoList = fcn_INTERNAL_testSetup(); % for automatic testing only

menuResult = fcn_VD_demoMenu(testDemoList, FigureTag='test_demoMenu_fast', WaitForChoice=false, FigNum=[]);
assert(strcmp(get(menuResult.MenuFigure,'Tag'),'test_demoMenu_fast'));
close(menuResult.MenuFigure);

%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: FAST mode, figNum=-1\n',figNum);
testDemoList = fcn_INTERNAL_testSetup(); %#ok<NASGU> for automatic testing only (used inside the evalc text)

% FigNum=-1 skips the input checks; the menu still works
evalin('base', 'clear demoTestRecord');
evalc('menuResult = fcn_VD_demoMenu(testDemoList, Responses=''1|q'', FigNum=-1);');
assert(isequal(menuResult.DemosRun, {'script_demo_TestMenu_alpha'}));

%% Compare speeds of normal mode and fast mode
figNum = 80003;
fprintf(1,'Figure: %.0f: FAST mode comparisons\n',figNum);
testDemoList = fcn_INTERNAL_testSetup(); % for automatic testing only

Niterations = 5;

normalTimer = tic;
for ith_test = 1:Niterations
    fcn_VD_demoMenu(testDemoList, FigureTag='test_demoMenu_speed', Responses='q', FigNum=[]);
end
slow_method = toc(normalTimer);

fastTimer = tic;
for ith_test = 1:Niterations
    fcn_VD_demoMenu(testDemoList, FigureTag='test_demoMenu_speed', Responses='q', FigNum=-1);
end
fast_method = toc(fastTimer);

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

    %% Fails because the list has two columns, not three
    fcn_VD_demoMenu({'script_demo_VD_quarterCar', 'Measure a path'});

    %% Fails because 9 is not a demo of this menu
    fcn_VD_demoMenu(testDemoList, Responses='9');

    %% Fails because the option name is misspelled
    fcn_VD_demoMenu(testDemoList, Answers='1');

end

% For automatic testing only: take the temporary folder off the path, and
% the record out of the base workspace
[~, ~, testFolder] = fcn_INTERNAL_testSetup();
rmpath(testFolder);
evalin('base', 'clear demoTestRecord');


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

%% fcn_INTERNAL_rowsInView
function rowsInView = fcn_INTERNAL_rowsInView(menuFigure)
% The numbers of the demos whose rows are whole inside the viewport
viewPixels = getpixelposition(findobj(menuFigure,'Tag','demoMenu_viewport'), true);
numDemos = size(getappdata(menuFigure,'demoMenuState').DemoList, 1);
isInView = false(1, numDemos);
for ith_demo = 1:numDemos
    rowPixels = getpixelposition(findobj(menuFigure,'Tag',sprintf('demoMenu_row%.0f', ith_demo)), true);
    isInView(ith_demo) = rowPixels(2) >= viewPixels(2) - 1 && rowPixels(2) + rowPixels(4) <= viewPixels(2) + viewPixels(4) + 1;
end
rowsInView = find(isInView);
end % Ends fcn_INTERNAL_rowsInView

%% fcn_INTERNAL_press
function fcn_INTERNAL_press(menuFigure, controlTag)
% Presses a button, or clicks a demo's row, by calling its callback as a
% click would (a row's words click through their ButtonDownFcn)
controlHandle = findobj(menuFigure, 'Tag', controlTag);
controlCallback = get(controlHandle, 'Callback');
if isempty(controlCallback)
    controlCallback = get(controlHandle, 'ButtonDownFcn');
end
controlCallback(controlHandle, []);
end % Ends fcn_INTERNAL_press

%% fcn_INTERNAL_testSetup
function [testDemoList, testDemoFiles, testFolder, memoryFile] = fcn_INTERNAL_testSetup()
% For automatic testing only: tiny demo scripts in a temporary folder, put
% on the path; made once, and found again by every later section (a
% release check runs each section as a separate test). Two add their
% letter and the option number they were given (demoMenuChoice) to the
% base-workspace list demoTestRecord; one stops with an error; one looks
% at the menu while it runs (its mark, the status, the Close button, the
% blink timers); one records the menu session's speed, then sets 3x. They
% print nothing.
testFolder = fullfile(tempdir, 'test_fcn_VD_demoMenu');
testDemoFiles = {'script_demo_TestMenu_alpha', 'script_demo_TestMenu_beta'};
testDemoList = {
    'script_demo_TestMenu_alpha', 'The first test demo',  'about 1 s';
    'script_demo_TestMenu_beta',  'The second test demo', 'about 1 s'};
memoryFile = fullfile(testFolder, 'answersSoFar_test.mat');
if ~isfolder(testFolder)
    mkdir(testFolder);
end
testDemoText = ['if ~exist(''demoTestRecord'',''var''), demoTestRecord = {}; end\n' ...
    'demoTestRecord{end+1} = [''%s'' demoMenuChoice];\n' ...
    'clear demoMenuChoice\n'];
testLetters = {'A', 'B'};
for ith_file = 1:2
    fcn_INTERNAL_writeDemo(testFolder, testDemoFiles{ith_file}, sprintf(testDemoText, testLetters{ith_file}));
end
fcn_INTERNAL_writeDemo(testFolder, 'script_demo_TestMenu_broken', sprintf('clear demoMenuChoice\nerror(''This test demo always stops here.'');\n'));
fcn_INTERNAL_writeDemo(testFolder, 'script_demo_TestMenu_peek', sprintf(['clear demoMenuChoice\n' ...
    'demoTestPeek = {get(findall(groot,''Tag'',''demoMenu_mark1''),''UserData''), ' ...
    'get(findall(groot,''Tag'',''demoMenu_status''),''String''), ' ...
    'get(findall(groot,''Tag'',''demoMenu_close''),''Enable''), ' ...
    'numel(timerfindall(''Name'',''demoMenu_blink''))};\n']));
fcn_INTERNAL_writeDemo(testFolder, 'script_demo_TestMenu_speed', sprintf(['clear demoMenuChoice\n' ...
    'if ~exist(''demoTestSpeeds'',''var''), demoTestSpeeds = []; end\n' ...
    'demoTestSpeeds(end+1) = getappdata(groot,''demoPanelsSessionSpeed'');\n' ...
    'setappdata(groot,''demoPanelsSessionSpeed'',3);\n']));
if ~contains(path, testFolder)
    addpath(testFolder);
end
rehash;
end % Ends fcn_INTERNAL_testSetup

%% fcn_INTERNAL_writeDemo
function fcn_INTERNAL_writeDemo(testFolder, scriptName, scriptText)
% Writes one test demo script, unless it is already there as written
scriptFile = fullfile(testFolder, [scriptName '.m']);
if isfile(scriptFile) && strcmp(fileread(scriptFile), scriptText)
    return
end
fileID = fopen(scriptFile, 'w');
fprintf(fileID, '%s', scriptText);
fclose(fileID);
end % Ends fcn_INTERNAL_writeDemo
