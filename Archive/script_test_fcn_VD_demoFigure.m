% script_test_fcn_VD_demoFigure.m
% tests fcn_VD_demoFigure: the named window a demo draws in, which is not
% moved when the same demo runs again (W106, D137).

% REVISION HISTORY:
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_test_fcn_VD_demoFigure
%   % * First write (W106)

% TO-DO:
%
% 2026_12_12 by Sean Brennan, sbrennan@psu.edu
% - (none)

%% Set up the workspace
close all

%% Code demos start here
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____                              ____   __    _____          _
%  |  __ \                            / __ \ / _|  / ____|        | |
%  | |  | | ___ _ __ ___   ___  ___  | |  | | |_  | |     ___   __| | ___
%  | |  | |/ _ \ '_ ` _ \ / _ \/ __| | |  | |  _| | |    / _ \ / _` |/ _ \
%  | |__| |  __/ | | | | | (_) \__ \ | |__| | |   | |___| (_) | (_| |  __/
%  |_____/ \___|_| |_| |_|\___/|___/  \____/|_|    \_____\___/ \__,_|\___|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 1XXXXXX: DEMO cases\n');

%% DEMO case: a new, named window
figNum = 10001;
titleString = sprintf('DEMO case: a new, named window');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = fcn_VD_demoFigure("A demo's window", WindowSize=[700 500], FigNum=figNum);
assert(isequal(get(figHandle,'Number'), figNum));
assert(strcmp(get(figHandle,'Name'), 'A demo''s window') && strcmp(get(figHandle,'NumberTitle'), 'off'));
assert(isequal(get(gcf,'Number'), figNum));

%% Test cases start here. These are very simple, usually trivial
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  _______ ______  _____ _______ _____
% |__   __|  ____|/ ____|__   __/ ____|
%    | |  | |__  | (___    | | | (___
%    | |  |  __|  \___ \   | |  \___ \
%    | |  | |____ ____) |  | |  ____) |
%    |_|  |______|_____/   |_| |_____/
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all;
fprintf(1,'Figure: 2XXXXXX: TEST mode cases\n');

%% TEST case: the same demo again: cleared, but not moved
figNum = 20001;
titleString = sprintf('TEST case: the same demo again keeps its window''s place and size');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

firstHandle = fcn_VD_demoFigure("Demo one", WindowSize=[700 500], FigNum=figNum);
plot(axes(firstHandle), 1:3);
set(firstHandle, 'Position', [130 150 520 410]);   % the user arranges it
drawnow;
placeBefore = get(firstHandle, 'Position');
secondHandle = fcn_VD_demoFigure("Demo one", WindowSize=[700 500], FigNum=figNum);
drawnow;
assert(isequal(firstHandle, secondHandle));
assert(isequal(get(secondHandle, 'Position'), placeBefore));
assert(isempty(findall(secondHandle, 'Type', 'axes')));   % cleared

%% TEST case: another demo takes the window over: its size, the same corner
figNum = 20002;
titleString = sprintf('TEST case: another demo gets the size it needs, from the same top left corner');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = fcn_VD_demoFigure("Demo one", WindowSize=[500 350], FigNum=figNum);
screenSize = get(groot, 'ScreenSize');
set(figHandle, 'Position', [60 screenSize(4)-480 400 350]);
drawnow;
placeBefore = get(figHandle, 'Position');
fcn_VD_demoFigure("Demo two", WindowSize=[560 400], FigNum=figNum);
drawnow;
placeAfter = get(figHandle, 'Position');
assert(strcmp(get(figHandle, 'Name'), 'Demo two'));
assert(all(abs(placeAfter(3:4) - [560 400]) <= 1));
assert(abs(placeAfter(1) - placeBefore(1)) <= 1);
assert(abs(sum(placeAfter([2 4])) - sum(placeBefore([2 4]))) <= 1);

%% TEST case: no WindowSize: the window is only named and cleared
figNum = 20003;
titleString = sprintf('TEST case: without WindowSize, the size is left alone');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = figure(figNum);
set(figHandle, 'Position', [100 120 480 360]);
drawnow;
placeBefore = get(figHandle, 'Position');
fcn_VD_demoFigure('Demo three', FigNum=figNum);   % text in single quotes works too
assert(isequal(get(figHandle, 'Position'), placeBefore));
assert(strcmp(get(figHandle, 'Name'), 'Demo three'));

%% TEST case: larger than the screen: made to fit
figNum = 20004;
titleString = sprintf('TEST case: a window larger than the screen is made to fit');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);

figHandle = fcn_VD_demoFigure("A very large demo", WindowSize=[20000 20000], FigNum=figNum);
drawnow;
screenSize = get(groot, 'ScreenSize');
placeHere = get(figHandle, 'Position');
assert(all(placeHere(3:4) <= max(screenSize(3:4), [400 300])));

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% (none: the figure is what this function is for)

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9
close all;

%% Fail conditions
if 1==0
	%% No name
	fcn_VD_demoFigure("");

	%% A size with one number
	fcn_VD_demoFigure("Demo", WindowSize=700);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
