function [roadHeights, roadSlopes] = fcn_VD_roadSurfaceRandomHeight(stations, options)
%% fcn_VD_roadSurfaceRandomHeight
% The height and the slope of a smooth but random road, at any places along
% it. The road is a sum of sine waves of different lengths, each with a
% random start (phase), so it never jumps, has a slope everywhere, and does
% not repeat in an obvious way. The same Seed always gives the same road.
%
%      height(s) = sum over the waves of  A_i*sin(2*pi*s/L_i + phase_i)
%
% The wave lengths L_i run from the shortest to the longest in equal ratios.
% Longer waves are higher: A_i grows as the square root of L_i (a simple
% choice so that the short waves do not dominate; not fitted to measured
% roads). All waves are then scaled together to the asked roughness.
%
% A wheel driving at a constant speed U is at station s = U*t, so its road
% input is the height at U*t, and the height's rate of change is U*slope.
%
% FORMAT:
%
%      [roadHeights, roadSlopes] = fcn_VD_roadSurfaceRandomHeight(stations, ...
%          (RMSHeight=...), (WaveLengths=...), (NumWaves=...), (Seed=...), (FigNum=...))
%
% INPUTS:
%
%      stations: N x 1, the places along the road, in m, in any order.
%
%      (OPTIONAL INPUTS, Name=Value)
%
%      RMSHeight: the road's roughness: the root mean square of its height
%      over a long road, in m. Default 0.02.
%
%      WaveLengths: [shortest longest] of the waves, in m. Default [3 20].
%
%      NumWaves: how many waves, a whole number, 2 or more. Default 12.
%
%      Seed: a whole number, 0 or more, that picks the road. Default 1.
%      MATLAB's own random numbers (rand, randn) are not disturbed.
%
%      FigNum: [] (default) plots nothing. A number plots the height and
%      the slope in that figure. -1 is fast mode: input checks are skipped
%      and nothing is plotted.
%
% OUTPUTS:
%
%      roadHeights: N x 1, in m.
%
%      roadSlopes: N x 1, the height's change per meter of road (no units).
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      stations = (0:0.05:100)';
%      roadHeights = fcn_VD_roadSurfaceRandomHeight(stations, RMSHeight=0.03, Seed=4);
%
%     See the script: script_test_fcn_VD_roadSurfaceRandomHeight
%     for a full test suite.
%
% This function was written on 2026_12_27 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu
%
% IVSG template: function v1.2 (2026-12-16)

% REVISION HISTORY:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_roadSurfaceRandomHeight
%   % * First write (W180), the road under the one-wheel animation

% TO-DO:
%
% 2026_12_27 by Sean Brennan, sbrennan@psu.edu
% - (fill in items here)


% Declare the inputs. This block only names the inputs and sets the
% option defaults; the real input checks are in the gated section below.
arguments
	stations
	options.RMSHeight = 0.02
	options.WaveLengths = [3 20]
	options.NumWaves = 12
	options.Seed = 1
	options.FigNum = []
end

%% Debugging and Input checks
figNum = options.FigNum;
flag_max_speed = isequal(figNum,-1);
if flag_max_speed
	flag_do_debug = 0;
	flag_check_inputs = 0;
else
	% Check to see if we are externally setting debug mode to be "on"
	flag_do_debug = 0;
	flag_check_inputs = 1;
	MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
	MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
	if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
		flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
		flag_check_inputs = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
	end
end

if flag_do_debug
	st = dbstack; %#ok<*UNRCH>
	fprintf(1,'STARTING function: %s, in file: %s\n',st(1).name,st(1).file);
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
if flag_check_inputs
	isFiniteScalar = @(value) isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value);
	if ~isnumeric(stations) || ~iscolumn(stations) || ~all(isfinite(stations))
		error('fcn_VD_roadSurfaceRandomHeight:stations', 'stations must be a column of finite numbers, in m.');
	end
	if ~isFiniteScalar(options.RMSHeight) || options.RMSHeight < 0
		error('fcn_VD_roadSurfaceRandomHeight:rmsHeight', 'RMSHeight must be one number of meters, 0 or more.');
	end
	if ~isnumeric(options.WaveLengths) || numel(options.WaveLengths) ~= 2 || ~all(isfinite(options.WaveLengths)) ...
			|| options.WaveLengths(1) <= 0 || options.WaveLengths(2) <= options.WaveLengths(1)
		error('fcn_VD_roadSurfaceRandomHeight:waveLengths', 'WaveLengths must be [shortest longest], in m, more than 0 and increasing.');
	end
	if ~isFiniteScalar(options.NumWaves) || options.NumWaves < 2 || mod(options.NumWaves,1) ~= 0
		error('fcn_VD_roadSurfaceRandomHeight:numWaves', 'NumWaves must be a whole number, 2 or more.');
	end
	if ~isFiniteScalar(options.Seed) || options.Seed < 0 || mod(options.Seed,1) ~= 0
		error('fcn_VD_roadSurfaceRandomHeight:seed', 'Seed must be a whole number, 0 or more.');
	end
	if ~isempty(figNum) && ~(isFiniteScalar(figNum) && figNum >= 1 && mod(figNum,1) == 0)
		error('fcn_VD_roadSurfaceRandomHeight:figNum', 'FigNum must be empty, a whole number 1 or more, or -1 (fast mode).');
	end
end

% Does user want to show the plots?
flag_do_plots = ~flag_max_speed && ~isempty(figNum);

%% Main code
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   __  __       _
%  |  \/  |     (_)
%  | \  / | __ _ _ _ __
%  | |\/| |/ _` | | '_ \
%  | |  | | (_| | | | | |
%  |_|  |_|\__,_|_|_| |_|
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% The waves, one per column: lengths, random starts, and heights
waveLengths = logspace(log10(options.WaveLengths(1)), log10(options.WaveLengths(2)), options.NumWaves);
ownRandomNumbers = RandStream('mt19937ar', 'Seed', options.Seed);   % leaves MATLAB's own random numbers alone
phases = 2*pi*rand(ownRandomNumbers, 1, options.NumWaves);
amplitudes = sqrt(waveLengths);
% A sine of height A has a mean square of A^2/2, and those of different
% waves add up
amplitudes = amplitudes*options.RMSHeight/sqrt(sum(amplitudes.^2)/2);

waveNumbers = 2*pi./waveLengths;             % rad of wave per m of road
angles = stations*waveNumbers + phases;      % N x NumWaves
roadHeights = sin(angles)*amplitudes';
roadSlopes = cos(angles)*(amplitudes.*waveNumbers)';

%% Plot the results (for debugging)?
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   _____       _
%  |  __ \     | |
%  | |  | | ___| |__  _   _  __ _
%  | |  | |/ _ \ '_ \| | | |/ _` |
%  | |__| |  __/ |_) | |_| | (_| |
%  |_____/ \___|_.__/ \__,_|\__, |
%                            __/ |
%                           |___/
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
	figHandle = figure(figNum);
	clf(figHandle);
	[sortedStations, sortOrder] = sort(stations);
	heightAxes = subplot(2,1,1,'Parent',figHandle);
	plot(heightAxes, sortedStations, roadHeights(sortOrder), '-', 'LineWidth', 2);
	grid(heightAxes, 'on');
	ylabel(heightAxes, 'Road height [m]');
	slopeAxes = subplot(2,1,2,'Parent',figHandle);
	plot(slopeAxes, sortedStations, roadSlopes(sortOrder), '-', 'LineWidth', 2);
	grid(slopeAxes, 'on');
	xlabel(slopeAxes, 'Station [m]');
	ylabel(slopeAxes, 'Road slope [m/m]');
end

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

% (none)
