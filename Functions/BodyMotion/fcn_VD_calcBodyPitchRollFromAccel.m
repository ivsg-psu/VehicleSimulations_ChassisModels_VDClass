function [bodyPitch, bodyRoll, forwardAccel, sidewaysAccel] = fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, options)
%% fcn_VD_calcBodyPitchRollFromAccel
% Estimates how a vehicle's body (the sprung mass) pitches and rolls on
% its wheels, from how the vehicle speeds up, brakes and turns. This is a
% quasi-static approximation: the body angle is a fixed number of degrees
% per g of acceleration (a stand-in for the suspension's stiffness and the
% height of the center of mass), with no suspension dynamics (no
% oscillation, no damping) and no tire forces.
%
%   * Forward acceleration = d(speed)/dt.
%   * Sideways acceleration = speed * yaw rate. This is the steady-turning
%     part only: the full sideways acceleration is speed * (yaw rate +
%     rate of change of the body slip angle), and the second term is
%     dropped (small except in quick transients and slides).
%   * Both are smoothed with a moving average over SmoothTime seconds,
%     roughly how long a real body takes to settle.
%   * Pitch = -PitchPerG * (forward acceleration / g): the nose goes down
%     when braking.
%   * Roll  =  RollPerG  * (sideways acceleration / g): the body leans to
%     the outside of the turn.
%
% Signs (ISO body axes, README C1, C2: x forward, y left, z up; angles
% positive by the right-hand rule): positive pitch, about y, is nose
% down; positive roll, about x, is right side down, which happens in a
% left turn. Positive yaw is counterclockwise seen from above.
%
% FORMAT:
%
%      [bodyPitch, bodyRoll, forwardAccel, sidewaysAccel] = ...
%           fcn_VD_calcBodyPitchRollFromAccel(timeValues, speed, yaw, ...
%           (PitchPerG=degrees), (RollPerG=degrees), ...
%           (BodyMotionScale=scale), (SmoothTime=seconds), (FigNum=figNum))
%
% INPUTS:
%
%      timeValues: K x 1 times, in seconds, strictly increasing.
%
%      speed: K x 1 forward speeds, in m/s.
%
%      yaw: K x 1 headings, in radians (unwrapped inside, so jumps of
%      2*pi are fine).
%
%     (OPTIONAL INPUTS, given as Name=Value pairs)
%
%      PitchPerG: body pitch in degrees per g of forward acceleration or
%      braking, 0 or more. Default 1.5 (a typical sedan: 1 to 2).
%
%      RollPerG: body roll in degrees per g of sideways acceleration, 0 or
%      more. Default 4 (a typical sedan: 3 to 6).
%
%      BodyMotionScale: multiplies both angles (for example 3, to make the
%      motion easier to see in an animation); 0 for a rigid body.
%      Default 1.
%
%      SmoothTime: seconds of the moving average on both accelerations, 0
%      or more. Default 0.5. The window is this many time steps, rounded
%      (at least one), using the median time step.
%
%      FigNum: a figure number to plot the accelerations and the angles.
%      Empty (default) for no figure; -1 for fast mode (no input checks,
%      no figure).
%
% OUTPUTS:
%
%      bodyPitch: K x 1 body pitch, in radians (+ nose down).
%
%      bodyRoll: K x 1 body roll, in radians (+ right side down).
%
%      forwardAccel: K x 1 smoothed forward acceleration, in m/s^2.
%
%      sidewaysAccel: K x 1 smoothed sideways acceleration, in m/s^2
%      (+ to the left, as in a left turn).
%
% DEPENDENCIES:
%
%      fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%      timeValues = (0:0.05:6)';
%      speed = max(10, 20 - 5*timeValues);
%      yaw = cumsum([0; 0.4*(timeValues(2:end) > 3).*diff(timeValues)]);
%      [bodyPitch, bodyRoll] = fcn_VD_calcBodyPitchRollFromAccel( ...
%          timeValues, speed, yaw, FigNum=1);
%
%     See the script: script_test_fcn_VD_calcBodyPitchRollFromAccel
%     for a full test suite.
%
% This function was written on 2026_12_11 by S. Brennan (drafted with
% Claude), extracted from fcn_AnimateCar3D_fillPathMotion (AnimateCar3D,
% 2026_11_20).
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_calcBodyPitchRollFromAccel
%   % * Wrote the code originally, extracted from AnimateCar3D's
%   %   % fcn_AnimateCar3D_fillPathMotion (same results, checked by
%   %   % AnimateCar3D's session in 5 cases; REQ_AnimateCar3D_W013)
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_calcBodyPitchRollFromAccel
%   % * Taken into VDClass (W091, D127): input checks moved to
%   %   % fcn_DebugTools_checkInputsToFunctions, as in the rest of the
%   %   % repo (D107); inputs must now be K x 1 columns; the ISO sign
%   %   % convention and the steady-turning form of the sideways
%   %   % acceleration stated in the header. Results unchanged.
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_calcBodyPitchRollFromAccel
%   % * Comments name the shared wheel and brush-tire functions (W017)

% TO-DO:
%
% 2026_12_11 by Sean Brennan, sbrennan@psu.edu
% - In fcn_VD_calcBodyPitchRollFromAccel
%   % * Optional: the vertical load on each wheel (front-rear and
%   %   % left-right load transfer) from the same accelerations, the
%   %   % center of mass height, wheelbase and track
%   %   % (fcn_VD_wheelsNormalForces holds the load-transfer formulas)
%   % * Optional: the gains from vehicle parameters (roll stiffness,
%   %   % pitch stiffness, center of mass height) instead of degrees per g



% Declare the inputs. This block only names the inputs and sets the
% option defaults: it has no class, size, or validator checks, so it
% adds little time to each call. The real input checks are in the
% gated section below, which can be skipped with FigNum=-1 or with
% the MATLABFLAG_VD_FLAG_CHECK_INPUTS environment variable.
arguments

    timeValues
    speed
    yaw
    options.PitchPerG = 1.5       % degrees of body pitch per g, speeding up or braking
    options.RollPerG = 4          % degrees of body roll per g sideways
    options.BodyMotionScale = 1   % multiplies both (3 to exaggerate; 0 for a rigid body)
    options.SmoothTime = 0.5      % seconds of moving average on the accelerations
    options.FigNum = []           % figure to plot; -1 for fast mode
end

%% Debugging and Input checks

% Check if flag_max_speed set. This occurs if the FigNum option is given
% a value of -1, which is not a valid figure number.
flag_max_speed = 0; % The default. This runs code with all error checking
if isequal(options.FigNum,-1)
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
    flag_check_inputs = 0; % Flag to perform input checking
    flag_max_speed = 1;
else
    % Check to see if we are externally setting debug mode to be "on"
    flag_do_debug = 0; % % % % Flag to plot the results for debugging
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

        % The three signals: K x 1 numbers, one per time
        fcn_DebugTools_checkInputsToFunctions(timeValues, '1column_of_numbers');
        numTimesGiven = length(timeValues(:,1));
        fcn_DebugTools_checkInputsToFunctions(speed, '1column_of_numbers', numTimesGiven);
        fcn_DebugTools_checkInputsToFunctions(yaw, '1column_of_numbers', numTimesGiven);

        % The times must increase (DebugTools has no type for this)
        if any(diff(timeValues) <= 0)
            error('fcn_VD_calcBodyPitchRollFromAccel: the timeValues input must be strictly increasing');
        end

        % The gains: one number each, 0 or more
        fcn_DebugTools_checkInputsToFunctions(options.PitchPerG, 'positive_1column_of_numbers', 1);
        fcn_DebugTools_checkInputsToFunctions(options.RollPerG, 'positive_1column_of_numbers', 1);
        fcn_DebugTools_checkInputsToFunctions(options.BodyMotionScale, 'positive_1column_of_numbers', 1);
        fcn_DebugTools_checkInputsToFunctions(options.SmoothTime, 'positive_1column_of_numbers', 1);
    end
end

% Does user want to show the plots?
flag_do_plots = 0; % Default is to NOT show plots
if (0==flag_max_speed)
    temp = options.FigNum;
    if ~isempty(temp) % Did the user NOT give an empty figure number?
        figNum = temp;
        flag_do_plots = 1;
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
gravity = 9.81;   % m/s^2
timeValues = double(timeValues(:));
speed = double(speed(:));
yaw = double(yaw(:));
numTimes = numel(timeValues);

%%%% Forward acceleration and yaw rate, by differences over time
if numTimes > 1
    acceleration = gradient(speed) ./ gradient(timeValues);
    yawRate = gradient(unwrap(yaw)) ./ gradient(timeValues);
    timeStep = median(diff(timeValues));
else
    % One time only: no change can be measured, so no acceleration
    acceleration = 0;
    yawRate = 0;
    timeStep = 1;
end

%%%% Smoothed over about SmoothTime seconds
smoothRows = max(1, round(options.SmoothTime/timeStep));
forwardAccel = movmean(acceleration, smoothRows).*ones(numTimes,1);
sidewaysAccel = movmean(speed.*yawRate, smoothRows).*ones(numTimes,1);

%%%% Body angles: fixed degrees per g
bodyPitch = -options.BodyMotionScale*deg2rad(options.PitchPerG)*forwardAccel/gravity;   % (+ nose down: braking)
bodyRoll = options.BodyMotionScale*deg2rad(options.RollPerG)*sidewaysAccel/gravity;     % (+ right side down: a left turn)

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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if flag_do_plots
    figHandle = figure(figNum);
    clf(figHandle);
    tiledHandle = tiledlayout(figHandle, 2, 1);
    title(tiledHandle, 'Body pitch and roll from accelerations');

    axesAccel = nexttile(tiledHandle);
    plot(axesAccel, timeValues, forwardAccel/gravity, timeValues, sidewaysAccel/gravity, 'LineWidth', 1.5);
    grid(axesAccel, 'on');
    ylabel(axesAccel, 'Acceleration (g)');
    legend(axesAccel, 'Forward', 'Sideways (+ left)', 'Location', 'best');

    axesAngles = nexttile(tiledHandle);
    plot(axesAngles, timeValues, rad2deg(bodyPitch), timeValues, rad2deg(bodyRoll), 'LineWidth', 1.5);
    grid(axesAngles, 'on');
    xlabel(axesAngles, 'Time (s)');
    ylabel(axesAngles, 'Body angle (deg)');
    legend(axesAngles, 'Pitch (+ nose down)', 'Roll (+ right side down)', 'Location', 'best');
end

if flag_do_debug
    fprintf(1,'ENDING function: %s, in file: %s\n\n',st(1).name,st(1).file);
end

end % Ends main function
