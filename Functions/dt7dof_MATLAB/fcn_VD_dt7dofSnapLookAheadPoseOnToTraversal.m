function target_lookAhead_pose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose,reference_traversal,...
    controller)
%% fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   This function finds nearest neighbour on the reference traversal to
%   vehicle pose at a look ahead distance.
%
% FORMAT:
%
%   target_lookAhead_pose = fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal(pose,...
%                           reference_traversal,controller)
%
% INPUTS:
%
%   pose: A 3x1 vector of current vehicle pose [X; Y; Phi]
%   reference_traversal: MATLAB structure containing X, Y, Yaw, and Station
%   of a reference path.
%   controller: MATLAB structure containing controller parameters.
%
% OUTPUTS:
%
%   target_lookAhead_pose: A 3x1 vector of target pose at a look ahead
%   distance defined by controller.
%
% DEPENDENCIES:
%
%   fcn_Path_snapPointOntoNearestPath
%   fcn_DebugTools_checkInputsToFunctions
%
% EXAMPLES:
%
%   See the script:
%   script_test_fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal for a full
%   test suite.
%
% This function was written on 2021/07/12 by Satya Prasad
% Questions or comments? szm888@psu.edu
%

% REVISION HISTORY:
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Renamed from fcn_VD_snapLookAheadPoseOnToTraversal so the name points to its folder (W043, D066)
%
% 2026_12_09 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Input checks use fcn_DebugTools_checkInputsToFunctions instead of
%   %   the deprecated fcn_VD_checkInputsToFunctions: same sizes and
%   %   signs; NaN inputs are now refused (W007)
%   % * Input checks can be switched off with the environment
%   %   flags MATLABFLAG_VD_FLAG_CHECK_INPUTS and ..._DO_DEBUG, as in
%   %   the IVSG template (Q121)
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Calls fcn_Path_snapPointOntoNearestPath instead of PathClass's
%   %   retired ...NearestTraversal, which printed a warning; same point
%   %   and heading (W135)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_dt7dofSnapLookAheadPoseOnToTraversal
%   % * Section titles and header as in the IVSG template; same code (W189)

% TO-DO:
%
% (none)

%% Debugging and Input checks
flag_do_debug = 0; % Flag to plot the results for debugging
flag_check_inputs = 1; % Flag to perform input checking
% Input checks and debugging can be switched off from outside, for
% long runs: setenv('MATLABFLAG_VD_FLAG_CHECK_INPUTS','0') and
% setenv('MATLABFLAG_VD_FLAG_DO_DEBUG','0') (IVSG template; Q121)
MATLABFLAG_VD_FLAG_CHECK_INPUTS = getenv("MATLABFLAG_VD_FLAG_CHECK_INPUTS");
MATLABFLAG_VD_FLAG_DO_DEBUG = getenv("MATLABFLAG_VD_FLAG_DO_DEBUG");
if ~isempty(MATLABFLAG_VD_FLAG_CHECK_INPUTS) && ~isempty(MATLABFLAG_VD_FLAG_DO_DEBUG)
    flag_do_debug = str2double(MATLABFLAG_VD_FLAG_DO_DEBUG);
    flag_check_inputs  = str2double(MATLABFLAG_VD_FLAG_CHECK_INPUTS);
end

if flag_do_debug
    st = dbstack; %#ok<*UNRCH>
    fprintf(1, 'STARTING function: %s, in file: %s\n', st(1).name, st(1).file);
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
    % Are there the right number of inputs?
    if 3~=nargin
        error('Incorrect number of input arguments.')
    end

    % Check the inputs
    fcn_DebugTools_checkInputsToFunctions(pose, '1column_of_numbers', 3);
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
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Find nearest neighbour on the traversal at a look ahead distance
% location of the vehicle if it continues in the same direction
lookAhead_pose = pose+...
    controller.look_ahead_distance*[cos(pose(3)); sin(pose(3)); 0];
% point on the traversal that is nearest to 'lookAhead_pose'
[closest_path_point,~,~,first_path_point_index] = ...
    fcn_Path_snapPointOntoNearestPath(lookAhead_pose(1:2)',...
    [reference_traversal.X, reference_traversal.Y], -1);
% its heading is the traversal's own, where the segment it lies on starts
path_point_yaw = reference_traversal.Yaw(min(first_path_point_index,length(reference_traversal.Yaw)));
target_lookAhead_pose = [closest_path_point, path_point_yaw]';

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
if flag_do_debug
    fprintf(1, 'ENDING function: %s, in file: %s\n\n', st(1).name, st(1).file);
end

end % Ends main function
