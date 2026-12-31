function sfcn_VD_dt14dofRoad(block)
%% sfcn_VD_dt14dofRoad
% The road inside the Simulink model mdl_VD_dt14dofModel: the height under each
% tire, how fast it changes, and its friction. It calls the same MATLAB
% functions as fcn_VD_dt14dofRK4 does, so any road that function takes works
% here too (README B4).
%
% INPUTS (each 4 values, wheels FL RL RR FR):
%   1, 2: where each wheel is on the map, X and Y, m
%   3, 4: how fast it moves there, along X and along Y, m/s
%
% OUTPUTS (each 4 values):
%   1: road height, m     2: its rate, m/s     3: friction coefficient
%
% PARAMETER:
%   1: roadForSimulink, a structure from fcn_VD_dt14dofSimulink with fields
%      FeltRoad     : the road as the tires feel it
%      TrueRoad     : the road as it is, for its friction
%      Coordinates  : "XY", or "ST" where station and transverse are X and Y
%      HasFriction  : true if TrueRoad has a Friction layer
%      Friction     : 4 x 1, used if it has none
%
% This function was written on 2026_12_30 by S. Brennan, drafted with Claude
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2026_12_30 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_dt14dofRoad
%   % * First write (W156)

% TO-DO:
%
% (none)

fcn_INTERNAL_setup(block);
end % Ends main function

%% Functions follow

%% fcn_INTERNAL_setup
function fcn_INTERNAL_setup(block)
% What Simulink has to know about this block: 4 inputs, 3 outputs, no states
block.NumDialogPrms = 1;
block.DialogPrmsTunable = {'Nontunable'};
block.NumInputPorts = 4;
block.NumOutputPorts = 3;
for ith_port = 1:4
	block.InputPort(ith_port).Dimensions = 4;
	block.InputPort(ith_port).DirectFeedthrough = true;
end
for ith_port = 1:3
	block.OutputPort(ith_port).Dimensions = 4;
end
block.SampleTimes = [0 0];                                  % at every stage of every step
block.SimStateCompliance = 'DefaultSimState';
block.RegBlockMethod('Outputs', @fcn_INTERNAL_output);
end % Ends fcn_INTERNAL_setup

%% fcn_INTERNAL_output
function fcn_INTERNAL_output(block)
% Heights and rates at every stage; friction once per step, since the model
% holds it for each output step anyway
road = block.DialogPrm(1).Data;
places = [block.InputPort(1).Data(:), block.InputPort(2).Data(:)];
velocities = [block.InputPort(3).Data(:), block.InputPort(4).Data(:)];
[heights, heightRates] = fcn_VD_suspensionRoadMotion(road.FeltRoad, places, velocities, InputCoordinates=road.Coordinates, FigNum=-1);
block.OutputPort(1).Data = heights;
block.OutputPort(2).Data = heightRates;
if ~road.HasFriction
	block.OutputPort(3).Data = road.Friction;
elseif block.IsMajorTimeStep
	[~, ~, friction] = fcn_VD_roadSurface(road.TrueRoad, places, FigNum=-1);
	block.OutputPort(3).Data = friction;
end
end % Ends fcn_INTERNAL_output
