function sfcn_VD_frictionFromMoment(block)
%%%%%%%%%%%%%% S-Function sfcn_VD_frictionFromMoment %%%%%%%%%%%%%%
% Purpose:
%   The friction estimator inside the Simulink models: calls
%   fcn_VD_tireBrushFrictionFromMoment, as the MATLAB estimators
%   (fcn_VD_tireBrushFrictionFromMoment, ...dt7dof...) do when they
%   are given the wheel slip, so MATLAB and Simulink share one solution.
%
% INPUTS (each N x 1, one row per tire; N comes from the model):
%   1: aligning moment, N-m
%   2: slip angle, rad
%   3: wheel slip, (R omega - V)/V, no units
%   4: normal force, N
%
% OUTPUT:
%   1: friction coefficient (N x 1); NaN where there is nothing to read
%
% PARAMETER:
%   1: vehicle, a structure with Ca, Cx, contact_patch_length and,
%      optionally, friction_ratio (1 if absent, as in the models' tires)

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_frictionFromMoment
%   % * First write (W142, Q325 A): takes the place of the chain "fric est
%   %   Calculate Xis" and sfcn_estimateFrictionForce, which ignored the
%   %   wheel slip
%
% 2026_12_23 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_frictionFromMoment
%   % * Comments name the shared wheel and brush-tire functions (W017)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_frictionFromMoment
%   % * Inner functions named and closed as in the IVSG template (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

fcn_INTERNAL_setup(block);

end % Ends main function

%% Function: fcn_INTERNAL_setup
function fcn_INTERNAL_setup(block)
block.NumDialogPrms = 1;
block.DialogPrmsTunable = {'Nontunable'};
block.NumInputPorts = 4;
block.NumOutputPorts = 1;
block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;
for ith_port = 1:4
	block.InputPort(ith_port).DirectFeedthrough = true;
end
block.SampleTimes = [-1 0];
block.SimStateCompliance = 'DefaultSimState';
block.RegBlockMethod('SetInputPortDimensions', @fcn_INTERNAL_setInputPortDimensions);
block.RegBlockMethod('Outputs', @fcn_INTERNAL_output);

end % Ends fcn_INTERNAL_setup

%% Function: fcn_INTERNAL_setInputPortDimensions
function fcn_INTERNAL_setInputPortDimensions(block, portNumber, dimensions)
% The output is as wide as the aligning-moment input
block.InputPort(portNumber).Dimensions = dimensions;
if portNumber==1
	block.OutputPort(1).Dimensions = dimensions;
end

end % Ends fcn_INTERNAL_setInputPortDimensions

%% Function: fcn_INTERNAL_output
function fcn_INTERNAL_output(block)
vehicle = block.DialogPrm(1).Data;
if ~isfield(vehicle, 'friction_ratio')
	vehicle.friction_ratio = 1;
end
block.OutputPort(1).Data = fcn_VD_tireBrushFrictionFromMoment(block.InputPort(2).Data, block.InputPort(4).Data, ...
	block.InputPort(1).Data, block.InputPort(3).Data, vehicle, FigNum=-1);

end % Ends fcn_INTERNAL_output
