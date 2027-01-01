function sfcn_VD_steeringActuator(block)
%%%%%%%%%%%%%% S-Function sfcn_VD_steeringActuator %%%%%%%%%%%%%%
% Purpose:
%   The steering actuator inside the Simulink models (used only by
%   sub_VD_steeringActuator.slx). Once per deltaT it reads the steering
%   command, calls the actuator's MATLAB function, and holds the angle the
%   function returns until the next call, as the MATLAB solvers do with
%   their option SteeringSubsystem.
%
% INPUT:   the steering command, rad
% OUTPUT:  the road-wheel angle the tires get, rad
%
% PARAMETERS:
%   1: steeringActuator, from fcn_VD_steeringActuatorForSimulink
%   2: deltaT, s

% REVISION HISTORY:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_steeringActuator
%   % * First write (SUB-Q003)
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_VD_steeringActuator
%   % * Inner functions named and closed as in the IVSG template (W189)

% TO-DO:
%
% 2026_12_22 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

fcn_INTERNAL_setup(block);

end % Ends main function

%% Function: fcn_INTERNAL_setup
function fcn_INTERNAL_setup(block)
block.NumDialogPrms = 2;
block.DialogPrmsTunable = {'Nontunable','Nontunable'};
block.NumInputPorts = 1;
block.NumOutputPorts = 1;
block.InputPort(1).Dimensions = 1;
block.InputPort(1).DirectFeedthrough = true;
block.OutputPort(1).Dimensions = 1;
block.SampleTimes = [block.DialogPrm(2).Data 0];
block.SimStateCompliance = 'DefaultSimState';
block.RegBlockMethod('PostPropagationSetup', @fcn_INTERNAL_makeMemory);
block.RegBlockMethod('InitializeConditions', @fcn_INTERNAL_start);
block.RegBlockMethod('Outputs', @fcn_INTERNAL_output);

end % Ends fcn_INTERNAL_setup

%% Function: fcn_INTERNAL_makeMemory
function fcn_INTERNAL_makeMemory(block)
% The actuator's states, and whether it has any yet
steeringActuator = block.DialogPrm(1).Data;
block.NumDworks = 2;
block.Dwork(1).Name = 'stateValues';
block.Dwork(1).Dimensions = numel(steeringActuator.InitialStateValues);
block.Dwork(1).DatatypeID = 0;
block.Dwork(1).Complexity = 'Real';
block.Dwork(2).Name = 'flagHasStates';
block.Dwork(2).Dimensions = 1;
block.Dwork(2).DatatypeID = 0;
block.Dwork(2).Complexity = 'Real';

end % Ends fcn_INTERNAL_makeMemory

%% Function: fcn_INTERNAL_start
function fcn_INTERNAL_start(block)
steeringActuator = block.DialogPrm(1).Data;
block.Dwork(1).Data = steeringActuator.InitialStateValues(:);
block.Dwork(2).Data = double(steeringActuator.FlagInitialStates);

end % Ends fcn_INTERNAL_start

%% Function: fcn_INTERNAL_output
function fcn_INTERNAL_output(block)
steeringActuator = block.DialogPrm(1).Data;
if ~steeringActuator.FlagOn
	block.OutputPort(1).Data = block.InputPort(1).Data;   % not used: the switch after this block passes the command
	return
end
states = [];   % none yet: the actuator starts as its Parameters say
if block.Dwork(2).Data
	states = cell2struct(num2cell(block.Dwork(1).Data(:)), steeringActuator.StateNames(:), 1);
end
[block.OutputPort(1).Data, states] = feval(steeringActuator.FunctionName, block.InputPort(1).Data, states, ...
	steeringActuator.Parameters, block.DialogPrm(2).Data, 'FigNum', -1);
block.Dwork(1).Data = cellfun(@(name) states.(name), steeringActuator.StateNames(:));
block.Dwork(2).Data = 1;

end % Ends fcn_INTERNAL_output
