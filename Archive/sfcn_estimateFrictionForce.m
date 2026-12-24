function sfcn_estimateFrictionForce(block)
%%%%%%%%%%%%%% S-Function sfcn_estimateFrictionForce %%%%%%%%%%%%%%
% Purpose:
%   Estimates the friction force at each tire from its aligning moment,
%   per the paper "Rapid Road Friction Estimation using Independent
%   Left/Right Steering Torque Measurements"
%   (https://www.tandfonline.com/doi/full/10.1080/00423114.2019.1580377).
%   Called by the dt7dof friction-estimation models
%   (mdl_VD_dt7dofModelWithSteeringControl, ...WithFullControl).
%
%   This is the per-wheel form of the single-track
%   sfcn_estimateFrictionForce_Bicycle (Functions/st5dof_Simulink): the
%   same equations, applied element by element, with the port widths taken
%   from the model (4 for dt7dof, 2 for a single track) instead of fixed at
%   2 (W066 part a, D207: the dt7dof models called this name, which had
%   never been in the repository).
%
%   Note: a tire with almost no slip angle (an unsteered rear tire driving
%   straight) carries almost no aligning moment, so its estimate is near
%   zero or NaN: the method needs the tire to be cornering.
%
% INPUTS (each N x 1, one row per tire):
%   INPUT 1: aligning moment, eq. 12 on page 9
%   INPUT 2: Xi1 in eq. 13a on page 9
%   INPUT 3: Xi2 in eq. 13a on page 9
%   INPUT 4: Xi3 in eq. 13b on page 9
%   INPUT 5: Xi4 in eq. 13b on page 9
%
% OUTPUTS:
%   OUTPUT 1: estimate of the frictional force (N x 1)
%
% Author of the equations' code: Satya Prasad (2020-07-26, the Bicycle
% version). Per-wheel form: 2026_12_17 by S. Brennan, drafted with Claude.

% REVISION HISTORY:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In sfcn_estimateFrictionForce
%   % * First write: the Bicycle estimator with port widths from the
%   %   model and its output sized to match (W066, D207)

% TO-DO:
%
% 2026_12_17 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

setup(block);

%% Function: setup
function setup(block)
block.NumInputPorts  = 5;
block.NumOutputPorts = 1;
block.SetPreCompInpPortInfoToDynamic;
block.SetPreCompOutPortInfoToDynamic;
% The width of each port comes from the model; the output is as wide as
% the aligning-moment input
block.RegBlockMethod('SetInputPortDimensions', @fcn_INTERNAL_setInputPortDimensions);
block.SampleTimes = [-1, 0];
block.SimStateCompliance = 'DefaultSimState';
block.RegBlockMethod('Outputs', @fcn_INTERNAL_output);

%% fcn_INTERNAL_setInputPortDimensions
function fcn_INTERNAL_setInputPortDimensions(block, portIndex, dimensions)
block.InputPort(portIndex).Dimensions = dimensions;
if portIndex == 1
	block.OutputPort(1).Dimensions = dimensions;
end

%% fcn_INTERNAL_output
function fcn_INTERNAL_output(block)
% One value per tire, all tires at once
Mz  = block.InputPort(1).Data;   % aligning moment of each tire
Xi1 = block.InputPort(2).Data;
Xi2 = block.InputPort(3).Data;
Xi3 = block.InputPort(4).Data;
Xi4 = block.InputPort(5).Data;
diffMzXi1 = Mz - Xi1;
diffMzXi1(diffMzXi1 == 0) = eps;   % no division by zero

% Equations 20 and 21, page 10
p = (-3*(Mz - Xi1).*Xi3 - Xi2.^2)./(3*diffMzXi1.^2);
q = (2*Xi2.^3 + 9*(Mz - Xi1).*Xi2.*Xi3 + 27*((Mz - Xi1).^2).*Xi4)./(27*diffMzXi1.^3);

frictionForce = NaN(size(Mz));
% Equation 19, page 10: the real root, by the sign of p
isNegative = p < 0;
if any(isNegative)
	frictionForce(isNegative) = -2*sign(q(isNegative)).*sqrt(-p(isNegative)/3) ...
		.*cosh(acosh(-1.5*(abs(q(isNegative))./p(isNegative)).*sqrt(-3./p(isNegative)))/3) ...
		- Xi2(isNegative)./(3*diffMzXi1(isNegative));
end
isPositive = p > 0;
if any(isPositive)
	frictionForce(isPositive) = -2*sqrt(p(isPositive)/3) ...
		.*sinh(asinh(1.5*(q(isPositive)./p(isPositive)).*sqrt(3./p(isPositive)))/3) ...
		- Xi2(isPositive)./(3*diffMzXi1(isPositive));
end
block.OutputPort(1).Data = frictionForce;
