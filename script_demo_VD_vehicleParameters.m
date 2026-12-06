% script_demo_VD_vehicleParameters.m
% View and edit a vehicle's parameters in a menu (fcn_VD_getStudentVehicle).
% This demo opens the menu on a temporary COPY of the Prius file, in the
% computer's temporary folder, so the file in Data is never changed. To
% edit your own vehicle, give fcn_VD_getStudentVehicle your own file
% instead of the copy.
%
% Run script_demo_VD first (once per MATLAB session): it installs the
% libraries this repo needs and puts the functions on the path.

% REVISION HISTORY:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In script_demo_VD_vehicleParameters
%   % * First write: moved out of the demo list in fcn_VD_demoRunExample,
%   %   so every menu option calls a script (Sean, 2026-12-05 23:45)

% TO-DO:
%
% 2026_12_05 by Sean Brennan, sbrennan@psu.edu
% - (add items here)

%% A temporary copy: changes made in the menu are saved to the copy only
demoVehicleFile = fullfile(tempdir, 'vehicleParameters_VDClassDemoCopy.mat');
copyfile(fullfile('Data', 'vehicleParameters_2013ToyotaPriusFour.mat'), demoVehicleFile, 'f');

%% The menu (any figure number but -1 opens it; -1 only loads the file)
vehicleParameters = fcn_VD_getStudentVehicle(demoVehicleFile, 1);
disp(vehicleParameters);
fprintf(1, 'The edited copy is in %s\n', demoVehicleFile);
