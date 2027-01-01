function [query_time,avg_friction] = fcn_VD_udpReceiveFriction()
%% fcn_VD_udpReceiveFriction
% Receives one message from a road database over UDP: the friction ahead.
% The receiving address and port are set in the code below.
%
% FORMAT:
%
%      [query_time, avg_friction] = fcn_VD_udpReceiveFriction()
%
% INPUTS:
%
%      (none: it listens for up to 10 s)
%
% OUTPUTS:
%
%      query_time: the time at which the query for this message was sent
%
%      avg_friction: the average friction coefficient
%
% DEPENDENCIES:
%
%      (none)
%
% EXAMPLES:
%
%      See sfcn_udpDB2V_receiveWrapper, which calls it in parallel with a
%      Simulink model, and the script
%      script_test_fcn_VD_udpReceiveFriction
%
% This function was written on 2022_05_04 by Satya Prasad
% Questions or comments? sbrennan@psu.edu

% REVISION HISTORY:
%
% 2022_05_04 by Satya Prasad, szm888@psu.edu
% - wrote the code originally, as fcn_udpDB2V_receiveFriction
%
% 2027_01_01 by Sean Brennan, sbrennan@psu.edu (drafted with Claude)
% - In fcn_VD_udpReceiveFriction
%   % * Renamed from fcn_udpDB2V_receiveFriction, and given the IVSG template's
%   %   layout; same code (W189, Q448)

% TO-DO:
%
% (none)

%% Debugging and Input checks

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
% There are no inputs to check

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
%% Create receive socket
local_host = '10.0.0.160'; % Receiver IP-address
local_port = 5001; % Receiving port
timeout    = 10; % [seconds]
receive_socket = udp('','LocalHost',local_host,'LocalPort',local_port,...
                     'Timeout',timeout); % create UDP object with 'closed' status
receive_socket.EnablePortSharing = 'on';
receive_socket.InputBufferSize   = 1024;

%% Open-Receive-Close
fopen(receive_socket); % open the socket

try
    data_encoded = fread(receive_socket); % read data
    if ~isempty(data_encoded)
        data_decoded  = native2unicode(data_encoded,'UTF-8'); %#ok<N2UNI> % converts bytes to unicode representation
        data_received = str2double(split(data_decoded',','));
        query_time    = data_received(1);
        avg_friction  = data_received(2);
    end % NOTE: END IF statement '~isempty(data_encoded)'
catch ME
    rethrow(ME);
end

fclose(receive_socket); % close the socket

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
% Nothing is plotted here

end % Ends main function
