function [codeMsg, finState, b_aux] = ...
    convenc2(msg,trellis, outForm, initState,terminateQ)
% function CONVENC2
% [codeMsg, finState, b_aux] = ...
%    convenc2(msg,trellis, outForm, initState,terminateQ)
% Encode a message using a convolutional code.
% Inputs:
%  <msg> -- N_b element binary message
%  <tellis> -- a valid trellis structure
%  <outForm> -- 'bin' (default)|'dec'|'oct'
%  <initState> -- zero-based, inital state index
%  <terminateQ> -- bolean, whether terminate trellis in zero state
% Outputs:
%  <codeMsg> -- vector, encoded message
%  <finState> -- final state index (0-based)
%  <b_aux> -- auxiliary inputs so to terminate trellis in zero state
%

if nargin ==2
   outForm = 'bin';
   initState = 0;
   terminateQ = false;
end
if nargin == 3
   initState = 0;
   terminateQ = false;
end

% Get info out of trellis structure
k = log2(trellis.numInputSymbols);
n = log2(trellis.numOutputSymbols);
outputs = trellis.outputs;
nextStates = trellis.nextStates+1;

Nregs = log2(trellis.numStates); %number of registers to store value

assert(mod(length(msg),k)==0,'Message length should be divisable by k.');

msgIdc = sum(reshape(msg(:),k,length(msg)/k) .* (2.^((k-1):-1:0)'),1) +1;

N_add = Nregs/k;
msgIdc_len = numel(msgIdc);
state_seq = zeros(msgIdc_len +1 +N_add,1);
state_seq(1) = initState +1;
output_seq = zeros(msgIdc_len +N_add,1);
for i=1:msgIdc_len
    state_seq(i+1)= nextStates(state_seq(i),msgIdc(i));
    output_seq(i) = outputs(state_seq(i),msgIdc(i));
end
if terminateQ
    b_aux = zeros(1,N_add);
    for i = 1:N_add
        auxArr = bitshift(nextStates(state_seq(msgIdc_len+i),:)-1,...
            -(Nregs-i*k)) == 0;
        b_aux(i) = find(auxArr);
        
        state_seq(msgIdc_len+i+1)= ...
            nextStates(state_seq(msgIdc_len+i),b_aux(i));
        output_seq(msgIdc_len+i) = ...
            outputs(state_seq(msgIdc_len+i),b_aux(i));
    end
    b_aux = b_aux-1;
    if iscolumn(msg)
        b_aux = b_aux.';
    end
else
    b_aux = [];
    state_seq = state_seq(1:msgIdc_len+1);
    output_seq = output_seq(1:msgIdc_len);
end

finState = state_seq(end)-1;

switch outForm
    case 'bin'
       codeMsg = reshape(dec2bin(oct2dec(output_seq))',[],1) -'0'; 
    case 'oct'
        % ok
        codeMsg = output_seq;
    case 'dec'
       codeMsg = oct2dec(output_seq); 
end
if isrow(msg)
    codeMsg = codeMsg.';
end
end