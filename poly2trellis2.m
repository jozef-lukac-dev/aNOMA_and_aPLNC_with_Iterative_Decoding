function trellis = poly2trellis2(k,n,K,vec)
% function poly2trellis2
% trellis = poly2trellis2(k,n,K,vec)
% Create trellis of the binary convolutional code according to the
% specifications.
% The notation respects the paper
% D. Daut; J. Modestino; L. Wismer:
% New short constraint length convolutional code constructions for 
% selected rational rates (Corresp.)
% https://ieeexplore.ieee.org/document/1056558
%
% Inputs:
% <k> - dataword length
% <n> - codeword length
% <K> - number of memory registers (= constrained length - 1)
% <vec> -- vector of <n> octal numbers.
%
% Outputs:
% <trellis> -- a valid trellis (similar to one generated from
% poly2trellis).
%
% See also poly2trellis

assert(numel(vec) == n, sprintf(...
    'vec should have %d elements, %d elements found.',n, numel(vec)));

numInputSymbols = 2^k;
numOutputSymbols = 2^n;
numStates = 2^(K-k);
nextStates = zeros(numStates,numInputSymbols);
outputs = zeros(numStates,numInputSymbols);

idc = (0:(2^K)-1).';
idc_b = bitshift(idc,-(K-k));
idc_state = bitand(idc, 2^(K-k)-1);
idc_nextState = bitshift(idc,-k);

polyDec = oct2dec(vec);
idc_outputs = ...
    sum( mod(compute_hamming_weight( bitand(idc, flip(polyDec(:).') ) ),2)  ...
      .* (2.^(0:n-1)), 2); %possibly without flip in flip(polyDec(:).') -- dfree is the same

nextStates(sub2ind([numStates,numInputSymbols],idc_state+1,idc_b+1)) = ...
    idc_nextState;
outputs(sub2ind([numStates,numInputSymbols],idc_state+1,idc_b+1)) = ...
    str2num(dec2base(idc_outputs,8));


trellis = struct('numInputSymbols',numInputSymbols,...
    'numOutputSymbols',numOutputSymbols,...
    'numStates',numStates,...
    'nextStates',nextStates,...
    'outputs',outputs);
end