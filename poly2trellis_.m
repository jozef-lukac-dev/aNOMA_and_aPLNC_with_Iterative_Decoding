function trellis = poly2trellis_(ConstraintLengths, CodeGenerators)
% function POLY2TRELLIS_
% trellis = poly2trellis_(ConstraintLengths, CodeGenerators)
% Generate a convolutional code trellis. Imitate the poly2trellis from
% the Communication Toolbox. Code-rate k/n
% Inputs:
%  <ConstraintLengths>: 1 x k vector of constrained lengths (for each input
%  branch)
%  <CodeGenerators>: k x n matrix of code generators (in octal).
% Outputs:
%  <trelis> -- a valid trellis structure of the convolutional code.
%
k = numel(ConstraintLengths);
[k2, n] = size( CodeGenerators );
if k ~= k2
    error(['Incompatibile sizes. ConstraintLengths: %d, ',...
        'CodeGenerators: %d\n'], k, k2 );
end
K_sum = sum(ConstraintLengths);
K_max = max(ConstraintLengths);
N_delays = K_sum - k;

numInputSymbols = 2^k;
numOutputSymbols = 2^n;
numStates = 2^N_delays;
nextStates = zeros(numStates,numInputSymbols);
outputs = zeros(numStates,numInputSymbols);

CodeGenerators_dec = oct2dec(CodeGenerators);

idc = (0:(2^K_sum -1)).';
idc_b = bitshift(idc,-(K_sum-k)); %index of input word
idc_state = bitand(idc, 2^(K_sum-k) -1);
idc_nextState = bitshift(idc, -k);

bit_idc = zeros(k, K_max); %bit indices of b_word and state
for i=1:k
    bit_idc(i,ConstraintLengths(i)+1:end) = nan;
end
j = K_sum;
for i=1:K_sum
    if ~isnan(bit_idc(i))
        bit_idc(i) = j;
        j = j - 1;
    end
end

idc_outputs_aux = zeros(2^K_sum, n);
for iRow=1:k
    iRow_idc = get_specific_bits(idc, bit_idc(iRow,:));
    log_idc = mod(...
            compute_hamming_weight(...
                bitand(iRow_idc, CodeGenerators_dec(iRow,:)) ...
            )...
        ,2);
    idc_outputs_aux = mod(idc_outputs_aux + log_idc,2);
end
idc_outputs = sum(idc_outputs_aux .* (2.^(0:n-1)), 2);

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

function num_out = get_specific_bits(num_in, bit_idc)
    N_non_NaN = sum(~isnan(bit_idc));
    num_out = zeros( size(num_in) );
    for idx_ = 1:N_non_NaN
        logic_val = bitand(num_in, 2^(bit_idc(idx_)-1) )>0; 
        num_out = num_out + logic_val .* (2^(N_non_NaN-idx_));
    end
end