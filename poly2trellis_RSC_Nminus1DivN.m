function trellis = poly2trellis_RSC_Nminus1DivN(n,K,h_vec)
% function poly2trellis_RSC_Nminus1DivN
% trellis = poly2trellis_RSC_Nminus1DivN(n,K,h_vec)
% Create trellis of the binary recursive systematic convolutional (RSC)
% code according to the specifications.
% The notation respects the paper
% M.S.C. Ho; S.S. Pietrobon; T. Giles:
% Improving the constituent codes of turbo encoders
% https://ieeexplore.ieee.org/document/775855
%
% <k> - dataword length == n-1
% Inputs:
% <n> - codeword length
% <K> - number of memory registers in backloop (= constrained length - 1)
% <h_vec> -- vector of <n> octal numbers, first are the back-loop coeffs.
%
% Outputs:
% <trellis> -- a valid trellis (similar to one generated from
% poly2trellis).
%
% See also poly2trellis
%
%

k = n-1;

numInputSymbols = 2^k;
numOutputSymbols = 2^(n);
numStates = 2^(K);

nextStates = zeros(numStates, numInputSymbols);
outputs = zeros(numStates, numInputSymbols);

ids = (0:2^(k + K)-1).';

h_vec_dec = oct2dec(h_vec(:));

h_vec_dec_shift_1 = bitshift(h_vec_dec,-1);


init_state_id = bitand(ids, 2^K-1);
input_symb = bitshift(ids, -K);

y0 = mod(sum(...
    [(dec2bin(input_symb)-'0') .* bitand(flip(h_vec_dec(2:end)).',1),...
    bitand(init_state_id,1)]...
    ,2),2);

final_state_id = zeros(2^(k+K),1);
for i_in_bit = 1:k
    final_state_id = bitxor( final_state_id, bitget(input_symb,k+1-i_in_bit) * h_vec_dec_shift_1(i_in_bit+1) );
end
final_state_id = bitxor( final_state_id, y0 * bitand(h_vec_dec(1),1) * h_vec_dec_shift_1(1));
final_state_id = bitxor( final_state_id, bitshift(init_state_id,-1) );
% final_state_id = 

output_id =  bitshift(input_symb,1) + y0;



nextStates(sub2ind([numStates,numInputSymbols],init_state_id+1,input_symb+1)) = final_state_id;
outputs(sub2ind([numStates,numInputSymbols],init_state_id+1,input_symb+1)) = str2num(dec2base(output_id,8));

trellis = struct('numInputSymbols', numInputSymbols,...
                 'numOutputSymbols', numOutputSymbols,...
                 'numStates', numStates,...
                 'nextStates', nextStates,...
                 'outputs', outputs);

end