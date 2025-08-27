function trellis = poly2trellis_RSC_1DivN(n,K,g_vec)
% function poly2trellis_RSC_1DivN
% trellis = poly2trellis_RSC_1DivN(n,K,g_vec)
% Create trellis of the binary recursive systematic convolutional (RSC)
% code according to the specifications.
% The notation respects the paper
% M.S.C. Ho; S.S. Pietrobon; T. Giles:
% Improving the constituent codes of turbo encoders
% https://ieeexplore.ieee.org/document/775855
%
% <k> - dataword length == 1
% Inputs:
% <n> - codeword length
% <K> - number of memory registers (= constrained length + 1)
% <g_vec> -- vector of <1+n> octal numbers, first are the back-loop coeffs.
%
% Outputs:
% <trellis> -- a valid trellis (similar to one generated from
% poly2trellis).
%
% See also poly2trellis
%
%

k = 1;
% if nargin == 3
%     punct_mask = 2^K -1;
% end
numInputSymbols = 2^k;
numOutputSymbols = 2^(n);
numStates = 2^(K);

nextStates = zeros(numStates, numInputSymbols);
outputs = zeros(numStates, numInputSymbols);

ids = (0:2^(K+1)-1).';

g_vec_dec = oct2dec(g_vec);

input_symb = bitand(ids,1);
init_state_id = bitshift(ids, -1);
y0_aux = bitand(init_state_id,2^(K-1));
g0_back_loop_idc = bitshift(g_vec_dec(1),-1);
g00_back_loop_val = double( computeWeight(  bitand(init_state_id, g0_back_loop_idc)  ) );
init_reg = mod(g00_back_loop_val + input_symb, 2);
out_state_id = bitshift(init_state_id - y0_aux, 1) +  init_reg;

aux_out_state = init_reg + bitshift(init_state_id,1);
out_ids = uint32(input_symb);
for iOutBits = 2:n
    auxVal = mod(   computeWeight(  bitand(aux_out_state, g_vec_dec(iOutBits))  ),   2);
    out_ids = out_ids + bitshift(auxVal,iOutBits-1);
end

nextStates(sub2ind([numStates,2],init_state_id+1,input_symb+1)) = out_state_id;
outputs(sub2ind([numStates,2],init_state_id+1,input_symb+1)) = str2num(dec2base(out_ids,8));

trellis = struct('numInputSymbols', numInputSymbols,...
                 'numOutputSymbols', numOutputSymbols,...
                 'numStates', numStates,...
                 'nextStates', nextStates,...
                 'outputs', outputs);

end