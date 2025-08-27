function weight = compute_hamming_weight(A)
% function COMPUTE_HAMMING_WEIGHT
% weight = compute_hamming_weight(A)
% Computes hamming weight of numbers in the multidim-array <A>.
% Inputs:
%  <A> -- multidimensional array of non-negative integers.
% Outputs:
%  <weight> -- same dim. as <A>, -- hamming weights of <A>.
%

N_max_bit_idx = ceil( max( log2(A(:)) ) );
N_dims_A = ndims(A);
dim_shape = [ones(1,N_dims_A), N_max_bit_idx+1];
two_powers = reshape(2.^(0:N_max_bit_idx), dim_shape);
weight = sum(bitand(A, two_powers)>0, N_dims_A+1);

end