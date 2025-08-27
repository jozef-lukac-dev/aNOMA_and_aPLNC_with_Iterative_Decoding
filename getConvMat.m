function [convMat] = getConvMat(a_seq, N_inputs, fold_idx)
% function GETCONVMAT
% [convMat] = getConvMat(a_seq, N_inputs, fold_idx)
% Returns a convolution matrix <convMat> for the sequence <a_seq> and the
% length of input sequence/vector <N_inputs> such that
% out = convMat * in does convolution out = a_seq (conv) in
% If the <fold_idx> is given, the matrix is folded starting with that index
% so to be a circular matrix. E.g.
% getConvMat([1,2,3],5)
% getConvMat([1,2,3],5,2)
% Inputs:
%  <a_seq> -- vector, a sequence for convolution
%  <N_inputs> -- number of input sequence/vector
%  <fold_idx> -- optional argument, index of the folding (the resulting
%  matrix is square then)
% Outputs:
%  <convMat> -- convolution matrix of size 
%  (len(a_seq) + N_inputs-1) x N_inputs or N_inputs x N_inputs.
%
    len_a = numel(a_seq);
    convMat = toeplitz([a_seq(:); zeros(N_inputs-1,1)], [a_seq(1); zeros(N_inputs-1,1)]);
    if nargin > 2
        if N_inputs < len_a
            error('The folded matrix will not be cirulant.');
        end
        N = size(convMat,1);
        if fold_idx < 0 || fold_idx > N
            error('Fold-idx is not valid (%d, N: %d)', fold_idx, N);
        end
        
        fold_idx_aux = min([fold_idx, N-N_inputs]);
        up_part = convMat(1:fold_idx_aux-1,:);
        low_part = convMat(fold_idx_aux+N_inputs:end,:);
        convMat = convMat(fold_idx_aux:fold_idx_aux+N_inputs-1,:);
        convMat(end-size(up_part,1)+1:end,:) = convMat(end-size(up_part,1)+1:end,:) + up_part;
        convMat(1:size(low_part),:) = convMat(1:size(low_part),:) + low_part;

        add_rotation = max([0,fold_idx-fold_idx_aux]);
        convMat = circshift(convMat, -add_rotation, 1);
    end
end