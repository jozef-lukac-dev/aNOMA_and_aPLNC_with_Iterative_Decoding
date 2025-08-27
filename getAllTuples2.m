function allTuples = getAllTuples2(varargin)
% function GETALLTUPLES2
% allTuples = getAllTuples2(rng1,rng2,...)
% Get all tuples from the ranges given as inputs.
% Inputs:
%  <rng_i> -- column vector or matrix of (n_i x m_i) elements.
% 
% n = n_1 * ... * n_N 
% N_cols = m_1 + ... + m_N
%
% Outputs:
%  <allTuples> -- n x N_cols matrix of tuples.
%

N = nargin;
n_i_vect = cell2mat(cellfun(@(x) size(x,1), varargin,'UniformOutput',false));
m_i_vect = cell2mat(cellfun(@(x) size(x,2), varargin,'UniformOutput',false));
n = prod(n_i_vect);
N_cols = sum(m_i_vect);

allTuples = zeros(n,N_cols);
m_cumSum = cumsum([1, m_i_vect]);
n_cumProd = flip(cumprod([1,flip(n_i_vect)]));
for i_src = 1:N
    N_rep = n/n_i_vect(i_src);
    n_rep_row = n_cumProd(i_src+1);
    auxVect = repmat( varargin{i_src}.', n_rep_row, N_rep/n_rep_row);
    allTuples(:,m_cumSum(i_src):m_cumSum(i_src)+m_i_vect(i_src)-1) ...
        = reshape(auxVect, [], n).';
end

end