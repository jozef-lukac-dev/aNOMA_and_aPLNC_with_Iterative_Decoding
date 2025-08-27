function lse = logsumexp(x, dim)
% function LOGSUMEXP
% lse = logsumexp(x[, dim])
% Compute logsumexp of a multi-D array <x> along dimension <dim> (default 
% is 1).
% Inputs:
%  <x> -- multi-D array
%  <dim> -- integer number >0, dimension along which to compute
%  log-sum-exp.
% Outputs:
%  <lse> -- same-dim as <x>, but the <dim>-dimension is 1. Log-sum-exp
%  values.
%
% Inspired by ( Nick Higham )
% https://www.mathworks.com/matlabcentral/fileexchange/84892-logsumexp-softmax
%    Reference:
%    P. Blanchard, D. J. Higham, and N. J. Higham.  
%    Accurately computing the log-sum-exp and softmax functions. 
%    IMA J. Numer. Anal., Advance access, 2020.

if nargin < 2
    dim = 1;
end
[maxVal, maxIdc] = max(x, [], dim);
lse = maxVal + log1p(sum( exp(x - maxVal), dim) - ones(size(maxIdc)));
end