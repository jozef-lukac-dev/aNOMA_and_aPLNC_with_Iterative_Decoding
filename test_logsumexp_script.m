% from https://www.mathworks.com/matlabcentral/fileexchange/84892-logsumexp-softmax
% by Nick Higham

rng(5)

disp('Errors should be of order 1e-14.')

n = 100;
x = randn(n,1);

x(1:n-1) = -1e3;  % These elements underflow.
lse4 = logsumexp(x);
error_6 = lse4 - x(n)

x = [1e3 1 1];
lse5 = logsumexp(x);
if ~isfinite(lse5), error('Overflow.'), end

x = zeros(n,1);
lse6 = logsumexp(x);
error_8 = lse6 - log(n)

rnd = randn;
x = rnd*ones(n,1);
lse7 = logsumexp(x);
error_10 = lse7 - log(n*exp(rnd))

% another dim
n = 100;
c = 1000;
x = randn(n,n) + c*eye(n);
lse8 = logsumexp(x,1);
lse8_ = logsumexp(x,2);
error_11 = max(abs( lse8 - c * ones(1, n) ))
error_12 = max(abs( lse8_ - c * ones(n, 1) ))
error_11 = max(abs( lse8  - max(x,[],1) ))
error_12 = max(abs( lse8_ - max(x,[],2) ))

c = -1000;
x = randn(n,n) + c*eye(n);
lse9 = logsumexp(x,1);
lse9_ = logsumexp(x,2);
error_13 = max(abs( lse9  - max(x,[],1) ))
error_14 = max(abs( lse9_ - max(x,[],2) ))