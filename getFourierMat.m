function F_N = getFourierMat(N)
%function GETFOURIERMAT
% F_N = getFourierMat(N)
% Returns a matrix F_N, such that F_N * V does a Discrete Fourier Transform
% of V. The transform is unitary, so {F_N} l,k = 1/sqrt(N)
% exp(-1i*2*pi*l*k).
%Inputs:
% <N> -- number of rows/columns
%Outputs:
% <F_N> -- matrix N x N
%

% N = 6; idx_fold =3; A = getConvMat([1,2,3,4],N,idx_fold); Fn = getFourierMat(N); B = Fn * A * Fn'
    j = (0:N-1).';
    k = (0:N-1);

    F_N = 1/sqrt(N) * exp(-1i*2*pi/N* j .* k);
end