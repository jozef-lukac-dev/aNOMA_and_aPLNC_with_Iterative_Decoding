N = 100;

v = (randn(N,1) + 1i*randn(N,1));

F_N = getFourierMat(N);

fft_v = fft(v) ./sqrt(N);
fft_v_ = F_N * v;

sum_abs_err = sum( abs(fft_v - fft_v_) );
fprintf('sumAbsErr: %.6f\n', sum_abs_err);

%% check the fft over the second dimension
N = 100;
N3=  10;
mat = randn(N,N,N3) + 1i*randn(N,N,N3);

mat_F = fft(mat, [], 1);
mat_F_ = zeros(N,N, N3);
for iCol = 1:N
    for i3 = 1:N3
        mat_F_(:,iCol, i3) = fft(mat(:,iCol,i3));
    end
end
sum_abs_err = sum(abs(mat_F - mat_F_), 'all');
fprintf('sumAbsErr: %.6f\n', sum_abs_err)