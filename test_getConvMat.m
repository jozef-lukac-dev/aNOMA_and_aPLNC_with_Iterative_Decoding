% f = [1, 2, 3];
N_f = 4; f = randn(N_f, 1);

N_inputs = 5;
% N_f-1 <= N_inputs -- valid

F = getConvMat(f, N_inputs);

v = randn(N_inputs,1);
y1 = conv(f, v);
y2 = F * v;
sumAbsErr = sum( abs( y1 - y2));
fprintf('SumAbsErr: %.6f\n\n', sumAbsErr);

% test that the folded matrix if a circulant one

% F_arr = zeros(N_inputs, N_inputs, N_inputs);
% N_max_fold_idx = floor((N_inputs + N_f-1)/2)-3;
% N_max_fold_idx = floor(N_inputs/2)+1;
N_max_fold_idx = N_f + N_inputs -1;
fold_idx_ok_bool = false(N_max_fold_idx,1);
for iFoldIdx = 1:N_max_fold_idx
    F = getConvMat(f, N_inputs, iFoldIdx); %F_arr(:,:,iFoldIdx)
    %check if F is circulant
    F_aux = zeros(N_inputs, N_inputs);
    col = F(:,1);
    for iCol = 1:N_inputs
        F_aux(:,iCol) = circshift(col,iCol-1);
    end
    absErr = sum(abs(F(:) - F_aux(:)));
    if absErr < eps
        fold_idx_ok_bool(iFoldIdx) = true;
    end
end
if all(fold_idx_ok_bool)
    fprintf('All folds are circular matrices.\n\n');
else
    fprintf('Some differences: ');
    fprintf('%d,', fold_idx_ok_bool );
    fprintf('\n');
end

%% test the folded matrix decomposition
fprintf('\n');
% A_c = F_N * Lambda * F_N^H
N_f = 10; f = 1e3*randn(N_f, 1);
N_inputs = 100;
iFoldIdx = 10; % a random index of the folding procedure
F_circ = getConvMat(f, N_inputs, iFoldIdx);
% 1/sqrt(N) * fft(.) -- the unitary DFT, sqrt(N) * ifft(.) -- the unitary
% iDFT
lam_diag1 =  fft(F_circ(1,:)); % sqrt(N) * 1/sqrt(N) * fft(.), 
lam_diag2 = N_inputs *ifft(F_circ(:,1)); % sqrt(N) * sqrt(N) * ifft(.)
v = zeros(N_inputs,1);
iFoldIdx_mod = mod(iFoldIdx-1, N_f) +1;
% iFoldIdx_mod = 10
N_start = N_f - iFoldIdx_mod+1;
N_end = N_f - N_start;
v(1:N_start) = f(iFoldIdx_mod:end);
v(end-N_end+1:end) = f(1:iFoldIdx_mod-1);
lam_diag3 = N_inputs * ifft(v);
lam_sum_abs_diff = sum(abs(lam_diag1(:) - lam_diag2(:)));
lam_sum_abs_diff2 = sum(abs(lam_diag1(:) - lam_diag3(:)));
fprintf('lambda_diagonal error (abs-sum): %.6f\n', lam_sum_abs_diff);
fprintf('lambda_diagonal error2 (abs-sum): %.6f\n', lam_sum_abs_diff2);

FourMat = getFourierMat(N_inputs);
F_ = FourMat * diag(lam_diag1) * (FourMat');
F_sum_abs_diff = sum( abs(F_circ - F_), 'all');
fprintf('F matrix error (abs-sum): %.6f\n', F_sum_abs_diff);

FourMat_err_sum_abs = sum(abs(FourMat * FourMat' - eye(N_inputs)),'all');
fprintf('FourMat check, sum-abs-err: %.6f\n', FourMat_err_sum_abs);

% imagesc(abs(F_circ - F_));
% colorbar;
