N_PSK = 4;
% no idea why it depends on N_b and N_max
N_frames = 100;
N_b = 1000;
tauNorm_2min1 = 0.5;
alpha = 0.6;
% eta = 1;
% phi = 0;
SNR_dB_perBit = 60;
eta = 0.90;
phi = 0.5;

N_src = 2;
h_vec = [1, eta*exp(1i*phi)];
b = randi([0,1], N_b, N_frames, N_src); % generate b
N_bit_group = log2(N_PSK);
N_q = N_b / N_bit_group;
SNR_dB_perSymb = SNR_dB_perBit + 10*log10(N_bit_group);
% SNR_dB_perSymb = SNR_dB_perBit;
sigma_w2 = abs(h_vec(1))^2  * 10^(-SNR_dB_perSymb/10);
w = generate_correlated_noise([N_q, N_frames], alpha, tauNorm_2min1);
% group bits from b and interpret it as d
d = permute(...
        sum(...
            reshape( permute(b, [1, 4, 2, 3]),... %make the second dim free
                N_bit_group, N_b/N_bit_group, N_frames, N_src ) ...
            .* (2.^(0:N_bit_group-1).'),...
        1), [2, 3, 4, 1]); % shift the first dim to the end 
q = exp(1i*2*pi/N_PSK *d); % create channel symbols
q_alph = exp(1i*2*pi/N_PSK*(0:N_PSK-1));

N_max = 9;
n_rng = (-N_max:N_max).';
a_n_21 = a_seq2(n_rng, alpha,  tauNorm_2min1);
a_n_12 = a_seq2(n_rng, alpha, -tauNorm_2min1);
% a_n_21 = a_seq(n_rng, alpha,  tauNorm_2min1);
% a_n_12 = a_seq(n_rng, alpha, -tauNorm_2min1);

q_2_conv_a_n_12 = convn(q(:,:,2), a_n_12,'full');
q_1_conv_a_n_21 = convn(q(:,:,1), a_n_21,'full');
y = cat(3,...
    h_vec(1) * q(:,:,1) + h_vec(2)*q_2_conv_a_n_12(N_max+1:end-N_max,:)...
        + sqrt(sigma_w2)*w(:,:,1),...
    h_vec(1) * q_1_conv_a_n_21(N_max+1:end-N_max,:) + h_vec(2) * q(:,:,2)...
        + sqrt(sigma_w2)*w(:,:,2)...
    );
A_21 = getConvMat(a_n_21, N_q);
A_12 = getConvMat(a_n_12, N_q);
E = eye(N_q);
Z = zeros(N_q);
A = [E, A_12(N_max+1:end-N_max,:);  
     A_21(N_max+1:end-N_max,:), E];
D_aux = [1/h_vec(1)*E, Z; Z, 1/h_vec(2)*E];
% assume [y_1; y_2] = A * [q_1; q_2], and solve for [q_1; q_2]
q_est_1d = D_aux *( A \ [y(:,:,1); y(:,:,2)] );
[~,d_est_1d] = min( abs( q_est_1d - reshape(q_alph,1,1,[])) ,[],3) ;
d_est_1d = d_est_1d -1;
q_est = cat(3, q_est_1d(1:N_q,:), q_est_1d(N_q+1:end,:));
d_est = cat(3, d_est_1d(1:N_q,:), d_est_1d(N_q+1:end,:));

tol = 1e-1;

b_est = zeros(N_b, N_frames, N_src);
if N_PSK == 2
b_est(1:N_bit_group:end,:,:) = real(q_est) < 0;
end
if N_PSK == 4
% test lower bit
% b_est(1:N_bits_group:end,:,:) = (abs(q_est - (-1i)) < tol) | (abs(q_est - (+1i)) < tol);
b_est(1:N_bit_group:end,:,:) = abs(imag(q_est) ) > abs(real(q_est));
% test upper bit
% b_est(2:N_bits_group:end,:,:) = (abs(q_est - (-1i)) < tol) | (abs(q_est - (-1 )) < tol);
b_est(2:N_bit_group:end,:,:) = (imag(q_est)  + real(q_est))< 0;
end
% equal_symbo_logIdc = abs(q_est - q) < tol;
equal_symbo_logIdc = d_est == d;
N_err_symb_count = sum(~equal_symbo_logIdc,'all');
N_err_bit_count = sum(bitxor(b_est, b),'all');
% fprintf('N_error symbols: %d\n', N_err_symb_count);
fprintf('symbol err. rate: %.6f\n', N_err_symb_count/(N_q*N_frames*N_src));
fprintf('bit err. rate: %.6f\n', N_err_bit_count/(N_b*N_frames*N_src));



