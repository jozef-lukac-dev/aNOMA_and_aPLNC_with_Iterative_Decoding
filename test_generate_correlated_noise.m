
alpha = 0.6;
tauNorm = 0.5;

N_samps = 50;
N_frames = 10^4; %10^3

w = generate_correlated_noise([N_samps,N_frames],alpha,tauNorm);
w1 = w(:,:,1);
w2 = w(:,:,2);
R_w2w1 = mean(permute(w2,[1,3,2]) .* permute(conj(w1),[3,1,2]),3); 
R_w1 = mean(permute(w1,[1,3,2]) .* permute(conj(w1),[3,1,2]),3);
R_w2 = mean(permute(w2,[1,3,2]) .* permute(conj(w2),[3,1,2]),3);

N_max = 20;
n_rng = (-N_max:N_max).';
a_n = a_seq2(n_rng,alpha,tauNorm);
delta_n = a_seq2(n_rng,alpha,0);

R_w2w1_ = getConvMat(a_n, N_samps); %conj flip
R_w1_ = getConvMat(delta_n, N_samps);
R_w2_ = R_w1_;

diffMat_21 = R_w2w1 - R_w2w1_(N_max+1:end-N_max,:);
diffMat_1 = R_w1 - R_w1_(N_max+1:end-N_max,:);
diffMat_2 = R_w2 - R_w2_(N_max+1:end-N_max,:);

diff_21 = sum( abs(diffMat_21), 'all');
diff_1 = sum( abs(diffMat_1), 'all');
diff_2 = sum( abs(diffMat_2), 'all');

abs_max_diff_21 = max(abs(diffMat_21(:)));
abs_max_diff_1  = max(abs(diffMat_1(:)));
abs_max_diff_2  = max(abs(diffMat_2(:)));

fprintf(['DiffError 2,1: %.6f\nDiffError 1   : %.6f\nDiffError 2   : %.6f\n'...
    'absMaxDiff 2,1: %.3f\nabsMaxDiff 1   : %.3f\nabsMaxDiff 2   : %.3f\n\n'],...
    diff_21, diff_1, diff_2,...
    abs_max_diff_21, abs_max_diff_1, abs_max_diff_2);
subplot(1,3,1); imagesc(abs(diffMat_21))
subplot(1,3,2); imagesc(abs(diffMat_1))
subplot(1,3,3); imagesc(abs(diffMat_2))
gcf;
colorbar
%%
% N_max = 5;
% n_rng = (-N_max:N_max)';
% tauNorm = 0.3;
% alpha = 0.6;
% a_n = a_seq2(n_rng,alpha,tauNorm);
% 
% a_inv_n = get_inv_seq(a_n,n_rng)
% a_inv_n_conv_a_n = conv(a_inv_n, a_n);
% stem(a_inv_n_conv_a_n)
%%
% stem((conv(a_inv_n, flip(a_inv_n)) + conv(a_n, flip(a_n)) )/2 );
R_a_n = conv(a_n, flip(a_n));
n_rng_aux = (-2*N_max:2*N_max)';
d_n = n_rng_aux == 0;
C2_sq_om = @(om) sum((d_n - R_a_n).*exp(-1i*n_rng_aux.*om),1);
C2_sq_aux_om = @(om) real(C2_sq_om(om).*(C2_sq_om(om)>=0));

% stem(d_n - R_a_n );

% om_rng = linspace(-pi,pi,100);
% plot(om_rng,C2_sq_aux_om(om_rng))

c2_n = 1/(2*pi) * real(integral(@(om) sqrt(C2_sq_aux_om(om)).*exp(1i*n_rng.*om),...
    -pi,pi,'ArrayValued',true));
stem(conv(c2_n,flip(c2_n)) - (d_n - R_a_n))

%%
om_rng = linspace(-pi,pi,200);

S_om = sum(  flip(a_n(:)) .* exp(1i*n_rng(:).*om_rng(:).'),1);
plot(om_rng,abs(S_om))

