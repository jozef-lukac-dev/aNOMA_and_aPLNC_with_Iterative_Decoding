function w = generate_correlated_noise(sz_1src, alpha, tauNorm)
% function generate_correlated_noise
% w = generate_correlated_noise(sz_1src, alpha, tauNorm)
% Generate correlated noise samples (just for 2 sources).
% Inputs:
%  <sz_1src> -- size for one source
%  <tauNorm> -- delay parameter, tau
%  <alpha> -- roff-off parameter of RRCS pulse.
%
% Outputs:
%  <w> -- cat(ndims(w1)+1,w1,w2), w1 and w2 are of size sz_1src.
%

next_dim = length(sz_1src)+1;
N_samps = sz_1src(1);
N_max = 10;
n_rng = (-N_max:N_max)';
a_n = a_seq2(n_rng,alpha,tauNorm);

N_all_noise_realizations = prod(sz_1src(2:end));

c_2_n = get_c2_seq(a_n,n_rng);
c_1_n = a_n;

N_1_aux = 3*N_max;
N_2_aux = 3*N_max;
N_add_samps = N_1_aux + N_2_aux;
v1_samps = 1/sqrt(2)*( randn(N_samps+N_add_samps,N_all_noise_realizations) + ...
                    1i*randn(N_samps+N_add_samps,N_all_noise_realizations) );
v2_samps = 1/sqrt(2)*( randn(N_samps+N_add_samps,N_all_noise_realizations) + ...
                    1i*randn(N_samps+N_add_samps,N_all_noise_realizations) );
w1 = v1_samps(N_1_aux+1:N_samps+N_1_aux,:);
w2 = convn(v1_samps,c_1_n(:)) + convn(v2_samps,c_2_n(:));
w = cat(next_dim,reshape(w1,sz_1src), reshape(w2(N_max+1+N_1_aux:N_samps+N_max + N_1_aux,:),sz_1src) );

% % ---- works for small sizes: N_samps --- 
% n_rng = (-N_samps+1:N_samps-1)';
% a_n = a_seq2(n_rng,alpha,tauNorm);
% col = flip(a_n(1:N_samps)).';
% row = a_n(N_samps:end);
% A = toeplitz(col, row);
% 
% covMat = [eye(N_samps), A; A', eye(N_samps)];
% % R = chol(covMat);
% mu = zeros(1,2*N_samps);
% w_aux = (1/sqrt(2))* ( ...
%         mvnrnd(mu,covMat,prod(sz_1src(2:end))).' + ...
%     1i* mvnrnd(mu,covMat,prod(sz_1src(2:end))).' ); %2*N_samps x N_frames
% 
% % w_aux = R * (1/sqrt(2))* (  randn(2 * N_samps, prod(sz_1src(2:end))) + ...
% %            +  1i*randn(2 * N_samps, prod(sz_1src(2:end))) );
% w = cat(next_dim, ...
%     reshape(w_aux(1:N_samps,:),sz_1src),...
%     reshape(w_aux(N_samps+1:end,:),sz_1src) );

end

% V_{1,n}, V_{2,n} -- IID, uncorrelated noise samples, zero-mean, unit
% variance: R_{V_1}[n] = delta[n] = R_{V_2}[n], R_{V_1,V_2} = 0
% -- correlation functions (auto and cross).
% W_{1,n} = b_{1,n} conv V_{1,n} + b_{2,n} conv V_{2,n};
% W_{2,n} = c_{1,n} conv V_{1,n} + c_{2,n} conv V_{2,n};
% so
% R_{W_1} = R_{b_1}[n] + R_{b_2}[n];
% R_{W_2} = R_{c_1}[n] + R_{c_2}[n];
% R_{W_1, W_2} = R_{b_1,c_1}[n] + R_{b_2,c_2}[n];
%
% We want: R_{W_1} = delta[n], R_{W_2} = delta[n], R_{W_1,W_1}[n] = a_n.
% set b_{1,n} = delta[n], b_{2,n} = 0,
% --> c_{1,-n} = conj(a_n) = a_n     (a_n -- real)
% find c_{2,n), that satisfies:
% c_{1,n} conv conj(c_{1,-n})   +   c_{2,n} conv conj(c_{2,-n}) = delta[n];
%

function c2_n = get_c2_seq(a_n,a_n_idc)
    R_a_n = conv(a_n, flip(a_n));
    N_max = max(a_n_idc);
    n_rng_aux = (-2*N_max:2*N_max)';
    d_n = n_rng_aux == 0;
    C2_sq_om = @(om) sum((d_n - R_a_n).*exp(-1i*n_rng_aux.*om),1);
    C2_sq_aux_om = @(om) C2_sq_om(om).*(C2_sq_om(om)>=0);

%     stem(d_n - R_a_n );
% 
%     om_rng = linspace(-pi,pi,100);
%     plot(om_rng,C2_sq_aux_om(om_rng))

    c2_n = 1/(2*pi) * real(integral(@(om) sqrt(C2_sq_aux_om(om)).*exp(1i*a_n_idc.*om),...
        -pi,pi,'ArrayValued',true));
%     stem(conv(c2_n,flip(c2_n)) - (d_n - R_a_n))
end