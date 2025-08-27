%SCCC
C_out = poly2trellis(3, [7, 5], 7); % RSC code, rate 1/2
% C_in = poly2trellis([3, 3], [7 0 5; 0 7 6], [7, 7]); %RSC code, rate 2/3 16-state
C_in = poly2trellis_RSC_Nminus1DivN(3,2, [7, 5, 3]);  %RSC code, rate 2/3 4-state



% do not terminate trellis
N_b = 1000;
N_frames = 10;
N_PSK = 4; % 2 or 4 (BPSK or 4-PSK)
SNR_dB_perBit = 20;
alg_APPdec_id = 1; %  {'Max*', 'True App', 'Max'};
N_decoder_iters = 5;
alpha = 0.6; % RRC roll-off parameter
tauNorm_2min1 = 0.0; % tau2 - tau1 = tau2; tau1=0;
eta = 0.95;
phi = 0.25;
% eta = 1;
% phi = 0*pi/2;
N_apx = 3; % 1 3 or 5


% str_id_methods = {'J-FSM', 'H-FSM', 'J-MG', 'H-MG'};
% str_id_methods = {'J-FSM'};
% str_id_methods = {'H-FSM'};
str_id_methods = {'J-MG'};
% str_id_methods = {'H-MG'};
% str_id_methods = {'J-DFT'};
% str_id_methods = {'H-DFT'};
% str_id_methods = {'SIC'};

use_RPP_Q = false;
% use_RPP_Q = true;
% RPP type
RPP_type_cell = {[], [2*pi/10, 2*pi/7], [2*pi/100, -2*pi/120; 2*pi/80, -2*pi/145]};
RPP_type_id = 1; % random phase: theta_n \in (0, 2*pi)
% RPP_type_id = 2; % theta_n = n * delta = \theta_n-1 + delta
% RPP_type_id = 3; % theta_n = \theta_n-1 + delta(n mod 2 +1)

% marg_metric_id = 1;  % logsumexp(x,3);
marg_metric_id = 2;  % logsumexp(1/sigma_w2 * x,3);
% marg_metric_id = 3;  % max(x, [], 3);
% marg_metric_id = 4;  % max(1/sigma_w2 * x, [], 3);




N_src = 2; % 2 sources, DO NOT CHANGE
terminateQ = false; %DO NOT CHANGE
h2 = eta * exp(1i*phi); %h1 = 1, h2 = h
h_vec = [1 h2].';
rate_out = log2(C_out.numInputSymbols) / log2(C_out.numOutputSymbols);
rate_in = log2(C_in.numInputSymbols) / log2(C_in.numOutputSymbols);
rate_overall = rate_in * rate_out;
N_max = 20;
n_rng = (-N_max:N_max).';
a_n_21 = a_seq2(n_rng, alpha,  tauNorm_2min1); % a_n^{(2,1)}
a_n_12 = a_seq2(n_rng, alpha, -tauNorm_2min1); % a_n^{(1,2)}
N_mem = (N_apx-1)/2;

N_c = N_b / rate_out;
N_b_tilde = N_c;
N_c_tilde = N_b_tilde / rate_in;
interl_perm = randperm(N_c);
interl_invPerm = zeros(N_c,1);
interl_invPerm(interl_perm) = (1:N_c).';


N_bit_group = log2(N_PSK);
N_J_out_bits = N_src *(1 + N_mem) *N_bit_group;
N_H_out_bits = 1 *(1 + N_mem) *N_bit_group;
J_oct_nums = str2num( dec2base( 2.^(N_J_out_bits-1:-1:0).', 8) );
H_oct_nums = str2num( dec2base( 2.^(N_H_out_bits-1:-1:0).', 8) );
C_J = poly2trellis2(N_src *N_bit_group, N_J_out_bits, ...
    N_J_out_bits, J_oct_nums);
C_H = poly2trellis2(1 *N_bit_group, N_H_out_bits, ...
    N_H_out_bits, H_oct_nums);

% C_J, C_J.nextStates, C_J.outputs

% APP decoders
termMeth_str_cell = {'Truncated', 'Terminated'};
algs_str_cell = {'Max*', 'True App', 'Max'};
appDec_out = comm.APPDecoder(...
    'TrellisStructure', C_out,...
    'TerminationMethod', termMeth_str_cell{terminateQ+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);
appDec_in = comm.APPDecoder(...
    'TrellisStructure', C_in,...
    'TerminationMethod', termMeth_str_cell{terminateQ+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);

appDec_J_FSM = comm.APPDecoder(...
    'TrellisStructure', C_J,...
    'TerminationMethod', termMeth_str_cell{terminateQ+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);
appDec_H_FSM = comm.APPDecoder(...
    'TrellisStructure', C_H,...
    'TerminationMethod', termMeth_str_cell{terminateQ+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);

b = randi([0,1], N_b, N_frames, N_src);
c = zeros(N_c, N_frames, N_src);
b_tilde = zeros(N_b_tilde, N_frames, N_src);
c_tilde = zeros(N_c_tilde, N_frames, N_src);

% SCCC; encode
for iSrc = 1:N_src
    for iFrame = 1:N_frames
        c(:,iFrame,iSrc) = convenc2(b(:,iFrame,iSrc), C_out);
        b_tilde(interl_perm, iFrame,iSrc) = c(:,iFrame,iSrc);
        c_tilde(:,iFrame,iSrc) = convenc2(b_tilde(:,iFrame,iSrc), C_in);
    end
end

% map to PSK channel symbols
d = permute(...
    sum(... 
        reshape( permute(c_tilde, [1,4,3,2]), ...
            N_bit_group, [], N_src, N_frames)...
        .* (2.^(0:N_bit_group-1).'),... %start from lowest bit first
    1),...
[2,4,3,1]);
q = exp(1i * 2*pi/N_PSK * d);
N_q = size(q, 1);

if use_RPP_Q %use random phase precoding, just for the second source
    if RPP_type_id == 1
        theta_vec1 = 2*pi*rand(N_q,1);
        theta_vec2 = 2*pi*rand(N_q,1);
    elseif RPP_type_id == 2
        theta_vec1 = RPP_type_cell{RPP_type_id}(1) * (0:N_q-1).';
        theta_vec2 = RPP_type_cell{RPP_type_id}(2) * (0:N_q-1).';
    elseif RPP_type_id == 3
        d1_ = RPP_type_cell{RPP_type_id}(2,1) * ceil( (0:N_q-1)./2 ).';
        d2_ = RPP_type_cell{RPP_type_id}(2,2) * ceil( [0,(0:N_q-2)]./2 ).';
        d1 = RPP_type_cell{RPP_type_id}(1,1) * ceil( (0:N_q-1)./2 ).';
        d2 = RPP_type_cell{RPP_type_id}(1,2) * ceil( [0,(0:N_q-2)]./2 ).';
        theta_vec1 = d1_ + d2_;
        theta_vec2 = d1 + d2;
    end
    exp_theta_vec2 = exp(1i*theta_vec2); % theta -- random phase, -> e^(1i*theta)
    q(:,:,2) = q(:,:,2) .* exp_theta_vec2;
    exp_theta_vec1 = exp(1i*theta_vec1); % theta -- random phase, -> e^(1i*theta)
    q(:,:,1) = q(:,:,1) .* exp_theta_vec1;
end

% add noise
SNR_dB_perSymb = SNR_dB_perBit * N_bit_group;
sigma_w2 = abs(h_vec(1))^2 * 10^(-SNR_dB_perSymb/10); %snr w.r.t. the first source
w = generate_correlated_noise([N_q, N_frames], alpha, tauNorm_2min1);
y = cat(3, ...
    h_vec(1)*q(:,:,1) + h_vec(2)*convn(q(:,:,2), a_n_12, 'same') + sqrt(sigma_w2)*w(:,:,1),...
    h_vec(1)*convn(q(:,:,1), a_n_21, 'same') + h_vec(2)*q(:,:,2) + sqrt(sigma_w2)*w(:,:,2)...
    );
switch marg_metric_id
    case 1
        margfunc = @(x) logsumexp(x,3);
    case 2
        margfunc = @(x) logsumexp(1/sigma_w2*x,3);
    case 3
        margfunc = @(x) max(x,[],3);
    case 4
        margfunc = @(x) max(1/sigma_w2*x,[],3);
end

%---- get_LLRs(y, h_vec, a_n_short, N_PSK, method_str, margfunc)
N_max_aux = (N_apx-1)/2;
idc = ( (N_max+1-N_max_aux):(N_max+1+N_max_aux) ).';
a_n_21_short = a_n_21(idc);

idc_extract_src_from_CTilde_J = ...
    reshape(...
        permute(...
            reshape(1:N_src * N_c_tilde, N_bit_group, N_src, []),...
        [1,3,2]),...
    [],N_src);

%% decode using J-FSM
if any(strcmp('J-FSM', str_id_methods))
    tStart = tic;
    if use_RPP_Q
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'J-FSM', margfunc, exp_theta_vec1, exp_theta_vec2);
    else
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'J-FSM', margfunc);
%         llr = get_LLRs_2src_closedFormApx(y, h_vec, a_n_21_short, N_PSK, 'J-FSM', []);
    end
    tElapsed = toc(tStart);
    fprintf('J-FSM: Time to compute llrs: %.4f sec (%d x %d)\n', tElapsed, size(llr,1), size(llr,2));
    
    % for 2 src, BPSK, (N_app = 3), tauNorm_21 = 0
    % llr(1:N_src*2:end,:) = -4*real(h_vec(1)*conj(y(:,:,1))) ...
    %     + abs(h_vec(2)*conj(y(:,:,2)) + conj(h_vec(2))) ...
    %     - abs(h_vec(2)*conj(y(:,:,2)) - conj(h_vec(2)));
    % llr(2:N_src*2:end,:) = -4*real(h_vec(2)*conj(y(:,:,2))) ...
    %     + abs(h_vec(1)*conj(y(:,:,1)) + conj(h_vec(2))) ...
    %     - abs(h_vec(1)*conj(y(:,:,1)) - conj(h_vec(2)));

    b_est = zeros(N_b, N_frames, N_src);
    b_est2 = zeros(N_b, N_frames, N_src);
    maxLLR_limit = 500;
    tStart = tic;
    for iFrame = 1:N_frames
        llr_cTilde_J_FSM = llr(:,iFrame);
        llr_cTilde_J = zeros(N_src * N_c_tilde, 1); %merged llr of c_tilde from all sources
        llr_c = zeros(N_c, N_src);
        llr_b = zeros(N_b, N_src);
        
        llr_cTilde_J_FSM_aux = llr(:,iFrame);
        llr_cTilde_J_aux = zeros(N_src * N_c_tilde, 1);
        llr_c_aux = zeros(N_c, N_src);
        llr_b_aux = zeros(N_b, N_src);
        for iIter = 1:N_decoder_iters
            [llr_cTilde_J, llr_cTilde_J_FSM] = appDec_J_FSM(llr_cTilde_J, llr_cTilde_J_FSM);
            llr_cTilde_J_FSM = limitValues(llr_cTilde_J_FSM, maxLLR_limit);
            llr_cTilde_J = limitValues(llr_cTilde_J, maxLLR_limit);
            % split llr_cTilde_J to indi-vindi sources
            for iSrc = 1:N_src
               [llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc))] = ...
                   appDec_in(llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc)));
               
               llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc)) = limitValues(llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc)), maxLLR_limit);
               llr_c(interl_invPerm, iSrc) = limitValues(llr_c(interl_invPerm, iSrc), maxLLR_limit);
               
               [llr_b(:,iSrc), llr_c(:, iSrc)] = ...
                   appDec_out(llr_b(:, iSrc), llr_c(:, iSrc));

               llr_c(:, iSrc) = limitValues(llr_c(:, iSrc), maxLLR_limit);
               llr_b(:,iSrc) = limitValues(llr_b(:,iSrc), maxLLR_limit);
            end
            [llr_cTilde_J_aux, llr_cTilde_J_FSM_aux] = appDec_J_FSM(llr_cTilde_J_aux, llr_cTilde_J_FSM_aux);
            for iSrc = 1:N_src
                % split llr_cTilde_J
                llr_cTilde = llr_cTilde_J_aux(idc_extract_src_from_CTilde_J(:,iSrc));
                llr_c_ = llr_c_aux(:,iSrc);
                llr_c_invPerm = llr_c_(interl_invPerm);
                llr_b_ = llr_b_aux(:,iSrc);
                [llr_c_invPerm, llr_cTilde] = appDec_in(llr_c_invPerm, llr_cTilde); %APP dec
                %update (already used vectors)
                llr_cTilde_J_aux(idc_extract_src_from_CTilde_J(:,iSrc)) = llr_cTilde;
                llr_c_(interl_invPerm) = llr_c_invPerm;
                [llr_b_, llr_c_] = appDec_out(llr_b_, llr_c_); %APP dec
                % update others
                llr_b_aux(:,iSrc) = llr_b_;
                llr_c_aux(:,iSrc) = llr_c_;
            end
        end
        b_est(:,iFrame,:) = permute(llr_b > 0, [1,3,2]);
        b_est2(:,iFrame,:)=  permute(llr_b_aux  > 0, [1,3,2]);
    end
    tElapsed = toc(tStart);
    fprintf('J-FSM: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
        tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
    err_rate = mean(mean(bitxor(b, b_est),1),2);
    err_rate2 = mean(mean(bitxor(b, b_est2),1),2);
    err_ = squeeze(err_rate).';
    err_2 = squeeze(err_rate2).';
    fprintf('J-FSM error rate: ');
    fprintf('%.6f, ', err_(1:end-1));
    fprintf('%.6f  ', err_(end));
    fprintf('%.6f, ', err_2(1:end-1));
    fprintf('%.6f\n', err_2(end));
end

% decode using H-FSM
if any(strcmp('H-FSM', str_id_methods))
    tStart = tic;
    if use_RPP_Q
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'H-FSM', margfunc, exp_theta_vec1, exp_theta_vec2);
    else
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'H-FSM', margfunc);
    end
    tElapsed = toc(tStart);
    fprintf('H-FSM: Time to compute llrs: %.4f sec (%d x %d)\n',...
        tElapsed, size(llr,1), size(llr,2));
    
    % for 2 src, BPSK, (N_app = 3), tauNorm_21 = 0
    % ...

    b_est = zeros(N_b, N_frames, 1);
    tStart = tic;
    for iFrame = 1:N_frames
        llr_c_H_FSM = llr(:,iFrame);
        llr_cTilde_H = zeros(1 * N_c_tilde, 1); 
        llr_c_H = zeros(N_c, 1);
        llr_b_H = zeros(N_b, 1);
        for iIter = 1:N_decoder_iters
            [llr_cTilde_H, llr_c_H_FSM] = appDec_H_FSM(llr_cTilde_H, llr_c_H_FSM);
            [llr_c_H(interl_invPerm), llr_cTilde_H] = ...
                appDec_in(llr_c_H(interl_invPerm), llr_cTilde_H);
            [llr_b_H, llr_c_H] = ...
                appDec_out(llr_b_H, llr_c_H);
        end
        b_est(:,iFrame) = permute(llr_b_H > 0, [1,3,2]);
    end
    tElapsed = toc(tStart);
    fprintf('H-FSM: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
        tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
    err_rate = mean(mean(bitxor( bitxor(b(:,:,1), b(:,:,2)), b_est),1),2);
    err_ = squeeze(err_rate).';
    fprintf('H-FSM error rate: %.6f\n', err_);
end


% decode using J_MG
if any(strcmp('J-MG', str_id_methods))
    tStart = tic;
    if use_RPP_Q
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'J-MG', margfunc, exp_theta_vec1, exp_theta_vec2);
    else
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'J-MG', margfunc);
%         llr = get_LLRs_2src_closedFormApx(y, h_vec, a_n_21_short, N_PSK, 'J-MG', []);
%         llr = llr * 2/sigma_w2;
    end
    tElapsed = toc(tStart);
    fprintf('J-MG: Time to compute llrs: %.4f sec (%d x %d)\n', tElapsed, size(llr,1), size(llr,2));
    
    % for 2 src, BPSK, (N_app = 3), tauNorm_21 = 0
    % ...

    b_est = zeros(N_b, N_frames, N_src);
    % merge_vectors = @(mat) reshape( mat.', [], 1);
    tStart = tic;
    for iFrame = 1:N_frames
        llr_cTilde_J = llr(:,iFrame); %merged llr of c_tilde from all sources
        llr_c = zeros(N_c, N_src);
        llr_b = zeros(N_b, N_src);
        for iIter = 1:N_decoder_iters
            % split llr_cTilde_J to indi-vindi sources
            for iSrc = 1:N_src
               [llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc))] = ...
                   appDec_in(llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc)));
               [llr_b(:,iSrc), llr_c(:, iSrc)] = ...
                   appDec_out(llr_b(:, iSrc), llr_c(:, iSrc));
            end
        end
        b_est(:,iFrame,:) = permute(llr_b > 0, [1,3,2]);
    end
    tElapsed = toc(tStart);
    fprintf('J-MG: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
        tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
    err_rate = mean(mean(bitxor(b, b_est),1),2);
    err_ = squeeze(err_rate).';
    fprintf('J-MG error rate: ');
    fprintf('%.6f, ', err_(1:end-1));
    fprintf('%.6f\n', err_(end));
end

% decode using H-MG
if any(strcmp('H-MG', str_id_methods))
    tStart = tic;
    if use_RPP_Q
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'H-MG', margfunc, exp_theta_vec1, exp_theta_vec2);
    else
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'H-MG', margfunc);
    end
    tElapsed = toc(tStart);
    fprintf('H-MG: Time to compute llrs: %.4f sec (%d x %d)\n',...
        tElapsed, size(llr,1), size(llr,2));
    
    % for 2 src, BPSK, (N_app = 3), tauNorm_21 = 0
    % ...

    b_est = zeros(N_b, N_frames, 1);
    tStart = tic;
    for iFrame = 1:N_frames
        llr_cTilde_H = llr(:,iFrame);
        llr_c_H = zeros(N_c, 1);
        llr_b_H = zeros(N_b, 1);
        for iIter = 1:N_decoder_iters
            [llr_c_H(interl_invPerm), llr_cTilde_H] = ...
                appDec_in(llr_c_H(interl_invPerm), llr_cTilde_H);
            [llr_b_H, llr_c_H] = ...
                appDec_out(llr_b_H, llr_c_H);
        end
        b_est(:,iFrame) = permute(llr_b_H > 0, [1,3,2]);
    end
    tElapsed = toc(tStart);
    fprintf('H-MG: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
        tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
    err_rate = mean(mean(bitxor( bitxor(b(:,:,1), b(:,:,2)), b_est),1),2);
    err_ = squeeze(err_rate).';
    fprintf('H-MG error rate: %.6f\n', err_);
end

% decode using J-DFT, resp. H-DFT
if any(strcmp('J-DFT', str_id_methods)) || any(strcmp('H-DFT', str_id_methods))
    q_fft = 1/sqrt(N_q) * fft(q,[],1); % CAUTION: needs to be normalized fft --> 1/sqrt(N_q)
    y_DFT = cat(3, ... % copied from above, just change q --> q_fft
    h_vec(1)*q_fft(:,:,1) + h_vec(2)*convn(q_fft(:,:,2), a_n_12, 'same') + sqrt(sigma_w2)*w(:,:,1),...
    h_vec(1)*convn(q_fft(:,:,1), a_n_21, 'same') + h_vec(2)*q_fft(:,:,2) + sqrt(sigma_w2)*w(:,:,2)...
    );
    % no need to "fold" if the deltaTau \in (-0.5, 0.5), -- we just omit the
    % tail of the convolution

    y_DFT_ifft = sqrt(N_q)*ifft(y_DFT,[],1); %normalized ifft

    if any(strcmp('J-DFT', str_id_methods)) 
        tStart = tic;
        if use_RPP_Q
            llr = get_LLRs(y_DFT_ifft, h_vec, a_n_21, N_PSK, 'J-DFT', margfunc, exp_theta_vec1, exp_theta_vec2);
        else
            llr = get_LLRs(y_DFT_ifft, h_vec, a_n_21, N_PSK, 'J-DFT', margfunc);
        end
        % pass a_n_21 instead of a_n_21_short, and y_DFT_ifft instead of y
        tElapsed = toc(tStart);
        fprintf('J-DFT: Time to compute llrs: %.4f sec (%d x %d)\n',...
            tElapsed, size(llr,1), size(llr,2));

        b_est = zeros(N_b, N_frames, N_src);
        % merge_vectors = @(mat) reshape( mat.', [], 1);
        tStart = tic;
        for iFrame = 1:N_frames
            llr_cTilde_J = llr(:,iFrame); %merged llr of c_tilde from all sources
            llr_c = zeros(N_c, N_src);
            llr_b = zeros(N_b, N_src);
            for iIter = 1:N_decoder_iters
                % split llr_cTilde_J to indi-vindi sources
                for iSrc = 1:N_src
                   [llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc))] = ...
                       appDec_in(llr_c(interl_invPerm, iSrc), llr_cTilde_J(idc_extract_src_from_CTilde_J(:,iSrc)));
                   [llr_b(:,iSrc), llr_c(:, iSrc)] = ...
                       appDec_out(llr_b(:, iSrc), llr_c(:, iSrc));
                end
            end
            b_est(:,iFrame,:) = permute(llr_b > 0, [1,3,2]);
        end
        tElapsed = toc(tStart);
        fprintf('J-DFT: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
            tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
        err_rate = mean(mean(bitxor(b, b_est),1),2);
        err_ = squeeze(err_rate).';
        fprintf('J-DFT error rate: ');
        fprintf('%.6f, ', err_(1:end-1));
        fprintf('%.6f\n', err_(end));

    elseif any(strcmp('H-DFT', str_id_methods)) 
        tStart = tic;
        if use_RPP_Q
            llr = get_LLRs(y_DFT_ifft, h_vec, a_n_21, N_PSK, 'H-DFT', margfunc, exp_theta_vec1, exp_theta_vec2);
        else
            llr = get_LLRs(y_DFT_ifft, h_vec, a_n_21, N_PSK, 'H-DFT', margfunc);
        end
        % pass a_n_21 instead of a_n_21_short, and y_DFT_ifft instead of y
        tElapsed = toc(tStart);
        fprintf('H-DFT: Time to compute llrs: %.4f sec (%d x %d)\n',...
            tElapsed, size(llr,1), size(llr,2));
        b_est = zeros(N_b, N_frames, 1);
        tStart = tic;
        for iFrame = 1:N_frames
            llr_cTilde_H = llr(:,iFrame);
            llr_c_H = zeros(N_c, 1);
            llr_b_H = zeros(N_b, 1);
            for iIter = 1:N_decoder_iters
                [llr_c_H(interl_invPerm), llr_cTilde_H] = ...
                    appDec_in(llr_c_H(interl_invPerm), llr_cTilde_H);
                [llr_b_H, llr_c_H] = ...
                    appDec_out(llr_b_H, llr_c_H);
            end
            b_est(:,iFrame) = permute(llr_b_H > 0, [1,3,2]);
        end
        tElapsed = toc(tStart);
        fprintf('H-DFT: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
            tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
        err_rate = mean(mean(bitxor( bitxor(b(:,:,1), b(:,:,2)), b_est),1),2);
        err_ = squeeze(err_rate).';
        fprintf('H-DFT error rate: %.6f\n', err_);
    end
    
end

% decode using SIC
if any(strcmp('SIC', str_id_methods))
    tStart = tic;
    if use_RPP_Q
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'SIC', margfunc, exp_theta_vec1, exp_theta_vec2);
    else
        llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, 'SIC', margfunc);
    end
    tElapsed = toc(tStart);
    fprintf('SIC: Time to compute llrs: %.4f sec (%d x %d)\n', tElapsed, size(llr,1), size(llr,2));

    b_est = zeros(N_b, N_frames, N_src);
    tStart = tic;
    for iFrame = 1:N_frames
        %first decode first source, and remove it from y,...
        llr_cTilde1 = llr(:, iFrame); %just  c_tilde1 (no info about c_tilde2)
        llr_c1 = zeros(N_c, 1);
        llr_b1 = zeros(N_b, 1);
        for iIter = 1:N_decoder_iters
           [llr_c1(interl_invPerm), llr_cTilde1] = ...
               appDec_in(llr_c1(interl_invPerm), llr_cTilde1);
           [llr_b1, llr_c1] = appDec_out(llr_b1, llr_c1);
        end
        %estimate first source
        b_est(:,iFrame,1) = llr_b1 > 0;
        % and modulate it; get q1
        c1 = convenc2(b_est(:,iFrame,1), C_out);
        b_tilde1 = zeros(N_b_tilde,1);
        b_tilde1(interl_perm) = c1;
        c_tilde1 = convenc2(b_tilde1, C_in);
        d1 = sum(...
                reshape(c_tilde1, N_bit_group,[])...
                .* (2.^(0:N_bit_group-1).'),...
            1).';
        q1 = exp(1i*2*pi/N_PSK * d1);
        if use_RPP_Q
            q1 = q1 .* exp_theta_vec1;
        end
        % do not remove the q1 from y1 and y2, just compute llr for known
        % q1
%         y_ = cat(3,...
%             y(:,iFrame,1) - h_vec(1)*q1,...
%             y(:,iFrame,2) - h_vec(1)*convn(q1, a_n_21, 'same')...
%             );
        % compute LLR of c_tilde_2
        if use_RPP_Q
            llr_cTilde2 = get_LLRs(y(:,iFrame,:), h_vec, a_n_21_short, N_PSK, 'SIC', margfunc, exp_theta_vec1, exp_theta_vec2, q1);
        else
            llr_cTilde2 = get_LLRs(y(:,iFrame,:), h_vec, a_n_21_short, N_PSK, 'SIC', margfunc, [], [], q1);
        end
        % and decode b2
        llr_c2 = zeros(N_c, 1);
        llr_b2 = zeros(N_b, 1);
        for iIter = 1:N_decoder_iters
           [llr_c2(interl_invPerm), llr_cTilde2] = ...
               appDec_in(llr_c2(interl_invPerm), llr_cTilde2);
           [llr_b2, llr_c2] = appDec_out(llr_b2, llr_c2);
        end
        %estimate first source
        b_est(:,iFrame,2) = llr_b2 > 0;
    end

    tElapsed = toc(tStart);
    fprintf('SIC: Time to decode: %.4f s (N_decoder_iters: %d, %.4f per iteration)\n',...
        tElapsed, N_decoder_iters, tElapsed/N_decoder_iters);
    err_rate = mean(mean(bitxor(b, b_est),1),2);
    err_rate_H = mean(  mean(  bitxor(...
        bitxor(b_est(:,:,1), b_est(:,:,2)), bitxor(b(:,:,1), b(:,:,2)) ...
        )   ,1),2);
    err_ = squeeze(err_rate).';
    fprintf('SIC error rate: ');
    fprintf('%.6f, ', err_(1:end-1));
    fprintf('%.6f, H-BER: %.6f\n', err_(end), err_rate_H);
end