%SCCC
% ***SCC1*** from https://ieeexplore.ieee.org/document/669119
% S. Benedetto; D. Divsalar; G. Montorsi; F. Pollara
% Serial concatenation of interleaved codes: performance analysis,
% design, and iterative decoding
C_out = poly2trellis(3, [7, 5], 7); % RSC code, rate 1/2
% C_in = poly2trellis([3, 3], [7 0 5; 0 7 6], [7, 7]); %RSC code, rate 2/3 16-state
C_in = poly2trellis_RSC_Nminus1DivN(3,2, [7, 5, 3]);  %RSC code, rate 2/3 4-state

terminate_trellis = [0 0];
% N_b needs to be adjusted to fulfill some integeter-division criteria
N_b = 1002;
% N_b = 1000; %1002, %1009
% N_b = 1003;
N_frames = 100;
N_PSK = 4; % 2 or 4, BPSK, 4-PSK
SNR_dB_perBit = 1;
alg_APPdec_id = 1;
N_decoder_iters = 10;

out_terminateQ = terminate_trellis(1) == 1;
in_terminateQ = terminate_trellis(2) == 1;
rate_out = log2(C_out.numInputSymbols) / log2(C_out.numOutputSymbols);
rate_in = log2(C_in.numInputSymbols) / log2(C_in.numOutputSymbols);
rate_overall = rate_in * rate_out;

% compute particular codeword lengths
N_b_ext = N_b;
if out_terminateQ
    N_b_ext = N_b + log2(C_out.numStates);
    N_c = (N_b + log2(C_out.numStates)) / rate_out;
else
    N_c = (N_b ) / rate_out;
end
N_b_tilde = N_c;
interl_perm = randperm(N_c);
interl_invPerm = zeros(N_c,1);
interl_invPerm(interl_perm) = (1:N_c).';
N_b_tilde_ext = N_b_tilde;
if in_terminateQ
    N_b_tilde_ext = N_b_tilde + log2(C_in.numStates);
    N_c_tilde = (N_b_tilde + log2(C_in.numStates)) / rate_in;
else
    N_c_tilde = (N_b_tilde ) / rate_in;
end

% APP decoders
termMeth_str_cell = {'Truncated', 'Terminated'};
algs_str_cell = {'Max*', 'TrueApp', 'Max'};
appDec_out = comm.APPDecoder(...
    'TrellisStructure', C_out,...
    'TerminationMethod', termMeth_str_cell{terminate_trellis(1)+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);
appDec_in = comm.APPDecoder(...
    'TrellisStructure', C_in,...
    'TerminationMethod', termMeth_str_cell{terminate_trellis(2)+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);

b = randi([0,1], N_b_ext, N_frames);
c = zeros(N_c, N_frames);
b_tilde = zeros(N_b_tilde_ext, N_frames);
c_tilde = zeros(N_c_tilde, N_frames);

% store final state-value for checking
c_fin = zeros(N_frames,1);
c_tilde_fin = zeros(N_frames,1);
% SCCC; encode
for iFrame = 1:N_frames
    [c(:,iFrame), c_fin(iFrame), b_add] = convenc2(b(1:N_b,iFrame), ...
        C_out, 'bin', 0, out_terminateQ);
    b(N_b+1:end, iFrame) = b_add;
    b_tilde(interl_perm,iFrame) = c(:,iFrame);
    [c_tilde(:,iFrame), c_tilde_fin(iFrame), b_tilde_add] = ...
        convenc2(b_tilde(1:N_b_tilde,iFrame),...
        C_in, 'bin',0, in_terminateQ);
    b_tilde(N_b_tilde+1:end,:) = b_tilde_add;
end
% check if terminated in zero-state
if out_terminateQ
    assert(all(c_fin == 0), ...
        'Not all out-code framed ended in 0 state\n');
end
if in_terminateQ
assert(all(c_tilde_fin == 0),...
    'Not all in-code framed ended in 0 state\n');
end

% map to PSK, channel symbols
N_bit_group = log2(N_PSK);
d = permute(...
    sum(...
        reshape(permute(c_tilde,[1,3,2]), ...
            N_bit_group, [], N_frames...
        ) ...
        .* (2.^(0:N_bit_group-1).'),...
      1), ...
[2, 3, 1]);
q = exp(1i * 2*pi/N_PSK * d);
N_q = size(q,1);

% add noise
SNR_dB_perSymb = SNR_dB_perBit * N_bit_group;
sigma_w2 = 1 * 10^(-SNR_dB_perSymb/10);  
x = q + sqrt(sigma_w2/2)*...
    ( randn(N_q, N_frames) + 1i*randn(N_q, N_frames) );

% compute LLRs
if N_PSK == 2
    llr = -4*real(conj(x));
elseif N_PSK == 4
    q_alph = exp(1i*2*pi/N_PSK * (0:N_PSK-1).');
    llr_0 = log(...
        ( exp(2/sigma_w2* real(conj(x) * q_alph(2)))  ...
        + exp(2/sigma_w2* real(conj(x) * q_alph(4)))  )./ ...
        ( exp(2/sigma_w2* real(conj(x) * q_alph(1)))  ...
        + exp(2/sigma_w2* real(conj(x) * q_alph(3)))  ) ...
        );
    llr_1 = log(...
        ( exp(2/sigma_w2* real(conj(x) * q_alph(3)))  ...
        + exp(2/sigma_w2* real(conj(x) * q_alph(4)))  )./ ...
        ( exp(2/sigma_w2* real(conj(x) * q_alph(1)))  ...
        + exp(2/sigma_w2* real(conj(x) * q_alph(2)))  ) ...
        );
    llr = zeros(size(x,1)*2, N_frames);
    llr(1:2:end,:) = llr_0;
    llr(2:2:end,:) = llr_1;
end

%iteratively decode
b_est = zeros(N_b_ext, N_frames);
idc = (N_c+1:N_b_tilde_ext).';
for iFrame = 1:N_frames
    llr_c_tilde = llr(:,iFrame);
    llr_c = zeros(N_b_tilde_ext,1);
    llr_b = zeros(N_b_ext, 1);
    for iIter = 1:N_decoder_iters
        [llr_c([interl_invPerm;idc]), llr_c_tilde] = ...
            appDec_in(llr_c([interl_invPerm;idc]), llr_c_tilde);
        [llr_b, llr_c(1:N_c)] = appDec_out(llr_b, llr_c(1:N_c));
    end
    b_est(:,iFrame) = llr_b > 0;
end
N_err = sum(bitxor(b_est(1:N_b,:), b(1:N_b,:)),'all');
err_rate = N_err / (N_b * N_frames);
fprintf('SCCC err rate:  %.7f\n', err_rate);

