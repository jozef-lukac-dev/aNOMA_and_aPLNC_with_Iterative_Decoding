%SCCC
C = poly2trellis(3, [7, 5], 7); % RSC code, rate 1/2
% C = poly2trellis_RSC_Nminus1DivN(3,2, [7, 5, 3]);  %RSC code, rate 2/3 4-state

terminate_trellis = [0];
% N_b = 1002;
N_b = 1000;
N_frames = 10;
N_PSK = 2; % 2 or 4, BPSK, 4-PSK
SNR_dB_perBit = 1;
alg_APPdec_id = 1;
N_decoder_iters = 1;

trellis_terminateQ = terminate_trellis(1) == 1;
rate = log2(C.numInputSymbols) / log2(C.numOutputSymbols);

% compute particular codeword lengths
N_b_ext = N_b;
if trellis_terminateQ
    N_b_ext = N_b + log2(C.numStates);
    N_c = (N_b + log2(C.numStates)) / rate;
else
    N_c = (N_b ) / rate;
end
% APP decoders
termMeth_str_cell = {'Truncated', 'Terminated'};
algs_str_cell = {'Max*', 'TrueApp', 'Max'};
appDec = comm.APPDecoder(...
    'TrellisStructure', C,...
    'TerminationMethod', termMeth_str_cell{terminate_trellis(1)+1},...
    'Algorithm',algs_str_cell{alg_APPdec_id},...
    'CodedBitLLROutputPort', true);
if trellis_terminateQ
convEnc = comm.ConvolutionalEncoder(...
    'TrellisStructure', C,...
    'TerminationMethod',termMeth_str_cell{terminate_trellis(1)+1});
else
convEnc = comm.ConvolutionalEncoder(...
    'TrellisStructure', C,...
    'FinalStateOutputPort', true,...
    'TerminationMethod',termMeth_str_cell{terminate_trellis(1)+1});
end

b = randi([0,1], N_b_ext, N_frames);
c = zeros(N_c, N_frames);

% store final state-value for checking
c_fin = zeros(N_frames,1);
% SCCC; encode
for iFrame = 1:N_frames
    [c(:,iFrame), c_fin(iFrame), b_add] = convenc2(b(1:N_b,iFrame), ...
        C, 'bin', 0, trellis_terminateQ);
    b(N_b+1:end, iFrame) = b_add;
end
% SCCC; encode using system object
c2 = zeros(N_c, N_frames);
c_fin2 = zeros(N_frames,1);

for iFrame = 1:N_frames
    if trellis_terminateQ
        [c2(:,iFrame)] = convEnc(b(1:N_b,iFrame));
    else
        [c2(:,iFrame), c_fin2(iFrame)] = convEnc(b(1:N_b,iFrame));
    end
end
% check the equality of the conv. encoders
if all(c2(:) == c(:))
    fprintf('The encoders ARE equivalent (in codewords).\n');
else
    fprintf('The encoders ARE NOT equivalent (in codewords).\n');
end
%check equality of final states
if all(c_fin2(:) == c_fin(:))
    fprintf('The encoders ARE equivalent (in final state).\n');
else
    fprintf('The encoders ARE NOT equivalent (in final state).\n');
end

% check if terminated in zero-state
if trellis_terminateQ
    assert(all(c_fin == 0), ...
        'Not all out-code framed ended in 0 state\n');
end

% map to PSK, channel symbols
N_bit_group = log2(N_PSK);
d = permute(...
    sum(...
        reshape(permute(c,[1,3,2]), ...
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
for iFrame = 1:N_frames
    llr_c = llr(:,iFrame);
    llr_b = zeros(N_b_ext, 1);
    for iIter = 1:N_decoder_iters
        [llr_b, llr_c] = ...
            appDec(llr_b, llr_c);
    end
    b_est(:,iFrame) = llr_b > 0;
end
N_err = sum(bitxor(b_est(1:N_b,:), b(1:N_b,:)),'all');
err_rate = N_err / (N_b * N_frames);
fprintf('SCCC err rate:  %.7f\n', err_rate);

