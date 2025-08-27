function llr = get_LLRs_2src_closedFormApx(y, h_vec, a_n_21_short, N_PSK, method_str, ...
    margfunc, exp_theta1_vec, exp_theta2_vec, q1_SIC_RPP_est)

[N_y, N_frames, N_src] = size(y);
assert(N_src == 2,'Derived just for 2 sources.\n');
N_bit_group = log2(N_PSK);
% q_alphabet = exp(1i*2*pi/N_PSK*(0:N_PSK-1).');
N_mem = (numel(a_n_21_short) - 1)/2;
% tuples of (N_mem+1)*N_src elements
N_q_J_FSM_dim = (N_mem+1)*N_src;
% q_J_FSM_Cell = repmat({q_alphabet}, 1, N_q_J_FSM_dim);
N_max = (numel(a_n_21_short)-1)/2; %number of elements on one side of a_n_short
i_mid = N_max+1; %index of the middle element of a_n_short

if nargin < 7 || (nargin >=7 && isempty(exp_theta1_vec)) %theta_vec1 not passed or empty
    exp_theta1_vec = ones(N_y,1); %RPP just for the second source
end
if nargin < 8 || (nargin >=8 && isempty(exp_theta2_vec)) %theta_vec1 not passed or empty
    exp_theta2_vec = ones(N_y,1); %RPP just for the second source
end

% compute llrs of all frames, but in blocks due to high memory requirements

aimar = @(z) abs(imag(z)) - abs(real(z));
aimarMg = @(z) aimar(z * (1+1i)/2) + aimar(z * (1-1i)/2);
switch method_str
    case {'J-FSM'}
        N_J_FSM_bits = (N_mem+1)*N_src * N_bit_group;
%         N_J_FSM_bits = (N_mem+1)*N_src * N_bit_group;
        N_J_FSM_llrs = N_y * N_J_FSM_bits;
        llr = zeros(N_J_FSM_llrs, N_frames);
        if N_PSK == 2
            [];
        elseif N_PSK == 4
            auxAdd1 = 0;
            auxAdd2 = 0;
            for iIter = 1:N_mem+1
                auxAdd1 = auxAdd1 + ...
                    aimarMg(h_vec(1)*conj(h_vec(2)) * a_n_21_short(iIter));
                auxAdd2 = auxAdd2 + ...
                    aimarMg(h_vec(2)*conj(h_vec(1)) * conj(a_n_21_short(i_mid-1 +iIter)) );
            end
            %lower bits
            llr(1:N_bit_group*N_src:end,:) = aimar(conj(h_vec(1)) * y(:,:,1))...
                + auxAdd1;
            llr(3:N_bit_group*N_src:end,:) = aimar(conj(h_vec(2)) * y(:,:,2))...
                + auxAdd2;
            %upper bits
            llr(2:N_bit_group*N_src:end,:) = ...
                -2*real(h_vec(1) * conj(y(:,:,1)) * (1+1i)/2 );
            llr(4:N_bit_group*N_src:end,:) = ...
                -2*real(h_vec(2) * conj(y(:,:,2)) * (1+1i)/2 );
        end
    case {'J-MG'}
        N_J_MG_bits = 1 *N_src * N_bit_group;
%         N_J_FSM_bits = (N_mem+1)*N_src * N_bit_group;
        N_J_MG_llrs = N_y * N_J_MG_bits;
        llr = zeros(N_J_MG_llrs, N_frames);
        if N_PSK == 2
            llr(1:N_bit_group*N_src:end,:) = -2*real(conj(h_vec(1)) * y(:,:,1)) + ...
                abs(real(conj(h_vec(2))*(y(:,:,2) + h_vec(1)*a_n_21_short(i_mid)))) ...
             -  abs(real(conj(h_vec(2))*(y(:,:,2) - h_vec(1)*a_n_21_short(i_mid))));
            llr(2:N_bit_group*N_src:end,:) = -2*real(conj(h_vec(2)) * y(:,:,2)) + ...
                abs(real(conj(h_vec(1))*(y(:,:,1) + h_vec(2)*conj(a_n_21_short(i_mid))))) ...
             -  abs(real(conj(h_vec(1))*(y(:,:,1) - h_vec(2)*conj(a_n_21_short(i_mid)))));
        elseif N_PSK == 4
            auxAdd1 = 0;
            auxAdd2 = 0;
            for iIter = 1:N_mem+1
                auxAdd1 = auxAdd1 + ...
                    aimarMg(h_vec(1)*conj(h_vec(2)) * a_n_21_short(iIter));
                auxAdd2 = auxAdd2 + ...
                    aimarMg(h_vec(2)*conj(h_vec(1)) * conj(a_n_21_short(i_mid-1 +iIter)) );
            end
            %lower bits
            llr(1:N_bit_group*N_src:end,:) = aimar(conj(h_vec(1)) * y(:,:,1))...
                + auxAdd1;
            llr(3:N_bit_group*N_src:end,:) = aimar(conj(h_vec(2)) * y(:,:,2))...
                + auxAdd2;
            %upper bits
            llr(2:N_bit_group*N_src:end,:) = ...
                -2*real(h_vec(1) * conj(y(:,:,1)) * (1+1i)/2 );
            llr(4:N_bit_group*N_src:end,:) = ...
                -2*real(h_vec(2) * conj(y(:,:,2)) * (1+1i)/2 );
        end
end       
        

end