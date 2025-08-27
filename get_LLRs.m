function llr = get_LLRs(y, h_vec, a_n_21_short, N_PSK, method_str, ...
    margfunc, exp_theta1_vec, exp_theta2_vec, q1_SIC_RPP_est)

[N_y, N_frames, N_src] = size(y);
N_bit_group = log2(N_PSK);
q_alphabet = exp(1i*2*pi/N_PSK*(0:N_PSK-1).');
N_mem = (numel(a_n_21_short) - 1)/2;
% tuples of (N_mem+1)*N_src elements
N_q_J_FSM_dim = (N_mem+1)*N_src;
q_J_FSM_Cell = repmat({q_alphabet}, 1, N_q_J_FSM_dim);
N_max = (numel(a_n_21_short)-1)/2; %number of elements on one side of a_n_short
i_mid = N_max+1; %index of the middle element of a_n_short

if nargin < 7 || (nargin >=7 && isempty(exp_theta1_vec)) %theta_vec1 not passed or empty
    exp_theta1_vec = ones(N_y,1); %RPP just for the second source
end
if nargin < 8 || (nargin >=8 && isempty(exp_theta2_vec)) %theta_vec1 not passed or empty
    exp_theta2_vec = ones(N_y,1); %RPP just for the second source
end

% compute llrs of all frames, but in blocks due to high memory requirements
N_frames_in_one_block = 25;
N_blocks = ceil( N_frames / N_frames_in_one_block );
block_idc = cell(N_blocks,1);
for iBlock = 1:N_blocks
    iStart = (iBlock-1) * N_frames_in_one_block +1;
    iEnd = min([iStart+N_frames_in_one_block-1, N_frames]);
    block_idc{iBlock} = iStart:iEnd;
end

switch method_str
    case {'J-FSM'}
        N_J_FSM_bits = (N_mem+1)*N_src * N_bit_group;
        N_J_FSM_llrs = N_y * N_J_FSM_bits;
        llr = zeros(N_J_FSM_llrs, N_frames);
        if N_PSK == 2
            bit_equal_one__idx = 2;
            bit_equal_zero__idx = 1;
        elseif N_PSK == 4
            bit_equal_one__idx  = [2, 4; 3, 4]; %start from lowest bit first
            bit_equal_zero__idx = [1, 3; 1, 2];
        end
        for iOutBit = 1:N_J_FSM_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            tuple_cell_1 = q_J_FSM_Cell;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(auxIdx_,:) );
            tuple_cell_0 = q_J_FSM_Cell;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(auxIdx_,:) );

%             allTup_1 = getAllTuples(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples(tuple_cell_0{:}), [3,2,1]); 
            for iBlock = 1:N_blocks %to save memory, do it frame-by-frame
                frame_idc = block_idc{iBlock};
                llr(iOutBit:N_J_FSM_bits:end, frame_idc) = ...
                margfunc(...
                 compute_lambda(q_tups_1_3rdDim, frame_idc)...
                 )   -  ...
                margfunc(...
                 compute_lambda(q_tups_0_3rdDim, frame_idc)...
                 );% marginalize over the third dimension
            end
        end
   case {'H-FSM'}
        N_H_FSM_bits = (N_mem+1)* 1 * N_bit_group;
        N_H_FSM_llrs = N_y * N_H_FSM_bits;
        llr = zeros(N_H_FSM_llrs, N_frames);
        if N_PSK == 2
            bit_equal_one__idx = [1 2; 2 1];
            bit_equal_zero__idx = [1 1; 2 2];
        elseif N_PSK == 4
            bit_equal_one__idx  = ... %start from lowest bit first
                [2, 1, 3,  1;
                4, 1, 4,  1;
                1, 2, 3,  2;
                3, 2, 4,  2;
                2, 3, 1,  3;
                4, 3, 2,  3;
                1, 4, 1,  4;
                3, 4, 2,  4];
            bit_equal_zero__idx = ...
                [1, 1, 1,  1;
                3, 1, 2,  1;
                2, 2, 1,  2;
                4, 2, 2,  2;
                1, 3, 3,  3;
                3, 3, 4,  3;
                2, 4, 3,  4;
                4, 4, 4,  4];
        end
%         N_marg_pairs = size(bit_equal_zero__idx,1);
%         aux_idc = (1:N_marg_pairs).';
        q_Cell_aux = q_J_FSM_Cell(1:end-1);
        for iOutBit = 1:N_H_FSM_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            auxIdx__ = (auxIdx_-1)*2+1:auxIdx_*2;
            tuple_cell_1 = q_Cell_aux;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(:,auxIdx__) );
            tuple_cell_0 = q_Cell_aux;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(:,auxIdx__) );

%             allTup_1 = getAllTuples2(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples2(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples2(tuple_cell_0{:}), [3,2,1]); 
            for iBlock = 1:N_blocks
                frame_idc = block_idc{iBlock};
                llr(iOutBit:N_H_FSM_bits:end, frame_idc) = ...
                margfunc(...
                 compute_lambda(q_tups_1_3rdDim, frame_idc)...
                 )   -  ...
                margfunc(...
                 compute_lambda(q_tups_0_3rdDim, frame_idc)...
                 );% marginalize over the third dimension
            end
        end
    case {'J-MG'}
        N_J_bits = N_src * N_bit_group;
        N_J_MG_llrs = N_y * N_J_bits;
        llr = zeros(N_J_MG_llrs, N_frames);
        if N_PSK == 2
            bit_equal_one__idx = 2;
            bit_equal_zero__idx = 1;
        elseif N_PSK == 4
            bit_equal_one__idx  = [2, 4; 3, 4]; %start from lowest bit first
            bit_equal_zero__idx = [1, 3; 1, 2];
        end
        for iOutBit = 1:N_J_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            tuple_cell_1 = q_J_FSM_Cell;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(auxIdx_,:) );
            tuple_cell_0 = q_J_FSM_Cell;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(auxIdx_,:) );

%             allTup_1 = getAllTuples(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples(tuple_cell_0{:}), [3,2,1]); 
            for iBlock = 1:N_blocks
                frame_idc = block_idc{iBlock};
                llr(iOutBit:N_J_bits:end, frame_idc) = ...
                margfunc(...
                 compute_lambda(q_tups_1_3rdDim, frame_idc)...
                 )   -  ...
                margfunc(...
                 compute_lambda(q_tups_0_3rdDim, frame_idc)...
                 );% marginalize over the third dimension
            end
        end
    case {'H-MG'}
        N_H_MG_bits =  1 * N_bit_group;
        N_H_MG_llrs = N_y * N_H_MG_bits;
        llr = zeros(N_H_MG_llrs, N_frames);
        if N_PSK == 2
            bit_equal_one__idx = [1 2; 2 1];
            bit_equal_zero__idx = [1 1; 2 2];
        elseif N_PSK == 4
            bit_equal_one__idx  = ... %start from lowest bit first
                [2, 1, 3,  1;
                4, 1, 4,  1;
                1, 2, 3,  2;
                3, 2, 4,  2;
                2, 3, 1,  3;
                4, 3, 2,  3;
                1, 4, 1,  4;
                3, 4, 2,  4];
            bit_equal_zero__idx = ...
                [1, 1, 1,  1;
                3, 1, 2,  1;
                2, 2, 1,  2;
                4, 2, 2,  2;
                1, 3, 3,  3;
                3, 3, 4,  3;
                2, 4, 3,  4;
                4, 4, 4,  4];
        end
%         N_marg_pairs = size(bit_equal_zero__idx,1);
%         aux_idc = (1:N_marg_pairs).';
        q_Cell_aux = q_J_FSM_Cell(1:end-1);
        for iOutBit = 1:N_H_MG_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            auxIdx__ = (auxIdx_-1)*2+1:auxIdx_*2;
            tuple_cell_1 = q_Cell_aux;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(:,auxIdx__) );
            tuple_cell_0 = q_Cell_aux;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(:,auxIdx__) );

%             allTup_1 = getAllTuples2(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples2(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples2(tuple_cell_0{:}), [3,2,1]); 
            for iBlock = 1:N_blocks
                frame_idc = block_idc{iBlock};
                llr(iOutBit:N_H_MG_bits:end, frame_idc) = ...
                margfunc(...
                 compute_lambda(q_tups_1_3rdDim, frame_idc)...
                 )   -  ...
                margfunc(...
                 compute_lambda(q_tups_0_3rdDim, frame_idc)...
                 );% marginalize over the third dimension
            end
        end
    case {'J-DFT'} 
%!!! pass a_n_21 instead of a_n_21_short !!!, y_DFT_ifft instead of y
        N_J_bits = N_src * N_bit_group;
        N_J_DFT_llrs = N_y * N_J_bits;
        llr = zeros(N_J_DFT_llrs, N_frames);
        N_add_zeros = N_y - numel(a_n_21_short);
        v = [a_n_21_short(N_max+1:end); zeros(N_add_zeros,1); a_n_21_short(1:N_max)];
        lambda21_vec = N_y * ifft(v);
        if N_PSK == 2
            bit_equal_one__idx = 2;
            bit_equal_zero__idx = 1;
        elseif N_PSK == 4
            bit_equal_one__idx  = [2, 4; 3, 4]; %start from lowest bit first
            bit_equal_zero__idx = [1, 3; 1, 2];
        end
        q_J_FSM_Cell = repmat({q_alphabet}, 1, N_src);
        for iOutBit = 1:N_J_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            tuple_cell_1 = q_J_FSM_Cell;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(auxIdx_,:) );
            tuple_cell_0 = q_J_FSM_Cell;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(auxIdx_,:) );

%             allTup_1 = getAllTuples(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda_DFT(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples(tuple_cell_0{:}), [3,2,1]);  
            for iBlock = 1:N_blocks
                frame_idc = block_idc{iBlock};
                llr(iOutBit:N_J_bits:end, frame_idc) = ...
                margfunc(...
                 compute_lambda_DFT(q_tups_1_3rdDim, frame_idc)...
                 )   -  ...
                margfunc(...
                 compute_lambda_DFT(q_tups_0_3rdDim, frame_idc)...
                 );% marginalize over the third dimension
            end
        end
    case {'H-DFT'}
%!!! pass a_n_21 instead of a_n_21_short !!!, y_DFT_ifft instead of y
        N_H_bits =  1 * N_bit_group;
        N_H_llrs = N_y * N_H_bits;
        llr = zeros(N_H_llrs, N_frames);
        N_add_zeros = N_y - numel(a_n_21_short);
        v = [a_n_21_short(N_max+1:end); zeros(N_add_zeros,1); a_n_21_short(1:N_max)];
        lambda21_vec = N_y * ifft(v);
        if N_PSK == 2
            bit_equal_one__idx = [1 2; 2 1];
            bit_equal_zero__idx = [1 1; 2 2];
        elseif N_PSK == 4
            bit_equal_one__idx  = ... %start from lowest bit first
                [2, 1, 3,  1;
                4, 1, 4,  1;
                1, 2, 3,  2;
                3, 2, 4,  2;
                2, 3, 1,  3;
                4, 3, 2,  3;
                1, 4, 1,  4;
                3, 4, 2,  4];
            bit_equal_zero__idx = ...
                [1, 1, 1,  1;
                3, 1, 2,  1;
                2, 2, 1,  2;
                4, 2, 2,  2;
                1, 3, 3,  3;
                3, 3, 4,  3;
                2, 4, 3,  4;
                4, 4, 4,  4];
        end
%         N_marg_pairs = size(bit_equal_zero__idx,1);
%         aux_idc = (1:N_marg_pairs).';
        q_Cell_aux = repmat({q_alphabet}, 1, N_src-1);
        for iOutBit = 1:N_H_bits
            % q_J_FSM_n = [q_1_n, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            auxIdx__ = (auxIdx_-1)*2+1:auxIdx_*2;
            tuple_cell_1 = q_Cell_aux;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(:,auxIdx__) );
            tuple_cell_0 = q_Cell_aux;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(:,auxIdx__) );

%             allTup_1 = getAllTuples2(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples2(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples2(tuple_cell_0{:}), [3,2,1]);             
            for iBlock = 1:N_blocks
                frame_idc = block_idc{iBlock};
            llr(iOutBit:N_H_bits:end, frame_idc) = ...
            margfunc(...
             compute_lambda_DFT(q_tups_1_3rdDim, frame_idc)...
             )   -  ...
            margfunc(...
             compute_lambda_DFT(q_tups_0_3rdDim, frame_idc)...
             );% marginalize over the third dimension
            end
        end
    case {'SIC'}
        if N_PSK == 2
            bit_equal_one__idx = 2;
            bit_equal_zero__idx = 1;
        elseif N_PSK == 4
            bit_equal_one__idx  = [2, 4; 3, 4]; %start from lowest bit first
            bit_equal_zero__idx = [1, 3; 1, 2];
        end
        N_SIC_bits = 1 * N_bit_group;
        N_SIC_llrs = N_y * N_SIC_bits;
        llr = zeros(N_SIC_llrs, N_frames);
        if nargin == 9  % q1_SIC_est is passed at input
            %remove q1_n from tuples, and use compute_lambda_SIC_q1
            q_J_FSM_Cell = q_J_FSM_Cell(2:end);
        end
        for iOutBit = 1:N_SIC_bits
            % q_J_FSM_n = [------, q_2_n,  q_1_(n-1), q_2_(n-1), 
            % q_1_(n-2), q_2_(n-2),  ...,   q_1_(n-N_mem), q_2_(n-N_mem)]
            auxIdx = floor((iOutBit-1)/N_bit_group)+1;
            auxIdx_ = mod(iOutBit-1, N_bit_group) +1;
            tuple_cell_1 = q_J_FSM_Cell;
            tuple_cell_1{auxIdx} = q_alphabet( bit_equal_one__idx(auxIdx_,:) );
            tuple_cell_0 = q_J_FSM_Cell;
            tuple_cell_0{auxIdx} = q_alphabet( bit_equal_zero__idx(auxIdx_,:) );

%             allTup_1 = getAllTuples(tuple_cell_1{:});
%             perm_AllTup_1 = permute(allTup_1, [3,2,1]);
%             lam_1 = compute_lambda(perm_AllTup_1);
%             marg_out_1 = margfunc(lam_1); % for debug purposes
            q_tups_1_3rdDim = permute(getAllTuples(tuple_cell_1{:}), [3,2,1]);
            q_tups_0_3rdDim = permute(getAllTuples(tuple_cell_0{:}), [3,2,1]);  
            if nargin == 9 % q1_SIC_est is passed at input
                for iBlock = 1:N_blocks
                    frame_idc = block_idc{iBlock};
                    llr(iOutBit:N_SIC_bits:end, frame_idc) = ...
                    margfunc(...
                     compute_lambda_SIC_q1(q_tups_1_3rdDim,  q1_SIC_RPP_est, frame_idc)...
                     )   -  ...
                    margfunc(...
                     compute_lambda_SIC_q1(q_tups_0_3rdDim,  q1_SIC_RPP_est, frame_idc)...
                     );% marginalize over the third dimension
                end
            else
                for iBlock = 1:N_blocks
                    frame_idc = block_idc{iBlock};
                    llr(iOutBit:N_SIC_bits:end, frame_idc) = ...
                    margfunc(...
                     compute_lambda(q_tups_1_3rdDim, frame_idc)...
                     )   -  ...
                    margfunc(...
                     compute_lambda(q_tups_0_3rdDim, frame_idc)...
                     );% marginalize over the third dimension
                end
            end
        end
end


function lam = compute_lambda(q_tuples_3rdDim, iFrame)  %log-likelihood
    lam = ...
    2*real(  h_vec(1)*q_tuples_3rdDim(1,1,:) .* exp_theta1_vec .*conj(y(:,iFrame,1)) )   +  ...
    2*real(  h_vec(2)*q_tuples_3rdDim(1,2,:) .* exp_theta2_vec .*conj(y(:,iFrame,2)) )   -  ...
    2*real( h_vec(1)*conj(h_vec(2)) * (...
        exp_theta1_vec.*q_tuples_3rdDim(1,1,:).*sum( flip(a_n_21_short(1:N_max+1)).'.*conj(exp_theta2_vec .* q_tuples_3rdDim(1,2:2:end,:)), 2) + ...
        sum( a_n_21_short(N_max+1:end).' .* exp_theta1_vec.*q_tuples_3rdDim(1,1:2:end,:), 2) .* conj(exp_theta2_vec .* q_tuples_3rdDim(1,2,:)) - ...
        a_n_21_short(i_mid)*exp_theta1_vec.*q_tuples_3rdDim(1,1,:).*conj(exp_theta2_vec .* q_tuples_3rdDim(1,2,:)) ...
      ) ...
    ); % -  (...
%         +abs(h_vec(1))^2* 1 + ...
%         +abs(h_vec(2))^2* 1 ... %NOT NEEDED DUE TO PSK ALPHABET, -- constant
%     );
end

function lam = compute_lambda_DFT(q_tuples_3rdDim, iFrame)  %log-likelihood
    % y_ifft instead of y is passed
    lam = ...
    2*real(  h_vec(1)*q_tuples_3rdDim(1,1,:) .* exp_theta1_vec .*conj(y(:,iFrame,1)) )   +  ...
    2*real(  h_vec(2)*q_tuples_3rdDim(1,2,:) .* exp_theta2_vec .*conj(y(:,iFrame,2)) )   -  ...
    2*real( h_vec(1)*conj(h_vec(2)) * (...
        exp_theta1_vec .*q_tuples_3rdDim(1,1,:) .* conj(q_tuples_3rdDim(1,2,:) .* exp_theta2_vec) .* ...
        lambda21_vec ...
      ) ...
    ); % -  (...
%         +abs(h_vec(1))^2* 1 + ...
%         +abs(h_vec(2))^2* 1 ... %NOT NEEDED DUE TO PSK ALPHABET, -- constant
%     );
end

function lam = compute_lambda_SIC_q1(q_tuples_3rdDim, q1_SIC_RPP_est, iFrame)  %log-likelihood
    aux_val = q1_SIC_RPP_est.*sum( flip(a_n_21_short(1:N_max+1)).'.*conj(exp_theta2_vec .* q_tuples_3rdDim(1,1:2:end,:)), 2);
    if N_mem > 0
        aux_val = aux_val + sum( a_n_21_short(N_max+2:end).' .* exp_theta1_vec.*q_tuples_3rdDim(1,2:2:end,:), 2) .* conj(exp_theta2_vec .* q_tuples_3rdDim(1,1,:));
    end
    lam = ...
    ...2*real(  h_vec(1)*q1_SIC_RPP_est .*conj(y(:,:,1)) )   +  ...
    2*real(  h_vec(2)*q_tuples_3rdDim(1,1,:) .* exp_theta2_vec .*conj(y(:,iFrame,2)) )   -  ...
    2*real( h_vec(1)*conj(h_vec(2)) * (aux_val) ...
    ); % -  (...
%         +abs(h_vec(1))^2* 1 + ...
%         +abs(h_vec(2))^2* 1 ... %NOT NEEDED DUE TO PSK ALPHABET, -- constant
%     );
end

end
