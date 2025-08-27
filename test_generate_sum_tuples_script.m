N_PSK = 4;
d_vec = (0:N_PSK-1).';
d_xor_mat = bitxor(d_vec, d_vec.'); % bitxor Hierarchical-mapping for 2 sources
% bit_equal_zero__idx_cell = cell(2,1);
% bit_equal_one__idx_cell = cell(2,1);
bit_equal_zero__idx_lower = find(bitand(d_xor_mat, 1) == 0);
bit_equal_zero__idx_upper = find(bitand(d_xor_mat, 2) == 0);
bit_equal_one__idx_lower = find(bitand(d_xor_mat, 1) == 1);
bit_equal_one__idx_upper = find(bitand(d_xor_mat, 2) == 2);

[i1, i2] = ind2sub([N_PSK, N_PSK], bit_equal_zero__idx_lower);
[i3, i4] = ind2sub([N_PSK, N_PSK], bit_equal_zero__idx_upper);
bit_equal_zero__idx_cell = {[i1,i2], [i3,i4]};
[bit_equal_zero__idx_cell{:}]-1


[i1, i2] = ind2sub([N_PSK, N_PSK], bit_equal_one__idx_lower);
[i3, i4] = ind2sub([N_PSK, N_PSK], bit_equal_one__idx_upper);
bit_equal_one__idx_cell = {[i1,i2], [i3,i4]};
[bit_equal_one__idx_cell{:}]-1
%%
mat_bit_eq_zero_idc = [bit_equal_zero__idx_cell{:}];
mat_bit_eq_one_idc = [bit_equal_one__idx_cell{:}];
str_format = [repmat('%d, ', 1, 3), ' %d;\n'];
fprintf('bit equal one, idc:\n')
fprintf(str_format, mat_bit_eq_one_idc.');
fprintf('\nbit equl zeros idc:\n')
fprintf(str_format, mat_bit_eq_zero_idc.');
fprintf('\n\n')