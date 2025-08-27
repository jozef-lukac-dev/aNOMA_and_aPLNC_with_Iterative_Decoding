N_b = 1000;
N_frames = 100;
N_PSK = 4;
% SNR_dB_perBit_rng = [-2, 12, 20];
% SNR_dB_perBit_rng = [ 40, 50, 60];
SNR_dB_perBit_rng = [20, 30, 40];
tauNorm_2min1 = 0.5;
eta = 0.95;
phi = 0.3;
N_apx = 3;
RPP_type_id = 1;
marg_metric_id = 4;

% tStart = tic;
% ber = sim_2src_ber(N_b, N_frames, N_PSK, SNR_dB_perBit_rng, ...
%    tauNorm_2min1, eta, phi, N_apx, RPP_type_id, marg_metric_id)
% tElapsed = toc(tStart);
% fprintf('Elapsed time: %.6f\n', tElapsed);
%%
fDir_out = 'mtb_sim_results';
if ~exist(fDir_out,'dir')
    mkdir(fDir_out);
end
N_b = 1000;
N_frames = 100; %100
SNR_dB_perBit_rng = (2:0.5:25).';


N_PSK_rng = [4].';
tauNorm_2min1_rng = [0.3, 0.5].'; %[0, 0.3, 0.5]
eta_rng = [0.6, 1].';
N_phi = 1;
phi_rng = linspace(0, pi, N_phi).';
N_apx_rng = [3]; %[ 3, 1];
RPP_type_id_rng = [1]; %0 -- no RPP, 1 -- RPP
marg_metric_id_rng = [ 4]; % 3 -- max(.), 4-- max(1/sigma_w2 . )

%N_PSK_rng = [2].';
%tauNorm_2min1_rng = [0.3 ].';
%eta_rng = [0.8].';
%N_phi = 2;
%phi_rng = linspace(0, pi, N_phi).';
%N_apx_rng = [3];
%RPP_type_id_rng = [0];
%marg_metric_id_rng = [4];

[N_PSK_grid, tauNorm_2min1_grid, eta_grid, phi_grid, N_apx_grid,...
    RPP_type_id_grid, marg_metric_id_grid] = ndgrid(...
 N_PSK_rng,  tauNorm_2min1_rng,  eta_rng,  phi_rng,  N_apx_rng, ...
    RPP_type_id_rng, marg_metric_id_rng);
N_cases = numel(N_PSK_grid);
ber_cell = cell(size(N_PSK_grid));
fprintf('N_cases: %d\n', N_cases);

%N_workers = 6;
%parpool(N_workers);
for iCase = 1:N_cases %for <-> parfor
    tStart = tic;
    ber_cell{iCase} = ...
        sim_2src_ber(...
        N_b, ...
        N_frames, ...
        N_PSK_grid(iCase), ...
        SNR_dB_perBit_rng, ...
        tauNorm_2min1_grid(iCase), ...
        eta_grid(iCase), ...
        phi_grid(iCase),...
        N_apx_grid(iCase), ...
        RPP_type_id_grid(iCase), ...
        marg_metric_id_grid(iCase));
    tElapsed = toc(tStart);
    fprintf('iCase: %4d (of %4d) -- %.6f s\n', iCase, N_cases, tElapsed);
end

fName_out = fullfile(fDir_out, ...
    [char(datetime('now','Format','yyyyMMdd_HH_mm_')), 'ber_2src.mat'] );

save(fName_out, 'ber_cell', 'N_b', 'N_frames', 'SNR_dB_perBit_rng',...
    'N_PSK_rng', 'tauNorm_2min1_rng', 'eta_rng', 'N_phi', 'phi_rng',...
    'N_apx_rng', 'RPP_type_id_rng', 'marg_metric_id_rng');
