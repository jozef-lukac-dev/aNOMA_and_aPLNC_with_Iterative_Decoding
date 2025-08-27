fName_in = fullfile('..','mtb_sim_results',...
    ...'20250824_07_20_ber_2src.mat'... %no RPP
    '20250824_14_09_ber_2src.mat'... %with RPP
    );
load(fName_in);
%%
outDir = fullfile('fig');
if ~exist(outDir,'dir')
    mkdir(outDir);
end

J_FSM_idc = 1:2;
J_MG_idc = 3:4;
J_DFT_idc = 5:6;
J_SIC_idc = 7:8;
H_SIC_idc = 9;
H_FSM_idc = 10;
H_MG_idc = 11;
H_DFT_idc = 12;
N_ber_types = 12;

ltx = {'Interpreter', 'latex'};
lnWid = {'LineWidth', 1.5};
% https://colorbrewer2.org/#type=qualitative&scheme=Set1&n=8
% colors = [...
% 228,26,28;
% 55,126,184;
% 77,175,74;
% 152,78,163;
% 255,127,0;
% 255,255,51;
% 166,86,40;
% 247,129,191;
% ]./255;
colors = [...
    27,158,119;
217,95,2;
117,112,179;
231,41,138;
102,166,30;
230,171,2;
166,118,29;
102,102,102]./255;
RPP_type_cell_str = {'no-RPP', 'RPP','RPP-$\Delta_1$',...
    'RPP-$\Delta_1$,$\Delta_2$'};% 0 1 2 3
margMetric_cell_str = {'$\log\sum\exp(.)$',...
    '$\log\sum\exp(\frac{1}{\sigma_w^2$.)$',...
    '$\max(.)$', '$\max(\frac{1}{\sigma_w^2}.)$'}; %1 2 3 4

ber_idc_cell = {J_FSM_idc, J_MG_idc, J_DFT_idc, J_SIC_idc, ...
    H_SIC_idc, H_FSM_idc, H_MG_idc, H_DFT_idc...
};
ber_strName_cell = {'J-FSM','J-MG', 'J-DFT', 'J-SIC',...
    'H-SIC','H-FSM', 'H-MG', 'H-DFT'};
N_ber_lines_all = numel(ber_idc_cell);

%  N_PSK_rng,  tauNorm_2min1_rng,  eta_rng,  phi_rng,  N_apx_rng, ...
%     RPP_type_id_rng, marg_metric_id_rng);

N_snr = numel(SNR_dB_perBit_rng);
N_N_PSK = numel(N_PSK_rng);
N_tau = numel(tauNorm_2min1_rng);
N_eta = numel(eta_rng);
N_phi = numel(phi_rng);
N_N_apx = numel(N_apx_rng);
N_RPP_types = numel(RPP_type_id_rng);
N_marg_metrics = numel(marg_metric_id_rng);

%% contour ber-plots
% indices of the given variable, from its range/set of values
i_N_PSK = 2;
i_tauNorm = 3;
i_eta = 1;
i_N_apx = 1;
i_RPP_type = 1;
i_marg_metric = 1;
ber_val_contour = 1e-4; %contour value of Av-BER/H-BER
figHei = 280; %figure height

for i_N_PSK = 1:N_N_PSK
    for i_tauNorm = 1:N_tau
        for i_eta = 1:N_eta
            for i_N_apx = 1:N_N_apx

ber_contour_coords = cell(N_ber_lines_all, 1);
for iBer_type = 1:N_ber_lines_all
    ber_idc = ber_idc_cell{iBer_type};
    ber_snr_phi = zeros(N_snr, N_phi);
    for iPhi = 1:N_phi
        ber_mat = ber_cell{i_N_PSK, i_tauNorm,...
            i_eta, iPhi, i_N_apx, i_RPP_type, i_marg_metric};
        ber_snr_phi(:,iPhi) = mean( ber_mat(:, ber_idc), 2);
    end
    M = contourc(phi_rng, SNR_dB_perBit_rng, ber_snr_phi, ber_val_contour * [1,1]);
    xy = rot90(M(:,2:end),-1);
    ber_contour_coords{iBer_type} = xy;
end
% plot the contours
clf
for iBer_type = 1:N_ber_lines_all
    xy = ber_contour_coords{iBer_type};
    plot(xy(:,1), xy(:,2), lnWid{:}, 'Color', colors(iBer_type,:));
    if iBer_type == 1
        hold on
    end
%     pause
end
hold off
xlim([min(SNR_dB_perBit_rng), max(SNR_dB_perBit_rng)]);
ylim([min(phi_rng), max(phi_rng)]);
grid on;
grid minor;
xlabel('SNR per bit [dB]', ltx{:});
ylabel('$\varphi$ [rad]', ltx{:});
legend(ber_strName_cell{:}, ltx{:}, ...
    'Location','east');
str_tit = sprintf(['%d-PSK, $\\Delta\\tau=%.1f$, $\\eta=%.1f$, '...
    '$N_{\\rm apx}=%d$, %s, %s, Av-BER/H-BER=$10^{%d}$'],...
    N_PSK_rng(i_N_PSK), tauNorm_2min1_rng(i_tauNorm), eta_rng(i_eta),...
    N_apx_rng(i_N_apx), RPP_type_cell_str{RPP_type_id_rng(i_RPP_type)+1},...
    margMetric_cell_str{marg_metric_id_rng(i_marg_metric)},...
    log10(ber_val_contour));
set(gca,'TickLabelInterpreter','latex');

pos = get(gcf,'Position');
pos(4) = figHei;
set(gcf, 'Position',pos);

title(str_tit,ltx{:});
name_base_str = sprintf(...
    'ber_contours_PSK%d_tau%.1f_eta%.1f_Napx%d_RPP%d_mg%d.pdf',...
    N_PSK_rng(i_N_PSK), tauNorm_2min1_rng(i_tauNorm),...
    eta_rng(i_eta), N_apx_rng(i_N_apx), RPP_type_id_rng(i_RPP_type),...
    marg_metric_id_rng(i_marg_metric));
fName_out = fullfile(outDir,name_base_str);
% export_fig(fName_out, '-pdf','-nocrop','-transparent')

            end
        end
    end
end

%% plot for RPP and phase phi=0

fName_in = fullfile('..','mtb_sim_results',...
    ...'20250824_07_20_ber_2src.mat'... %no RPP
    ...'20250824_14_09_ber_2src.mat'... %with RPP
    ...'20250827_00_13_ber_2src.mat' ... %with RPP
    ...'20250827_11_47_ber_2src.mat'  ... %with RPP
    '20250827_14_08_ber_2src' ...%with RPP, corrected snr computation
    );
load(fName_in);
N_snr = numel(SNR_dB_perBit_rng);
N_N_PSK = numel(N_PSK_rng);
N_tau = numel(tauNorm_2min1_rng);
N_eta = numel(eta_rng);
N_phi = numel(phi_rng);
N_N_apx = numel(N_apx_rng);
N_RPP_types = numel(RPP_type_id_rng);
N_marg_metrics = numel(marg_metric_id_rng);

i_N_PSK = 2;
i_tauNorm = 3;
i_eta = 1;
i_N_apx = 1;
i_RPP_type = 1;
i_marg_metric = 1;
% ber_val_contour = 1e-4; %contour value of Av-BER/H-BER
figHei = 280; %figure height

iPhi = 1;

for i_N_PSK = 1:N_N_PSK
    for i_tauNorm = 1:N_tau
        for i_eta = 1:N_eta
            for i_N_apx = 1:N_N_apx

% plot 
ber_snr = zeros(N_snr, N_ber_lines_all);
clf
for iBer_type = 1:N_ber_lines_all
    ber_idc = ber_idc_cell{iBer_type};
    ber_mat = ber_cell{i_N_PSK, i_tauNorm,...
        i_eta, iPhi, i_N_apx, i_RPP_type, i_marg_metric};
    ber_snr(:,iBer_type) = mean( ber_mat(:, ber_idc), 2);

    semilogy(SNR_dB_perBit_rng, ber_snr(:,iBer_type), ...
        lnWid{:}, 'Color', colors(iBer_type,:));
    if iBer_type == 1
        hold on
    end
end
hold off
xlim([min(SNR_dB_perBit_rng), max(SNR_dB_perBit_rng)]);
y_ticks = 10.^(-5:0);
ylim([min(y_ticks), max(y_ticks)]);
yticks(y_ticks);
grid on;
grid minor;
xlabel('$E_b/N_0$ [dB]', ltx{:});
ylabel('Av-BER/H-BER [-]', ltx{:});
legend(ber_strName_cell{:}, ltx{:}, ...
    'Location','east');
str_tit = sprintf(['%d-PSK, $\\Delta\\tau=%.1f$, $\\eta=%.1f$, '...
    '$N_{\\rm apx}=%d$, %s, %s'],...
    N_PSK_rng(i_N_PSK), tauNorm_2min1_rng(i_tauNorm), eta_rng(i_eta),...
    N_apx_rng(i_N_apx), RPP_type_cell_str{RPP_type_id_rng(i_RPP_type)+1},...
    margMetric_cell_str{marg_metric_id_rng(i_marg_metric)});
set(gca,'TickLabelInterpreter','latex');

pos = get(gcf,'Position');
pos(4) = figHei;
set(gcf, 'Position',pos);

title(str_tit,ltx{:});
name_base_str = sprintf(...
    'ber_PSK%d_tau%.1f_eta%.1f_Napx%d_RPP%d_mg%d.pdf',...
    N_PSK_rng(i_N_PSK), tauNorm_2min1_rng(i_tauNorm),...
    eta_rng(i_eta), N_apx_rng(i_N_apx), RPP_type_id_rng(i_RPP_type),...
    marg_metric_id_rng(i_marg_metric));
fName_out = fullfile(outDir,name_base_str);
export_fig(fName_out, '-pdf','-nocrop','-transparent')

%     pause
            end
        end
    end
end
