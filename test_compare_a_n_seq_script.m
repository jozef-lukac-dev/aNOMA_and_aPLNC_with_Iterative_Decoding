ltx = {'Interpreter', 'latex'};
lnWid = {'LineWidth', 1.5};

beta = 0.6;
tauNorm = 0.4;

% a_n_3 is ok for tauNorm \in (-0.5, 0.5)

N_max = 20;
n_rng = (-N_max:N_max).';
a_n_1 = a_seq(n_rng, beta, tauNorm);
a_n_2 = a_seq2(n_rng, beta, tauNorm);

span = 2*N_max +1;
sps = 100;
shape = 'normal';
b = rcosdesign(beta, span, sps, shape).';
% plot(b)

%
i_mid = span*sps/2 +1;
tauNorm_samps = round(tauNorm * sps);
n_rng2 = [flip((i_mid+tauNorm_samps):-sps:1), (i_mid+tauNorm_samps+sps):sps:numel(b)].';
a_n_3 = b(n_rng2);

Energy_a_n_1 = sum(abs(a_n_1).^2);
Energy_a_n_3 = sum(abs(a_n_3).^2);
a_n_3 = sqrt(Energy_a_n_1/Energy_a_n_3) * a_n_3;

% stem([a_n_1, a_n_2, a_n_3])
stem(a_n_1, '-', lnWid{:}); hold on; %pause
stem(a_n_2, '--', lnWid{:}); %pause
stem(a_n_3, '-.', lnWid{:});
hold off
grid on
grid minor
legend('$a_{n,1}$', '$a_{n,2}$', '$a_{n,3}$', ltx{:});
diff_12 = sum(abs(a_n_1 - a_n_2));
diff_13 = sum(abs(a_n_1 - a_n_3));

fprintf('abs_diff_1,2: %.6f, abs_diff_1,3: %.6f\n', diff_12, diff_13);
%% test speed

N_tau = 1000;
beta = 0.6;
tauNorm_rng = linspace(-0.5,0.5, N_tau).';

N_max = 20;
n_rng = (-N_max:N_max).';

tStart = tic();
for iTau = 1:N_tau
a_n_1 = a_seq(n_rng, beta, tauNorm_rng(iTau));
end
tElapsed1 = toc(tStart);

tStart = tic();
for iTau = 1:N_tau
a_n_2 = a_seq2(n_rng, beta, tauNorm_rng(iTau));
end
tElapsed2 = toc(tStart);

span = 2*N_max +1;
sps = 100;
shape = 'normal';
b = rcosdesign(beta, span, sps, shape).';
% plot(b)

%
i_mid = span*sps/2 +1;

tStart = tic();
for iTau = 1:N_tau
tauNorm_samps = round(tauNorm_rng(iTau) * sps);
n_rng2 = [flip((i_mid+tauNorm_samps):-sps:1), (i_mid+tauNorm_samps+sps):sps:numel(b)].';
a_n_3 = b(n_rng2);
end
tElapsed3 = toc(tStart);

fprintf('Elapsed1: %d,\nElapsed2: %d\nElapsed3: %d\n\n',...
    tElapsed1, tElapsed2, tElapsed3);
