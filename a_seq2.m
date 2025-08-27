function a_n = a_seq2(n_rng,alpha,tauNorm)
% function a_seq2
% a_n = a_seq2(n_rng,alpha,tauNorm)
% Get sequence of a_n = <g(t), g(t - n Ts - tau)>, where g is a RRCS pulse
% with parameter alpha.
% Inputs:
%  <n_rng> -- vector of integers n
%  <alpha> -- alpha-parameter of RRCS pulse.
%  <tauNorm> -- normalized tau: tau/Ts.
% Outputs:
%  <a_n> -- sequence of projections.
%
tol = 10^(-7);

t = n_rng + tauNorm;
idc1 = abs(t - 0) < tol;
idc2 = abs(alpha * t - 1/2) < tol;

a_n = ones(numel(t),1);
a_n(idc1) = 1;
a_n(~idc1) = sin(pi*t(~idc1))./( pi*t(~idc1) );

a_n(idc2) = a_n(idc2) * pi/4;
a_n(~idc2) = a_n(~idc2) .* cos(alpha*pi*t(~idc2))./( 1-4*alpha^2*t(~idc2).^2 );

% a_n = sin(pi*t)./(pi*t) .* cos(alpha * pi* t)./(1 - 4*alpha^2*t.^2);
end