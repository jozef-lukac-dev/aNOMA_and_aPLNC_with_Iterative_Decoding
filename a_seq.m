function a_n = a_seq(n_rng,alpha,tauNorm)
% function a_seq
% a_n = a_seq(n_rng,alpha,tauNorm)
% Get sequence of a_n = <g(t), g(t - n Ts - tau)>, where g is a RRCS pulse
% with parameter alpha.
% Inputs:
%  <n_rng> -- vector of integers n
%  <alpha> -- alpha-parameter of RRCS pulse.
%  <tauNorm> -- normalized tau: tau/Ts.
% Outputs:
%  <a_n> -- sequence of projections.
%
    ff = @(p) 1*(abs(p)<(1-alpha)/2) +...
        cos(pi/(2*alpha)*(abs(p) - (1-alpha)/2)).^2 ...
        .*( (1-alpha)/2 <= abs(p) & abs(p) < (1+alpha)/2);
    
    a_n = real(integral(@(p) ff(p).*exp(1i*2*pi*p*(n_rng + tauNorm)),-2,2,...
        'ArrayValued',true)); % real-pulse --> real projections
end