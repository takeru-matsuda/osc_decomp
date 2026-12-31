addpath(fileparts(fileparts(mfilename('fullpath'))),'-begin');
T = 500;
K = 3;
fs = 200;
a = [0.9 0.9 0.9];
f = [20 50 75];
sigma2 = [.1 .1 .1];
tau2 = 0.1;
x = zeros(2*K,T);
for k=1:K
    x(2*k-1:2*k,1) = sqrt(sigma2(k))/sqrt(1-a(k)^2)*randn(2,1);
end
for t=2:T
    for k=1:K
        x(2*k-1:2*k,t) = a(k)*[cos(2*pi*f(k)/fs) -sin(2*pi*f(k)/fs); sin(2*pi*f(k)/fs) cos(2*pi*f(k)/fs)]*x(2*k-1:2*k,t-1)+sqrt(sigma2(k))*randn(2,1);
    end
end
H = zeros(1,2*K);
H(1:2:2*K) = 1;
y = H*x+sqrt(tau2)*randn(1,T);

K_max = 5;
fit_timer = tic;
[param,AIC,state] = osc_decomp(y,fs,K_max);
[AIC_min,K] = min(AIC);
fit_seconds = toc(fit_timer);
print_aic_table(AIC);
fprintf('AIC selected K=%d. Fitting and selection took %.1f s.\n',K,fit_seconds);
fprintf('Simulated frequencies (Hz): %s\n',strjoin(compose("%.2f",f(:)),', '));
fprintf('Estimated frequencies (Hz): %s\n',strjoin(compose("%.2f",param(K).f(:)),', '));
