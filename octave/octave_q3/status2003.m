global K1 K2 Kw KH pCO2

K1 = 10^(-6.3);
K2 = 10^(-10.3);
Kw = 10^(-14);
KH = 10^(-1.46);
pCO2 = 376e-6;
H0 = 1;

HCO3_0 = K1 * KH * pCO2 / H0;
CO3_0 = K2 * HCO3_0 / H0;
OH0 = Kw / H0;
cT0 = KH * pCO2 + HCO3_0 + CO3_0;
x0 = [H0; HCO3_0; CO3_0; OH0; cT0];
fprintf('%s\n', repmat('=', 1, 60));
fprintf('  Sistema Carbonato — Condição 2003 (pCO2 = 376 ppm)\n');
fprintf('  Solver: eliminação de Gauss com refinamento\n');
fprintf('%s\n', repmat('=', 1, 60));
fprintf('\npCO2 = %.2e atm  (%d ppm)\n', pCO2, round(pCO2 * 1e6));
fprintf('\nPonto inicial x0:\n');
fprintf('[H+] = %.4e mol/L  ->  pH = %.4f\n', x0(1), -log10(x0(1)));
fprintf('[HCO3-] = %.4e mol/L\n', x0(2));
fprintf('[CO3^2-] = %.4e mol/L\n', x0(3));
fprintf('[OH-] = %.4e mol/L\n', x0(4));
fprintf('cT = %.4e mol/L\n', x0(5));
[sol, hist] = newton_gauss_refinamento(x0);
H=sol(1); HCO3=sol(2); CO3=sol(3); OH=sol(4); cT=sol(5);
pH = -log10(H);
fprintf('\n%s\n', repmat('=', 1, 60));
fprintf('  Solução final:\n');
fprintf('%s\n', repmat('=', 1, 60));
fprintf('[H+] = %.6e mol/L\n', H);
fprintf('[HCO3-] = %.6e mol/L\n', HCO3);
fprintf('[CO3^2-] = %.6e mol/L\n', CO3);
fprintf('[OH-] = %.6e mol/L\n', OH);
fprintf(' cT = %.6e mol/L\n', cT);
fprintf('\n  pH (2003, 376 ppm) = %.6f\n', pH);
fprintf('\n  ||F(x*)||_inf = %.3e\n', norm(F(sol), Inf));
fprintf('\n  Histórico de convergência:\n');
fprintf('  %4s  %14s  %10s\n', 'iter', '||F||_inf', 'pH');
fprintf('  %s\n', repmat('-', 1, 34));
for i = 1:length(hist)
  k   = hist{i}.iter;
  xk  = hist{i}.x;
  nF  = hist{i}.norma_F;
  if xk(1) > 0
    pH_k = -log10(xk(1));
  else
    pH_k = NaN;
  end
  fprintf('  %4d  %14.6e  %10.6f\n', k, nF, pH_k);
end
