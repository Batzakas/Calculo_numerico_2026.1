from metodo_newton import newton_gauss_seidel,newton_gauss_refinamento,F
import numpy as np
K1   = 10**(-6.3)    
K2   = 10**(-10.3)
Kw   = 10**(-14)  
KH   = 10**(-1.46)   

pCO2 = 315e-6   


H0     = 1
HCO3_0 = K1 * KH * pCO2 / H0
CO3_0  = K2 * HCO3_0 / H0
OH0    = Kw / H0
cT0    = KH * pCO2 + HCO3_0 + CO3_0

x0 = [H0, HCO3_0, CO3_0, OH0, cT0]
'''
print("=" * 60)
print("  Sistema Carbonato — Condição 1958 (pCO2 = 315 ppm)")
print("  Solver: eliminação de Gauss-Seidel iterativo")
print("=" * 60)
print(f"\npCO2 = {pCO2:.2e} atm  ({pCO2*1e6:.0f} ppm)")
print(f"\nPonto inicial x0:")
print(f"  [H+]     = {x0[0]:.4e} mol/L  ->  pH = {-np.log10(x0[0]):.4f}")
print(f"  [HCO3-]  = {x0[1]:.4e} mol/L")
print(f"  [CO3^2-] = {x0[2]:.4e} mol/L")
print(f"  [OH-]    = {x0[3]:.4e} mol/L")
print(f"  cT       = {x0[4]:.4e} mol/L")

sol, hist = newton_gauss_seidel(x0)

H, HCO3, CO3, OH, cT = sol
pH = -np.log10(H)

print("\n" + "=" * 60)
print("  Solução final:")
print("=" * 60)
print(f"  [H+]     = {H:.6e} mol/L")
print(f"  [HCO3-]  = {HCO3:.6e} mol/L")
print(f"  [CO3^2-] = {CO3:.6e} mol/L")
print(f"  [OH-]    = {OH:.6e} mol/L")
print(f"  cT       = {cT:.6e} mol/L")
print(f"\n  pH (1958, 315 ppm) = {pH:.6f}")
print(f"\n  ||F(x*)||_inf = {np.linalg.norm(F(sol), np.inf):.3e}")

print("\n  Histórico de convergência:")
print(f"  {'iter':>4}  {'||F||_inf':>14}  {'pH':>10}")
print("  " + "-" * 34)
for k, xk, nF in hist:
    pH_k = -np.log10(xk[0]) if xk[0] > 0 else float('nan')
    print(f"  {k:>4}  {nF:>14.6e}  {pH_k:>10.6f}")

'''

print("=" * 60)
print("  Sistema Carbonato — Condição 1958 (pCO2 = 315 ppm)")
print("  Solver: eliminação de Gauss com refinamento")
print("=" * 60)
print(f"\npCO2 = {pCO2:.2e} atm  ({pCO2*1e6:.0f} ppm)")
print(f"\nPonto inicial x0:")
print(f"  [H+]     = {x0[0]:.4e} mol/L  ->  pH = {-np.log10(x0[0]):.4f}")
print(f"  [HCO3-]  = {x0[1]:.4e} mol/L")
print(f"  [CO3^2-] = {x0[2]:.4e} mol/L")
print(f"  [OH-]    = {x0[3]:.4e} mol/L")
print(f"  cT       = {x0[4]:.4e} mol/L")

sol, hist = newton_gauss_refinamento(x0)

H, HCO3, CO3, OH, cT = sol
pH = -np.log10(H)

print("\n" + "=" * 60)
print("  Solução final:")
print("=" * 60)
print(f"  [H+]     = {H:.6e} mol/L")
print(f"  [HCO3-]  = {HCO3:.6e} mol/L")
print(f"  [CO3^2-] = {CO3:.6e} mol/L")
print(f"  [OH-]    = {OH:.6e} mol/L")
print(f"  cT       = {cT:.6e} mol/L")
print(f"\n  pH (1958, 315 ppm) = {pH:.6f}")
print(f"\n  ||F(x*)||_inf = {np.linalg.norm(F(sol), np.inf):.3e}")

print("\n  Histórico de convergência:")
print(f"  {'iter':>4}  {'||F||_inf':>14}  {'pH':>10}")
print("  " + "-" * 34)
for k, xk, nF in hist:
    pH_k = -np.log10(xk[0]) if xk[0] > 0 else float('nan')
    print(f"  {k:>4}  {nF:>14.6e}  {pH_k:>10.6f}")


