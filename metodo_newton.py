import numpy as np
from resolve_gauss_seidel_iterativo import gauss_iterativo
from resolve_gauss_refinamento import gauss,refina_solucao

K1   = 4.3e-7    
K2   = 4.7e-11  
Kw   = 1e-14   
KH   = 3.4e-2 
pCO2 = 315e-6



def F(x):
    H, HCO3, CO3, OH, cT = x
    #f1 = 1e6 * (H * HCO3) / (KH * pCO2) - K1  # Eq. 08  
    f1 = (H * HCO3) / (KH * pCO2) - K1
    f2 = (H * CO3)  / HCO3        - K2          # Eq. 09
    f3 =  H * OH                  - Kw           # Eq. 10
    f4 = (KH * pCO2) + HCO3 + CO3 - cT          # Eq. 11
    f5 = HCO3 + 2*CO3 + OH - H                  # Eq. 12
    return np.array([f1, f2, f3, f4, f5])

def J(x):
    H, HCO3, CO3, OH, cT = x
    jac = np.zeros((5, 5))

    # df1/dx
    jac[0, 0] =  HCO3 / (KH * pCO2)   # df1/dH
    jac[0, 1] =  H    / (KH * pCO2)   # df1/dHCO3
    # df1/dCO3, df1/dOH, df1/dcT = 0

    # df2/dx
    jac[1, 0] =  CO3  / HCO3           # df2/dH
    jac[1, 1] = -H * CO3 / HCO3**2    # df2/dHCO3
    jac[1, 2] =  H  / HCO3             # df2/dCO3

    # df3/dx
    jac[2, 0] =  OH                    # df3/dH
    jac[2, 3] =  H                     # df3/dOH

    # df4/dx
    jac[3, 1] =  1.0                   # df4/dHCO3
    jac[3, 2] =  1.0                   # df4/dCO3
    jac[3, 4] = -1.0                   # df4/dcT

    # df5/dx
    jac[4, 0] = -1.0                   # df5/dH
    jac[4, 1] =  1.0                   # df5/dHCO3
    jac[4, 2] =  2.0                   # df5/dCO3
    jac[4, 3] =  1.0                   # df5/dOH

    return jac
def newton_gauss_refinamento(x0, eps1=1e-10, eps2=1e-10, maxIter=100):
    x = np.array(x0, dtype=float)
    historico = []
    nSig = 5

    for k in range(maxIter):
        Fx  = F(x)
        Jx  = J(x)
        norma_F = np.linalg.norm(Fx, np.inf)
        historico.append((k, x.copy(), norma_F))

        if norma_F < eps1:
            print(f"\n Convergiu (||F|| < eps1) na iteração {k}")
            break

            # utilizar metodos da atvd 1
        s = gauss(Jx, -Fx)
        s, _, _= refina_solucao(Jx,-Fx,nSig,maxIter)

        # atualiza x
        x_novo = x + s

        # criterio de parada pelo passo relativo
        norma_passo = np.linalg.norm(x_novo - x, np.inf)
        norma_x_novo = np.linalg.norm(x_novo, np.inf)
        if norma_passo < norma_x_novo * eps2:
            x = x_novo
            print(f"\nConvergiu (passo relativo < eps2) na iteração {k+1}")
            break

        x = x_novo
    else:
        print(f"\n Máximo de iterações ({maxIter}) atingido.")

    return x, historico

def newton_gauss_seidel(x0, eps1=1e-10, eps2=1e-10, maxIter=100):
    x = np.array(x0, dtype=float)
    historico = []
    nSig = 5

    for k in range(maxIter):
        Fx  = F(x)
        Jx  = J(x)
        norma_F = np.linalg.norm(Fx, np.inf)
        historico.append((k, x.copy(), norma_F))

        if norma_F < eps1:
            print(f"\n Convergiu (||F|| < eps1) na iteração {k}")
            break

            # utilizar metodos da atvd 1
        s, _, _ = gauss_iterativo(Jx, -Fx,nSig,maxIter)

        # atualiza x
        x_novo = x + s

        # criterio de parada pelo passo relativo
        norma_passo = np.linalg.norm(x_novo - x, np.inf)
        norma_x_novo = np.linalg.norm(x_novo, np.inf)
        if norma_passo < norma_x_novo * eps2:
            x = x_novo
            print(f"\nConvergiu (passo relativo < eps2) na iteração {k+1}")
            break

        x = x_novo
    else:
        print(f"\n Máximo de iterações ({maxIter}) atingido.")

    return x, historico

