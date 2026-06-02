import numpy as np
import sys
import ast
import argparse

def fatoraLU(A):
    U = np.copy(A)
    n = np.shape(U)[0]
    L = np.eye(n)

    for j in np.arange(n-1):
        for i in np.arange(j+1,n):
            L[i,j] = U[i,j]/U[j,j]
            for k in np.arange(j+1,n):
                U[i,k] = U[i,k] - L[i,j]*U[j,k]

            U[i,j] = 0
    return L,U 
def resolveLy(A,b):
    L, U = fatoraLU(A)
    n = np.shape(L)[0]
    x = np.zeros_like(b)
    for i in np.arange(n):
        x[i] =b[i]/L[i,i]
        for j in np.arange(i):
            x[i] = x[i] - (L[i,j]*x[j])/L[i,i]

    return x


def resolveU(A,b):
    L,U = fatoraLU(A)
    y = resolveLy(L,b)
    n = np.shape(U)[0]
    x = np.zeros_like(b)
    for i in np.arange(n-1,-1,-1):
        x[i] =y[i]/U[i,i]
        for j in np.arange(i+1,n):
            x[i] = x[i] - (U[i,j]*x[j])/U[i,i]
    return x




def main():
    parser = argparse.ArgumentParser(description="Calculadora de Matrizes")
    parser.add_argument("matriz", type=str, help="Matriz no formato '[[1,2],[3,4]]'")
    parser.add_argument("b", type=str, help="Vetor de resultado no formato '[0,0]'")

    parser.add_argument("--method", type=int, default=1, help="Método de cálculo (ex: 1)")

    args = parser.parse_args()
    matriz = ast.literal_eval(args.matriz)
    b = ast.literal_eval(args.b)
    
    if args.method == 1:
        x = resolveU(matriz, b)
        print(x)
    elif args.method == 2:
        L,U = fatoraLU(matriz)
        print(L)
        print(U)
    else:
        print("Nenhum método válido selecionado ou argumento ausente.")

if __name__ == "__main__":
    main()

