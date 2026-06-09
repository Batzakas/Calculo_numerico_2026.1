import numpy as np
import sys
import ast
import argparse
from resolve_triangular import calcula_triangular

'''
questao 1.2a Apresente um algoritmo para resolução de um sistema linear 
do tipo Ax=b, usando o método de eliminação de Gauss. O algoritmo recebe 
como parâmetro a matriz A, o vetor de termos independentes b e devolve o vetor solução x'''

def gauss(A,b):
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    n = np.shape(A)[0]

    for i in range(n-1):
    
        A,b = aplica_eliminacao_gauss(i,A,b)
    
    x = calcula_triangular(A,b)
    return x

def aplica_eliminacao_gauss(p,A,b):
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    
    n = np.shape(A)[0]

    for i in np.arange(p+1,n):
        m = A[i,p]/A[p,p]
        A[i,p]=0
        for j in np.arange(p+1,n):
            A[i,j] -= m*A[p,j]
        b[i] -= m*b[p]
    return A,b




def main():
    parser = argparse.ArgumentParser(description="Calculadora metodo de gauss")
    parser.add_argument("matriz", type=str)
    parser.add_argument("b", type=str)
    args = parser.parse_args()
    
    matriz = ast.literal_eval(args.matriz)
    b = ast.literal_eval(args.b)
    
    x = gauss(matriz, b)
    print(x)
 

if __name__ == "__main__":
    main()
