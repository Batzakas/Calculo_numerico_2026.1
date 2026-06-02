import numpy as np
import sys
import ast
import argparse


'''
questao 1.1a da lista Apresente um algoritmo 
para resolução de um sistema linear triangular
superior, do tipo 𝐴𝑥 = 𝑏. O algoritmo recebe
como parâmetro a matriz 𝐴, o vetor de termos
independentes 𝑏 e devolve o vetor solução 𝑥
'''

def calcula_triangular(A,b):
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    x = np.zeros_like(b)
    n = np.shape(A)[0]

    x[n-1] = b[n-1]/A[n-1,n-1]
    for j in np.arange(n-2,-1,-1):
        x[j] = b[j] 
        
        for i in np.arange(j+1,n):
            x[j] -= (x[i]*A[j,i])
        
        x[j]/=A[j,j]
    
    return x
def main():
    parser = argparse.ArgumentParser(description="Calculadora triangular Superior")
    parser.add_argument("matriz", type=str)
    parser.add_argument("b", type=str)
    args = parser.parse_args()
    
    matriz = ast.literal_eval(args.matriz)
    b = ast.literal_eval(args.b)
    
    x = calcula_triangular(matriz, b)
    print(x)
 

if __name__ == "__main__":
    main()
