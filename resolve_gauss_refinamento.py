import numpy as np
import sys
import ast
import argparse
from resolve_triangular import calcula_triangular
'''
questao 1.1a da lista Apresente um algoritmo 
para resolução de um sistema linear triangular
superior, do tipo 𝐴𝑥 = 𝑏. O algoritmo recebe
como parâmetro a matriz 𝐴, o vetor de termos
independentes 𝑏 e devolve o vetor solução 𝑥
'''

def gauss(A,b):
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    n = np.shape(A)[0]
    erro = 1
    it = 1
    for i in range(n-1):
    
        A,b = aplica_eliminacao_gauss(i,A,b)
    
    x=calcula_triangular(A,b)

    return x


def erro_relativo(vetorAtual, vetorPassado):
    erro_rel = np.abs( (np.max(vetorAtual)-np.max(vetorPassado))
               /np.max(vetorAtual) 
              )
    return erro_rel if erro_rel>0 else 0


def refina_solucao(A,b,nDigitos,nMax):
    x = gauss(A,b)
    erro = 1
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    tol = 0.5*10**(-nDigitos)
    erro = 1
    it=1
    

    while(erro>tol and it<nMax):
        
        residuo = b - A@x 
        
        delta = gauss(A,residuo)
        x_novo = x + delta
        
        erro = erro_relativo(x_novo,x)
        
        
        x = x_novo
        
        it+=1
    return x,it,erro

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
    parser.add_argument("n", type=str)
    parser.add_argument("it", type=str)
    args = parser.parse_args()
    
    matriz = ast.literal_eval(args.matriz)
    b = ast.literal_eval(args.b)
    n_digitos = ast.literal_eval(args.n)
    it = ast.literal_eval(args.it)
 
    x = gauss(matriz, b)
    
    print(refina_solucao(matriz,b,n_digitos,it))
 

if __name__ == "__main__":
    main()
