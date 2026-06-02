import numpy as np
import sys
import ast
import argparse
from resolve_triangular import calcula_triangular

'''
q1.3a
Apresente um algoritmo para resolução de um sistema linear do tipo 𝐴𝑥 = 𝑏, usando o método de eliminação de
Gauss, que seja capaz de realizar o refinamento da solução de modo a obter uma solução melhorada com 𝑛 dígitos 
corretos. O algoritmo deve receber como parâmetro a matriz de coeficientes (𝐴), o vetor de termos independentes
(𝑏), o número de dígitos corretos (𝑛) da solução melhorada a ser obtida, o número máximo de iteração de refinamento
(nmax) e devolver o vetor solução 𝑥, o erro relativo e o número de iterações 𝑖𝑡, obtidos/realizadas após o refinamento.

'''

def erro_relativo(vetorAtual, vetorPassado):
    erro_rel = np.abs( (np.max(vetorAtual)-np.max(vetorPassado))
               /np.max(vetorAtual) 
              )
    return erro_rel if erro_rel>0 else 0

def gauss_iterativo(A,b,n_digitos,max_iteracoes):
    #retornar #iteracoes, x, erro relativo
    A = np.array(A,dtype=float)
    b = np.array(b,dtype=float)
    n = np.shape(A)[0]
    tol = (0.5)*10**(-n_digitos)

    x = b.copy()
    iteracoes = 1

    erro_rel = 1
    if not converge_gauss(A):
        print('matriz nao convergente para metodo de gauss')
        return 0
    while(erro_rel>tol and iteracoes<max_iteracoes and converge_gauss(A)):
        x_passado = x.copy()
        
        for i in range(n):
            soma =0.0
            for k in range(i):
                soma+= (A[i,k]*x[k])
            for m in range(i+1,n):
                soma += (A[i,m]*x[m])
            
            x[i]=(b[i]-soma)/A[i,i]
        iteracoes+=1
        erro_rel = erro_relativo(x,x_passado)

    return x, iteracoes,erro_rel

def converge_gauss(A):
    A = np.abs(np.array(A,dtype=float))
    n = np.shape(A)[0]
    beta = np.zeros(n)

    for i in range(n):
        soma_ant = np.sum(A[i,:i]*beta[:i])
        soma_apos = np.sum(A[i,i+1:])

        beta[i] = (soma_ant+soma_apos)/A[i,i]

        if beta[i] >=1.0:
            return False
    return True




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
    x = gauss_iterativo(matriz, b,n_digitos,it)
    print(x)
 

if __name__ == "__main__":
    main()
