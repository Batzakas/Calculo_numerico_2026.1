import numpy as np
import sys
import ast
import argparse
from resolve_triangular import calcula_triangular

'''
 q1.5a

 Apresente um algoritmo para resolução de um sistema linear
 do tipo Ax = b, usando o método de iterativo de Gauss-Seidel,
que seja capaz de obter uma solução aproximada com 𝑛 dígitos corretos.
O algoritmo deve receber como parâmetro a matriz A, o vetor b, o número 
de dígitos corretos n e o número máximo de iterações nMax e devolver a 
solução aproximada x, o erro relativo er e o número de iterações it obtidos/realizadas
'''

def erro_relativo(vetorAtual, vetorPassado):
    erro_rel= np.max(np.abs(vetorAtual - vetorPassado)) / np.max(np.abs(vetorAtual))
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
    if(not converge_gauss(A)):
        #print("sistema nao converge")
        return 0,0,0
    while(erro_rel>tol and iteracoes<max_iteracoes):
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
    A = np.abs(np.array(A, dtype=float))
    n = np.shape(A)[0]
    for i in range(n):
        soma = np.sum(A[i, :i]) + np.sum(A[i, i+1:])
        if soma >= A[i, i]:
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
