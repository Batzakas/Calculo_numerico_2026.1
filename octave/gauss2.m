function [x, er, it] = gauss2(A, b, n, nmax)
    x = gauss(A, b);
    tol = 0.5 * 10^(-n);

    er = 1;
    it = 1;

    while (er > tol) && (it < nmax)
        residuo = b - A * x;

        delta = gauss(A, residuo);
        x_novo = x + delta;

        er = erro_relativo(x_novo, x);

        x = x_novo;
        it = it + 1;
    end
endfunction

function erro_rel = erro_relativo(vetorAtual, vetorPassado)
    erro_rel = abs(( max(vetorAtual) - max(vetorPassado)) / max(vetorAtual));

    if erro_rel <= 0
        erro_rel = 0;
    end
endfunction
