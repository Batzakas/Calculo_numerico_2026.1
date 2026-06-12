function [x, er, it] = gseidel(A, b, n, nmax)
    if ~converge_gauss(A)
        disp('sistema nao converge');
        x = 0;
        er = 0;
        it = 0;
        return;
    end

    dim = size(A, 1);
    tol = 0.5 * 10^(-n);

    x = b;
    it = 1;
    er = 1;

    while (er > tol) && (it < nmax)
        x_passado = x;

        for i = 1:dim
            soma = 0.0;

            for k = 1:(i - 1)
                soma = soma + A(i, k) * x(k);
            end

            for m = (i + 1):dim
                soma = soma + A(i, m) * x(m);
            end

            x(i) = (b(i) - soma) / A(i, i);
        end

        it = it + 1;
        er = erro_relativo(x, x_passado);
    end
endfunction

function comp = converge_gauss(A)
    A_abs = abs(A);
    dim = size(A, 1);
    comp = true;

    for i = 1:dim
        soma_linha = sum(A_abs(i, :)) - A_abs(i, i);

        if A_abs(i, i) <= soma_linha
            comp = false;
            return;
        end
    end
endfunction

function erro_rel = erro_relativo(vetorAtual, vetorPassado)
    erro_rel = (max(abs(vetorAtual - vetorPassado))) / max(abs(vetorAtual));

    if erro_rel <= 0
        erro_rel = 0;
    end
endfunction
