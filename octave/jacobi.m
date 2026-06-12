function [x, er, it] = jacobi(A, b, n, nmax)
    if ~converge_jacobi(A)
        disp('matriz nao convergente para metodo de jacobi');
        x = 0;
        er = 1;
        it = 0;
        return;
    end

    dim = size(A, 1);
    tol = 0.5 * 10^(-n);

    x = b;
    it = 1;
    er = 1;

    while (er > tol) && (it < nmax) && converge_jacobi(A)
        x_passado = x;

        for i = 1:dim
            soma = 0.0;
            for k = 1:dim
                if k ~= i
                    soma = soma + A(i, k) * x_passado(k);
                end
            end
            x(i) = (b(i) - soma) / A(i, i);
        end

        it = it + 1;
        er = erro_relativo(x, x_passado);
    end
endfunction

function comp = converge_jacobi(A)
    A_abs = abs(A);
    n_dim = size(A, 1);
    comp = true;

    for i = 1:n_dim
        soma_linha = sum(A_abs(i, :)) - A_abs(i, i);

        if A_abs(i, i) <= soma_linha
            comp = false;
            return;
        end
    end
endfunction

function erro_rel = erro_relativo(vetorAtual, vetorPassado)
    max_atual = max(vetorAtual);
    max_passado = max(vetorPassado);

    erro_rel = abs((max_atual - max_passado) / max_atual);

    if erro_rel <= 0
        erro_rel = 0;
    end
endfunction
