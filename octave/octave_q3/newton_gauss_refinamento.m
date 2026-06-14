function [x, historico] = newton_gauss_refinamento(x0, eps1, eps2, maxIter)
  if nargin < 2, eps1 = 1e-10; end
  if nargin < 3, eps2 = 1e-10; end
  if nargin < 4, maxIter = 100; end

  x = x0(:);
  historico = {};
  nSig = 5;

  for k = 1:maxIter
    Fx = F(x);
    Jx = J(x);
    norma_F = norm(Fx, Inf);

    historico{end+1} = struct('iter', k-1, 'x', x, 'norma_F', norma_F);

    if norma_F < eps1
      fprintf('\nConvergiu (||F|| < eps1) na iteração %d\n', k-1);
      return;
    end

    s = gauss(Jx, -Fx);
    [s, ~, ~] = refina_solucao(Jx, -Fx, nSig, maxIter);

    x_novo = x + s;
    norma_passo = norm(x_novo - x, Inf);
    norma_xnovo = norm(x_novo, Inf);

    if norma_passo < norma_xnovo * eps2
      x = x_novo;
      fprintf('\nConvergiu (passo relativo < eps2) na iteração %d\n', k);
      return;
    end

    x = x_novo;
    if any(isnan(x)) || any(isinf(x))
      fprintf('\n Inválido em %d .\n', k);
      return;
    end
  end

  fprintf('\nMáximo de iterações (%d) atingido.\n', maxIter);
end
