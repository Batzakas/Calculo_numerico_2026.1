function [s_ref, residuos, iter] = refina_solucao(A, b, nSig, maxIter)
  t   = 10^(-nSig);
  s_ref = gauss(A, b);
  resto = zeros(maxIter, 1);

  for iter = 1:maxIter
    r = b - A * s_ref;
    ds = gauss(A, r);
    s_ref = s_ref + ds;
    resto(iter) = norm(r, Inf);
    if norm(ds, Inf) < t * norm(s_ref, Inf)
      break;
    end
  end

  resto = resto(1:iter);
end
