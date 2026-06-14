function [s, resto, iter] = gauss_iterativo(A, b, nSig, maxIter)
  t = 10^(-nSig);
  n = length(b);
  s = zeros(n,1);
  residuos = zeros(maxIter,1);

  for iter = 1:maxIter
    s_old = s;
    for i = 1:n
      somat = A(i,:) * s - A(i,i) * s(i);
      s(i)  = (b(i) - somat) / A(i,i);
    end
    r = b - A * s;
    residuos(iter) = norm(r, Inf);
    if norm(s - s_old, Inf) < t * (norm(s, Inf) + eps)
      break;
    end
  end

  resto = resto(1:iter);
end
