function [x] = gauss (A, b)
  n = length(b);

  for p = 1:n-1
    for i = p+1:n
      m = A(i, p) / A(p, p);
      A(i, p) = 0;

      for j = p+1:n
        A(i, j) = A(i, j) - m * A(p, j);
      endfor

      b(i) = b(i) - m * b(p);
    endfor
  endfor

  x =  rtrisuperior(A, b);
endfunction
