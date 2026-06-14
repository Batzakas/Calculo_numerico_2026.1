 function [x] = rtrisuperior(A, b)
  n = length(b);
  x = zeros(n, 1);

  x(n) = b(n) / A(n, n);

  for j = n-1:-1:1
    soma = 0;

    for i = j+1:n
      soma = soma + A(j, i) * x(i);
    endfor

    x(j) = (b(j) - soma) / A(j, j);
  endfor
endfunction


