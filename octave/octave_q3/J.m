function jac = J(x)
  global KH pCO2
  H=x(1); HCO3=x(2); CO3=x(3); OH=x(4);

  jac = zeros(5,5);
  jac(1,1) =  HCO3 / (KH * pCO2);
  jac(1,2) =  H    / (KH * pCO2);
  jac(2,1) =  CO3  / HCO3;
  jac(2,2) = -H * CO3 / HCO3^2;
  jac(2,3) =  H   / HCO3;
  jac(3,1) =  OH;
  jac(3,4) =  H;
  jac(4,2) =  1.0;
  jac(4,3) =  1.0;
  jac(4,5) = -1.0;
  jac(5,1) = -1.0;
  jac(5,2) =  1.0;
  jac(5,3) =  2.0;
  jac(5,4) =  1.0;
end
