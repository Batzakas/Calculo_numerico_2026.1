function result = F(x)
  global K1 K2 Kw KH pCO2

  H=x(1); HCO3=x(2); CO3=x(3); OH=x(4); cT=x(5);

  f1 = (H * HCO3) / (KH * pCO2) - K1;
  f2 = (H * CO3)  / HCO3 - K2;
  f3 =  H * OH - Kw;
  f4 = (KH * pCO2) + HCO3 + CO3  - cT;
  f5 =  HCO3 + 2*CO3 + OH - H;
  result = [f1; f2; f3; f4; f5];
end
