function y=funfin5(x)
  ww1=x(7)/(1+x(7)-x(9));
  ww2=x(8)/(1+x(8)-x(10));
    a1=(ww1*x(1)+1-ww1)*(ww2*x(4)+1-ww2);
    a2=(ww1*x(2)+1-ww1)*(ww2*x(5)+1-ww2);
    a3=(ww1*x(3)+1-ww1)*(ww2*x(6)+1-ww2);
    b=a1+a2+a3;
    c=(1-ww1)*(1-ww2);
    u=(b-2*c)^-1;
    beta2=u*(a2-c)/(1-u*c);
    
    y=-beta2;
end
        