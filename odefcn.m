function dxdt = odefcn(t, x, u, dx, dx_dot)
% x = [x1; x1_dot; x2; x2_dot; int_e; x_r] 
m1=320; m2=40;
c1=1200; c2=4000;
alfa1=180; alfa2=20;
k1=18000; k2=200000;

x1      = x(1); x1_dot = x(2);
x2      = x(3); x2_dot = x(4);
et      = x2 - x1;

dxdt    = zeros(6,1);
dxdt(1) = x1_dot;
dxdt(2) = ( -k1*(x1 - x2) - alfa1*(x1 - x2)^3 ...
            - c1*(x1_dot - x2_dot) - alfa2*(x1_dot - x2_dot)^3 ...
            - u ) / m1;
dxdt(3) = x2_dot;
dxdt(4) = ( +k1*(x1 - x2) + alfa1*(x1 - x2)^3 ...
            + c1*(x1_dot - x2_dot) + alfa2*(x1_dot - x2_dot)^3 ...
            - k2*(x2 - dx) - c2*(x2_dot - dx_dot) + u ) / m2;
dxdt(5) = et;          
dxdt(6) = dx_dot;      
end
