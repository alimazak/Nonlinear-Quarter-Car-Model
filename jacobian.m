function F = jacobian(x)
m1=320; m2=40;
c1=1200; c2=4000;
alfa1=180; alfa2=20;
k1=18000; k2=200000;

x1  = x(1); x1d = x(2);
x2  = x(3); x2d = x(4);

F = zeros(4,4);
F(1,2) = 1;

F(2,1) = (-k1 - 3*alfa1*(x1 - x2)^2)/m1;
F(2,2) = (-c1 - 3*alfa2*(x1d - x2d)^2)/m1;
F(2,3) = (+k1 + 3*alfa1*(x1 - x2)^2)/m1;
F(2,4) = (+c1 + 3*alfa2*(x1d - x2d)^2)/m1;

F(3,4) = 1;

F(4,1) = (+k1 + 3*alfa1*(x1 - x2)^2)/m2;
F(4,2) = (+c1 + 3*alfa2*(x1d - x2d)^2)/m2;
F(4,3) = (-(k1 + k2) - 3*alfa1*(x1 - x2)^2)/m2;
F(4,4) = (-(c1 + c2) - 3*alfa2*(x1d - x2d)^2)/m2;
end
