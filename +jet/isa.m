function [p, T] = isa(h)
%ISA  International standard atmosphere to 47 km.  [p, T] = jet.isa(h)   h altitude [m]; p [Pa]; T [K].
h = max(h, 0);
if h <= 11000,      T = 288.15 - 0.0065*h;   p = 101325*(T/288.15)^5.25588;
elseif h <= 20000,  T = 216.65;              p = 22632.1*exp(-1.576885e-4*(h - 11000));
elseif h <= 32000,  T = 216.65 + 0.001*(h - 20000);  p = 5474.89*(1 + 4.61574e-6*(h - 20000))^(-34.1632);
else,               T = 228.65 + 0.0028*(h - 32000);  p = 868.019*(228.65/T)^(34.1632/2.8);
end
end
