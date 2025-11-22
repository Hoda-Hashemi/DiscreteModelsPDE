function [I,J,AGIJ] = TableofCoeff(d,l,c)

N = length(d);

I = [1:N 2:N 1:N-1]; 

J= [1:N 1:N-1 2:N ];

AGIJ = [ d l c ];

end