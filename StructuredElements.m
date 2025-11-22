function [Nodes,tri]=StructuredElements(x,y)
% Input: ordered pairs {(x(i),y(j))|i=1:m,j=1:n}
% Output: tri Elements data structure made of triangles
m=length(x);n=length(y);N=m*n;Nodes=zeros(N,2);
%[X,Y]=meshgrid(x,y);
I=(1:n)';
for i=1:m
    Nodes(I,1)=x(i);
    Nodes(I,2)=y;
    I=I+n;

end

tri=delaunay(Nodes);   
triplot(tri,Nodes(:,1),Nodes(:,2))

