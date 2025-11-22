function [Nodes,tri]=StructuredElementsL1(x1,y1,x2,y2)
% This program meshes an L-shaped membrane formed of 2 rectangles:
% first rectangle x1 * y1 and second rectangle x2 * y2
% Output: Structure Nodes and tri Elements corresponding to Nodes
x1= [-1.5 , 1.5 ,1.5,-1.5];
y1= [1 ,1 ,2,2];
x2= [-0.5 , 0.5 , 0.5, -0.5];
y2 = [0, 0, 1, 1];

x1=x1';y1=y1';x2=x2';y2=y2';

m1=length(x1);m2=length(x2);
n1=length(y1);n2=length(y2);
N1=m1*n1; % Number of nodes in first rectangle
N2=m2*n2; % Number of nodes in second rectangle
Nodes1=zeros(N1,2);
Nodes2=zeros(N2,2);
% obviously Nodes1 and Nodes2 intersect
% Generate nodes of the first rectangle
I1=(1:n1)';
for i=1:m1
    Nodes1(I1,1)=x1(i);
    Nodes1(I1,2)=y1;
    I1=I1+n1;
end
% Generate nodes of the second rectangle
I2=(1:n2)';
for i=1:m2
    Nodes2(I2,1)=x2(i);
    Nodes2(I2,2)=y2;
    I2=I2+n2;
end
% 
%  Combine Nodes
 Nodes=[Nodes1;Nodes2];
% % Remove duplication, The function unique removes duplication
 Nodes=unique(Nodes,'rows');
% % I1 gives all nodes of first rectangle
 I1=find(Nodes(:,1)-x1(m1)<=0);
% % Mesh and triplot first rectangle
tri1=delaunay(Nodes(I1,:));
triplot(tri1,Nodes(I1,1),Nodes1(I1,2))
hold on
% % I2 gives all nodes of second rectangle
% % Mesh and triplot second rectangle
I2=find(Nodes(:,1)-x2(1)>=0&Nodes(:,2)<=y2(n2)); 
tri2=delaunay(Nodes(I2,:));
tri=[tri1;tri2];
triplot(tri2,Nodes(I2,1),Nodes(I2,2))