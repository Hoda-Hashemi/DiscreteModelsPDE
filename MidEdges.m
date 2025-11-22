function [tri1,x1,y1]=MidEdges(tri,x,y)
% Input: Triangulation tri based on the set of nodes (x,y)
% Outputs: Delaunay triangulation tri1 based on (x,y) in addition
%                to mid-edges [x1,y1]
m=length(tri);
% Get the midpoints of all edges
mdx=zeros(3*m,1);mdy=zeros(3*m,1);
for k=1:m
  p=tri(k,1);q=tri(k,2);r=tri(k,3);
  mdx(3*k-2)=(x(p)+x(q))/2;mdy(3*k-2)=(y(p)+y(q))/2;
  mdx(3*k-1)=(x(q)+x(r))/2;mdy(3*k-1)=(y(q)+y(r))/2;
  mdx(3*k)=(x(r)+x(p))/2;mdy(3*k)=(y(r)+y(p))/2;
end
x=[x;mdx];y=[y;mdy];
% Eliminate any redundanclccy in the set of nodes [x,y]
Mdp=unique([x y],'rows');
x1=Mdp(:,1);
y1=Mdp(:,2);
tri1=delaunay(x1,y1);