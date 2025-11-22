function [tri,x,y]=RecurProcess(BorderPoints,reforder)
% Input: BorderPoints 
%           Matrix m by 2 of vertices coordinates of polygonal domain
%           reforder number of refinements carried out
% Outputs: Nodes [x,y] resulting from mid-edges refinement
%                tri: Delaunay triangulation based on [x,y]
% Seek center of gravity of the polygon
m=length(BorderPoints); % m>2
CG=(1/m)*sum(BorderPoints);
Nodes=[BorderPoints;CG];
tri=delaunay(Nodes);
x=Nodes(:,1);y=Nodes(:,2);
for k=1:reforder
    [tri,x,y]=MidEdges(tri,x,y);
end
triplot(tri,x,y)