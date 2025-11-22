
H = [1/8,1/16];
maxI = [];

for h = H
    Lx=1;
    Ly=1;
    rx=-1;
    ry=-1;
    k=h;
    
    nx=(Lx-rx)/h +1;
    ny=(Ly-ry)/k +1;
    fprintf(num2str(nx));

    xx=linspace(rx,Lx,nx);
    yy=linspace(ry,Ly,ny);
    
    [p,q]= meshgrid(xx,yy);
    points=[p(:) q(:)];
    n=ny;
    U = zeros(n);
    
    d='D';
    
    %indices of the interior points
    iunk=numgrid(d,nx);
    
    %Double derivative
    f = zeros(size(iunk))+4;
    A = 1/h^2 * delsq(iunk);
    
    u= 1-p.^2-q.^2;
    
    IUNK=find(iunk ~= 0);
    IUK= find(iunk == 0);
    u(IUK) = 0;
    F= f(IUNK);
    
    U(IUNK)=A\F;

    diff = abs(U - u);
    diff(:)
    maxI = [maxI, max(diff(:))];
end

% the slope of this plot is the order of convergence
polyfit(log(H),log(maxI),1)


% surfx = linspace(rx,Lx,500);
% surfy = linspace(ry,Ly,500);
% [pp,qq] = meshgrid(surfx, surfy);
% ppoints = [pp(:) qq(:)];
% uu = (1 + xx + yy).*sin(xx.*yy);
% 
% neon_green = [57, 255, 20] / 255;
% neon_crimson = [255, 0, 102] / 255;
% vibrant_edge_color = [255, 0, 255] / 255;
% % Define the RGB values for the edge color
% edge_color = [0, 255, 255] / 255;
% 
% % Neon Teal
% neon_teal = [0.0, 1.0, 0.816];
% neon_lime = [0.8, 1.0, 0.0];
% 
% g=[0.8, 0.8, 0.8];

% 
% figure;
% ax = axes;
% set(ax, 'Color', 'k'); % Set background color to black
% 
% hold on
% scatter3(points(:,1),points(:,2),U(:), 20,'MarkerFaceColor', neon_lime, 'MarkerEdgeColor', neon_lime);
% title('h = 1/16'); % Add a title to the figure;
% 
% %scatter3(points(:,1),points(:,2),U(:), 20,'MarkerFaceColor', neon_crimson, 'MarkerEdgeColor',vibrant_edge_color);
% 
% 
