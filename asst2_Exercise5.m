h= 1/20;
k=1/20;
H=[1/4,1/8,1/10,1/16,1/20];
condA = [];
maxI = [];
maxOverh2 = [];
elapsedTime = [];

for h=H
    tic
    Lx=5;
    Ly=5;
    
    nx=(Lx-rx)/h +1;
    ny=(Ly-ry)/k +1;
    
    rx=-5;
    ry=-5;
    
    xx=linspace(rx,Lx,nx);
    yy=linspace(ry,Ly,ny);
    
    [p,q]= meshgrid(xx,yy);
    points=[p(:) q(:)];
    x=points(:,1);
    y=points(:,2);
    
    u =(1+x+y).*sin(x.*y);
    b = x.^2+y.^2;
    
    n=ny;
    
    U = zeros(n);
    T = zeros(n);
    T(1, 1:n) = 1;
    T(n , 1:n) = 1;
    T(2:n-1 ,1)=1;
    T (2:n-1, n)=1;
    T=T(:);
    
    %define IUNK,IUK
    IUNK = find(T==0);
    IUK = find(T==1);
    
    U=U(:);
    U(IUK)= u(IUK);
    
    i = [1:n 2:n 1:n-1]; 
    j = [1:n 1:n-1 2:n ];
    values = [((4/h^2).*ones(1, n)), (-1/h^2 )*ones(1, n-1),  (-1/h^2 )*ones(1, n-1)];

    yellow =  sparse(i, j, values);
    
    bb=sparse(1:n*n, 1:n*n, b);
    
    % now i got two blocks: Yellow and Green
    iden=speye(n,n);
    AGIJ=kron(iden,yellow);
    AGIJ=AGIJ+bb;

    %Adding the lower and upper -1s:
    I= [1:n*n-n n+1:n*n ] ;
    J=[n+1:n*n 1:n*n-n ];
    
    AGIJ(sub2ind(size(AGIJ), I, J)) = -1/h^2;
    
    
    f = -2*cos(x.* y).*(x +y)+2*(1 + x + y).*sin(x.* y).* (x.^2 + y.^2);
    
    
    %interior, extract is from AGIJ
    A = AGIJ(IUNK,IUNK);
    
    F= f(IUNK)- (AGIJ(IUNK, IUK)* U(IUK));
    
    U(IUNK)=A\F;
        
    diff = abs(U -u );

    condA = [condA, condest(A)];
    
    maxI = [maxI, max(diff)];
    maxOverh2 = [maxOverh2, max(diff)/(h^2)];
    t = toc;
    elapsedTime = [elapsedTime, t];


end


% 
% UU=reshape(U,length(xx),length(yy));
% 
% % Create the 3D scatter plot
% surf(xx, yy, UU);
% xlabel('X');
% ylabel('Y');
% zlabel('U');
% title('3D Scatter Plot with Bubble Sizes');
% heatmap(U);
% 
% scatter3(x,y,U,1);