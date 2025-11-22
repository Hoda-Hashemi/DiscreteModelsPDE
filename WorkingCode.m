h= 1/10;
H=[1/4,1/8,1/10,1/16,1/10];


k=1/4;
condA = [];
maxI = [];
maxOverh2 = [];
elapsedTime = [];
for h=H
    tic
    k=h;
    Lx=5;
    Ly=5;
    rx=-5;
    ry=-5;
    nx=(Lx-rx)/h +1;
    ny=(Ly-ry)/k +1;
    
  
    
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
Tabel = table(H.',condA.',maxI.',maxOverh2.',elapsedTime.');
polyfit(log(H),log(maxI),1);


surfx = linspace(rx,Lx,200);
surfy = linspace(ry,Ly,200);
[pp,qq] = meshgrid(surfx, surfy);
ppoints = [pp(:) qq(:)];
xx = ppoints(:,1);
yy = ppoints(:,2);
uu = (1 + xx + yy).*sin(xx.*yy);

figure;
ax = axes;
set(ax, 'Color', 'k'); % Set background color to black
hold on

scatter3(x, y, U, 4, 'markerfacecolor', [0.988, 0.098, 0.729], 'markeredgecolor', [0.098, 0.984, 0.984])
scatter3(xx, yy, uu, 2, 'markerfacecolor', [0.984, 0.494, 0.098], 'markeredgecolor', [0.439, 0.098, 0.984])

title('h= 1/10'); % Add a title to the figure
