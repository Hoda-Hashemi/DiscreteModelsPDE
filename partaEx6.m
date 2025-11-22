h= 1/8;
k=1/8;

Lx=1;
Ly=1;
rx=-1;
ry=-1;
nx=(Lx-rx)/h +1;
ny=(Ly-ry)/k +1;

xx=linspace(rx,Lx,nx);
yy=linspace(ry,Ly,ny);

[p,q]= meshgrid(xx,yy);
points=[p(:) q(:)];
x=points(:,1);
y=points(:,2);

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

i = [1:n 2:n 1:n-1]; 
j = [1:n 1:n-1 2:n ];
values = [((4/h^2).*ones(1, n)), (-1/h^2 )*ones(1, n-1),  (-1/h^2 )*ones(1, n-1)];

yellow =  sparse(i, j, values);

% now i got two blocks: Yellow and Green
iden=speye(n,n);
AGIJ=kron(iden,yellow);

%Adding the lower and upper -1s:
I= [1:n*n-n n+1:n*n ] ;
J=[n+1:n*n 1:n*n-n ];

AGIJ(sub2ind(size(AGIJ), I, J)) = -1/h^2;

f = (1-x.^2).*(1-y.^2);

%interior, extract is from AGIJ
A = AGIJ(IUNK,IUNK);

F= f(IUNK);

U(IUNK)=A\F;